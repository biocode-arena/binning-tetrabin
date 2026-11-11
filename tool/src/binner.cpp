// tetrabin: metagenome binner.
// Features: canonical tetranucleotide CLR + per-sample log depth with a
// length/depth-aware noise model. kNN graph (IVF approximate search on a
// Euclidean embedding, re-ranked with the full noise-aware distance),
// Louvain community detection, connectivity split, short-contig recruitment.
#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>

using namespace std;

static double envd(const char* k, double d) {
    const char* v = getenv(k);
    return v && *v ? atof(v) : d;
}
static void logmsg(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
static double T0;
static void logmsg(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "[tetrabin %7.1fs] ", omp_get_wtime() - T0);
    vfprintf(stderr, fmt, ap);
    fprintf(stderr, "\n");
    va_end(ap);
}

// ---------------------------------------------------------------- params
struct Params {
    int refine_it;
    int min_len, min_feat, K, KC, nprobe;
    double ntarget, reassign_margin, outlier_d;
    int reassign_it;
    double snn, merge_phi;
    double split_phi, split_min_bp, split_td, split_phi2;
    double tau, beta, tnf_a, tnf_b, dmax, dscale, gamma, min_bin, rec_dmax, cov_eps;
    void load() {
        min_len = (int)envd("TB_MINLEN", 1500);
        min_feat = (int)envd("TB_MINFEAT", 1000);
        K = (int)envd("TB_K", 30);
        KC = (int)envd("TB_KC", 40);
        nprobe = (int)envd("TB_NPROBE", 12);
        tau = envd("TB_TAU", 0.15);
        beta = envd("TB_BETA", 8.0);
        tnf_a = envd("TB_TNFA", 48000);
        tnf_b = envd("TB_TNFB", 5.8);
        dmax = envd("TB_DMAX", 40);
        dscale = envd("TB_DSCALE", 4);
        gamma = envd("TB_GAMMA", 0);
        ntarget = envd("TB_NTARGET", 5000);
        reassign_it = (int)envd("TB_REASSIGNIT", 0);
        snn = envd("TB_SNN", 1);
        merge_phi = envd("TB_MERGEPHI", 0.1);
        reassign_margin = envd("TB_REASSIGNMARGIN", 0.8);
        outlier_d = envd("TB_OUTLIER", 40);
        min_bin = envd("TB_MINBIN", 200000);
        rec_dmax = envd("TB_RECDMAX", 12);
        cov_eps = envd("TB_COVEPS", 0.1);
        split_phi = envd("TB_SPLITPHI", 0.05);
        split_td = envd("TB_SPLITTD", 3.0);
        split_phi2 = envd("TB_SPLITPHI2", 0.2);
        refine_it = (int)envd("TB_REFINEIT", 10);
        split_min_bp = envd("TB_SPLITMINBP", 300000);
    }
} P;

// ---------------------------------------------------------------- input
struct Contig {
    string name;
    int len;
};
static vector<Contig> contigs;
static int S = 0;
static vector<float> depth_m, depth_v;  // [n*S]

static void read_depth(const string& path) {
    ifstream in(path);
    if (!in) { fprintf(stderr, "cannot open %s\n", path.c_str()); exit(1); }
    string line;
    getline(in, line);
    int ncol = 1;
    for (char c : line) ncol += c == '\t';
    S = (ncol - 3) / 2;
    if (S < 1) S = 0;
    vector<double> vals;
    while (getline(in, line)) {
        if (line.empty()) continue;
        const char* p = line.c_str();
        const char* t = strchr(p, '\t');
        if (!t) continue;
        Contig c;
        c.name.assign(p, t - p);
        char* e;
        c.len = (int)strtol(t + 1, &e, 10);
        p = e;
        // skip totalAvgDepth
        double tot = strtod(p, &e);
        p = e;
        for (int s = 0; s < S; s++) {
            double m = strtod(p, &e); p = e;
            double v = strtod(p, &e); p = e;
            if (!isfinite(m) || m < 0) m = 0;
            if (!isfinite(v) || v < 0) v = 0;
            depth_m.push_back((float)m);
            depth_v.push_back((float)v);
        }
        (void)tot;
        contigs.push_back(move(c));
    }
    if (S == 0) {  // no per-sample columns: fall back to nothing (TNF only)
        depth_m.assign(contigs.size(), 0);
        depth_v.assign(contigs.size(), 0);
        S = 0;
    }
}

static int canon_idx[256];
static void init_canon() {
    auto rc = [](int k) {
        int r = 0;
        for (int i = 0; i < 4; i++) { r = (r << 2) | (3 - (k & 3)); k >>= 2; }
        return r;
    };
    int next = 0;
    int map[256];
    for (int k = 0; k < 256; k++) map[k] = -1;
    for (int k = 0; k < 256; k++) {
        int r = rc(k), c = min(k, r);
        if (map[c] < 0) map[c] = next++;
        canon_idx[k] = map[c];
    }
}
static const int NT = 136;
static unsigned char base_code[256];

static void tnf_count(const string& s, float* out) {
    uint32_t cnt[NT];
    memset(cnt, 0, sizeof(cnt));
    int k = 0, valid = 0;
    for (char ch : s) {
        unsigned char b = base_code[(unsigned char)ch];
        if (b > 3) { valid = 0; k = 0; continue; }
        k = ((k << 2) | b) & 255;
        if (++valid >= 4) cnt[canon_idx[k]]++;
    }
    double tot = 0;
    for (int i = 0; i < NT; i++) tot += cnt[i];
    double lsum = 0;
    double l[NT];
    for (int i = 0; i < NT; i++) {
        l[i] = log((cnt[i] + 0.5) / (tot + 0.5 * NT));
        lsum += l[i];
    }
    lsum /= NT;
    for (int i = 0; i < NT; i++) out[i] = (float)(l[i] - lsum);
}

// read fasta; compute TNF for contigs of index in need[] (>=0)
static vector<float> tnf;  // [nsel*NT]
static void read_fasta(const string& path, const unordered_map<string, int>& idx, const vector<int>& selpos) {
    for (int i = 0; i < 256; i++) base_code[i] = 4;
    base_code['A'] = base_code['a'] = 0;
    base_code['C'] = base_code['c'] = 1;
    base_code['G'] = base_code['g'] = 2;
    base_code['T'] = base_code['t'] = 3;
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path.c_str()); exit(1); }
    vector<pair<int, string>> batch;
    size_t batch_bytes = 0;
    auto flush = [&]() {
#pragma omp parallel for schedule(dynamic, 16)
        for (size_t b = 0; b < batch.size(); b++) {
            int sp = selpos[batch[b].first];
            tnf_count(batch[b].second, &tnf[(size_t)sp * NT]);
        }
        batch.clear();
        batch_bytes = 0;
    };
    const size_t BUF = 1 << 24;
    vector<char> buf(BUF);
    string cur;
    int curid = -1;
    bool inhdr = false;
    string hdr;
    auto end_record = [&]() {
        if (curid >= 0) {
            batch_bytes += cur.size();
            batch.emplace_back(curid, move(cur));
            if (batch_bytes > (size_t)256 << 20) flush();
        }
        cur.clear();
        curid = -1;
    };
    bool at_line_start = true;
    size_t n;
    while ((n = fread(buf.data(), 1, BUF, f)) > 0) {
        size_t i = 0;
        while (i < n) {
            if (inhdr) {
                char* nl = (char*)memchr(&buf[i], '\n', n - i);
                size_t e = nl ? (size_t)(nl - &buf[0]) : n;
                hdr.append(&buf[i], e - i);
                i = e;
                if (nl) {
                    inhdr = false;
                    at_line_start = true;
                    i++;
                    size_t sp = hdr.find_first_of(" \t\r");
                    if (sp != string::npos) hdr.resize(sp);
                    auto it = idx.find(hdr);
                    curid = (it != idx.end() && selpos[it->second] >= 0) ? it->second : -1;
                    if (curid >= 0) cur.reserve(contigs[curid].len);
                }
                continue;
            }
            if (at_line_start && buf[i] == '>') {
                end_record();
                inhdr = true;
                hdr.clear();
                i++;
                continue;
            }
            char* nl = (char*)memchr(&buf[i], '\n', n - i);
            size_t e = nl ? (size_t)(nl - &buf[0]) : n;
            if (curid >= 0) cur.append(&buf[i], e - i);
            at_line_start = nl != nullptr;
            i = nl ? e + 1 : e;
        }
    }
    end_record();
    flush();
    fclose(f);
}

// ---------------------------------------------------------------- features
static int N;               // number of selected contigs (feature set)
static vector<int> sel;     // selected -> contig index
static vector<float> lcov;  // [N*S]
static vector<float> vcov;  // [N*S]
static vector<float> sig_t; // [N]

static inline float full_dist(int i, int j) {
    const float* a = &tnf[(size_t)i * NT];
    const float* b = &tnf[(size_t)j * NT];
    float dt = 0;
    for (int k = 0; k < NT; k++) { float d = a[k] - b[k]; dt += d * d; }
    float zt = dt / (sig_t[i] + sig_t[j]);
    float dc = 0;
    float t2 = 2 * P.tau * P.tau;
    for (int s = 0; s < S; s++) {
        float d = lcov[(size_t)i * S + s] - lcov[(size_t)j * S + s];
        dc += d * d / (vcov[(size_t)i * S + s] + vcov[(size_t)j * S + s] + t2);
    }
    return dc + (float)P.beta * zt;
}

// Euclidean embedding for candidate search
static int DE;
static vector<int> core_of;  // core index -> feature index
static vector<float> emb;  // [N*DE]

static inline float l2(const float* a, const float* b, int d) {
    float s = 0;
    for (int k = 0; k < d; k++) { float x = a[k] - b[k]; s += x * x; }
    return s;
}

// ---------------------------------------------------------------- IVF kNN
struct IVF {
    int nlist = 1;
    vector<float> cent;
    vector<int> assign;
    vector<vector<int>> lists;
    void build(const vector<int>& pts) {
        int n = pts.size();
        nlist = max(1, (int)sqrt((double)n));
        if (n == 0) { lists.assign(1, {}); cent.assign(DE, 0); return; }
        if (n < 5000) nlist = 1;
        cent.assign((size_t)nlist * DE, 0);
        mt19937_64 rng(12345);
        vector<int> sample(pts);
        shuffle(sample.begin(), sample.end(), rng);
        if ((int)sample.size() > nlist * 64) sample.resize(nlist * 64);
        for (int c = 0; c < nlist; c++)
            memcpy(&cent[(size_t)c * DE], &emb[(size_t)sample[c % sample.size()] * DE], DE * sizeof(float));
        vector<int> sa(sample.size());
        for (int it = 0; it < (nlist > 1 ? 8 : 0); it++) {
#pragma omp parallel for schedule(dynamic, 256)
            for (size_t q = 0; q < sample.size(); q++) sa[q] = nearest(&emb[(size_t)sample[q] * DE]);
            vector<double> acc((size_t)nlist * DE, 0);
            vector<int> cnt(nlist, 0);
            for (size_t q = 0; q < sample.size(); q++) {
                cnt[sa[q]]++;
                const float* e = &emb[(size_t)sample[q] * DE];
                double* a = &acc[(size_t)sa[q] * DE];
                for (int k = 0; k < DE; k++) a[k] += e[k];
            }
            for (int c = 0; c < nlist; c++) {
                if (cnt[c] == 0) {
                    int r = sample[rng() % sample.size()];
                    memcpy(&cent[(size_t)c * DE], &emb[(size_t)r * DE], DE * sizeof(float));
                    continue;
                }
                for (int k = 0; k < DE; k++) cent[(size_t)c * DE + k] = acc[(size_t)c * DE + k] / cnt[c];
            }
        }
        assign.assign(n, 0);
#pragma omp parallel for schedule(dynamic, 256)
        for (int q = 0; q < n; q++) assign[q] = nearest(&emb[(size_t)pts[q] * DE]);
        lists.assign(nlist, {});
        for (int q = 0; q < n; q++) lists[assign[q]].push_back(pts[q]);
    }
    int nearest(const float* e) const {
        int best = 0;
        float bd = 1e30f;
        for (int c = 0; c < nlist; c++) {
            float d = l2(e, &cent[(size_t)c * DE], DE);
            if (d < bd) { bd = d; best = c; }
        }
        return best;
    }
    // top-kc candidates (by embedding distance) for query point i (feature index)
    void query(int i, int kc, int nprobe, vector<pair<float, int>>& out, vector<pair<float, int>>& cd) const {
        const float* e = &emb[(size_t)i * DE];
        cd.resize(nlist);
        for (int c = 0; c < nlist; c++) cd[c] = {l2(e, &cent[(size_t)c * DE], DE), c};
        int np = min(nprobe, nlist);
        if (np < nlist) partial_sort(cd.begin(), cd.begin() + np, cd.end());
        out.clear();
        for (int p = 0; p < np; p++) {
            for (int j : lists[cd[p].second]) {
                if (j == i) continue;
                float d = l2(e, &emb[(size_t)j * DE], DE);
                if ((int)out.size() < kc) {
                    out.emplace_back(d, j);
                    push_heap(out.begin(), out.end());
                } else if (d < out.front().first) {
                    pop_heap(out.begin(), out.end());
                    out.back() = {d, j};
                    push_heap(out.begin(), out.end());
                }
            }
        }
    }
};

// ---------------------------------------------------------------- Louvain
struct Graph {
    int n;
    vector<int64_t> off;
    vector<int> adj;
    vector<double> w;
    vector<double> self;  // self-loop weight (counted once as w_ii)
};

static vector<int> louvain_level(const Graph& g, double gamma, bool& improved, mt19937_64& rng) {
    int n = g.n;
    vector<double> k(n, 0);
    double m2 = 0;
    for (int i = 0; i < n; i++) {
        double s = 2 * g.self[i];
        for (int64_t e = g.off[i]; e < g.off[i + 1]; e++) s += g.w[e];
        k[i] = s;
        m2 += s;
    }
    vector<int> comm(n);
    iota(comm.begin(), comm.end(), 0);
    vector<double> tot(k);
    improved = false;
    if (m2 <= 0) return comm;
    vector<int> order(n);
    iota(order.begin(), order.end(), 0);
    shuffle(order.begin(), order.end(), rng);
    vector<double> nw(n, -1);
    vector<int> touched;
    for (int pass = 0; pass < 50; pass++) {
        int moves = 0;
        for (int i : order) {
            int ci = comm[i];
            touched.clear();
            for (int64_t e = g.off[i]; e < g.off[i + 1]; e++) {
                int c = comm[g.adj[e]];
                if (nw[c] < 0) { nw[c] = 0; touched.push_back(c); }
                nw[c] += g.w[e];
            }
            tot[ci] -= k[i];
            double own = nw[ci] >= 0 ? nw[ci] : 0;
            double best_gain = own - gamma * tot[ci] * k[i] / m2;
            int best = ci;
            for (int c : touched) {
                double gain = nw[c] - gamma * tot[c] * k[i] / m2;
                if (gain > best_gain + 1e-12) { best_gain = gain; best = c; }
            }
            for (int c : touched) nw[c] = -1;
            tot[best] += k[i];
            if (best != ci) { comm[i] = best; moves++; improved = true; }
        }
        if (moves == 0 || moves < n / 10000) break;
    }
    // renumber
    vector<int> ren(n, -1);
    int nc = 0;
    for (int i = 0; i < n; i++) {
        if (ren[comm[i]] < 0) ren[comm[i]] = nc++;
        comm[i] = ren[comm[i]];
    }
    return comm;
}

static Graph aggregate(const Graph& g, const vector<int>& comm) {
    int nc = 0;
    for (int c : comm) nc = max(nc, c + 1);
    vector<unordered_map<int, double>> acc(nc);
    Graph h;
    h.n = nc;
    h.self.assign(nc, 0);
    for (int i = 0; i < g.n; i++) {
        int ci = comm[i];
        h.self[ci] += g.self[i];
        for (int64_t e = g.off[i]; e < g.off[i + 1]; e++) {
            int cj = comm[g.adj[e]];
            if (cj == ci) h.self[ci] += g.w[e] * 0.5;  // each internal edge seen twice
            else acc[ci][cj] += g.w[e];
        }
    }
    h.off.assign(nc + 1, 0);
    for (int c = 0; c < nc; c++) h.off[c + 1] = h.off[c] + acc[c].size();
    h.adj.resize(h.off[nc]);
    h.w.resize(h.off[nc]);
    for (int c = 0; c < nc; c++) {
        int64_t p = h.off[c];
        for (auto& kv : acc[c]) { h.adj[p] = kv.first; h.w[p] = kv.second; p++; }
    }
    return h;
}

static bool QUIET = false;
static vector<int> louvain(const Graph& g0, double gamma) {
    mt19937_64 rng(7);
    vector<int> memb(g0.n);
    iota(memb.begin(), memb.end(), 0);
    Graph g = g0;
    for (int level = 0; level < 20; level++) {
        bool improved;
        vector<int> comm = louvain_level(g, gamma, improved, rng);
        if (!improved) break;
        for (int& m : memb) m = comm[m];
        g = aggregate(g, comm);
        if (!QUIET) logmsg("louvain level %d: %d communities", level, g.n);
    }
    return memb;
}

// ---------------------------------------------------------------- bin splitting
// Recursively bipartition a community: sub-Louvain on the induced subgraph,
// agglomerate the sub-communities down to two by normalized connection, and
// accept the cut when its conductance is low and both sides are genome-sized.
static void split_rec(const Graph& g, const vector<int>& nodes, const vector<double>& blen,
                      vector<vector<int>>& out, int depth) {
    double bp = 0;
    for (int u : nodes) bp += blen[u];
    if (depth > 12 || bp < 2 * P.split_min_bp || nodes.size() < 20) { out.push_back(nodes); return; }
    unordered_map<int, int> loc;
    loc.reserve(nodes.size() * 2);
    for (size_t t = 0; t < nodes.size(); t++) loc[nodes[t]] = t;
    Graph h;
    h.n = nodes.size();
    h.self.assign(h.n, 0);
    h.off.assign(h.n + 1, 0);
    for (int t = 0; t < h.n; t++) {
        int u = nodes[t];
        for (int64_t e = g.off[u]; e < g.off[u + 1]; e++) {
            auto it = loc.find(g.adj[e]);
            if (it == loc.end()) continue;
            h.adj.push_back(it->second);
            h.w.push_back(g.w[e]);
        }
        h.off[t + 1] = h.adj.size();
    }
    QUIET = true;
    vector<int> sc = louvain(h, 1.0);
    QUIET = false;
    int np = 0;
    for (int c : sc) np = max(np, c + 1);
    if (np < 2) { out.push_back(nodes); return; }
    // part-level weights
    vector<vector<double>> W(np, vector<double>(np, 0));
    vector<double> vol(np, 0), pbp(np, 0);
    for (int t = 0; t < h.n; t++) {
        pbp[sc[t]] += blen[nodes[t]];
        for (int64_t e = h.off[t]; e < h.off[t + 1]; e++) {
            vol[sc[t]] += h.w[e];
            if (sc[h.adj[e]] != sc[t]) W[sc[t]][sc[h.adj[e]]] += h.w[e];
        }
    }
    vector<int> grp(np);
    iota(grp.begin(), grp.end(), 0);
    vector<int> alive(np, 1);
    int na = np;
    while (na > 2) {
        double best = -1;
        int ba = -1, bb = -1;
        for (int a = 0; a < np; a++) if (alive[a])
            for (int b = a + 1; b < np; b++) if (alive[b]) {
                double sc2 = W[a][b] / max(1e-12, min(vol[a], vol[b]));
                if (sc2 > best) { best = sc2; ba = a; bb = b; }
            }
        // merge bb into ba
        for (int c = 0; c < np; c++) {
            W[ba][c] += W[bb][c];
            W[c][ba] += W[c][bb];
            W[bb][c] = W[c][bb] = 0;
        }
        W[ba][ba] = 0;
        vol[ba] += vol[bb];
        pbp[ba] += pbp[bb];
        alive[bb] = 0;
        for (int& x : grp) if (x == bb) x = ba;
        na--;
    }
    int A = -1, B = -1;
    for (int a = 0; a < np; a++) if (alive[a]) { if (A < 0) A = a; else B = a; }
    vector<char> side(h.n);
    for (int t = 0; t < h.n; t++) side[t] = grp[sc[t]] == A ? 0 : 1;
    // 2-means refinement with the noise-aware contig-to-centroid distance
    vector<double> cen[2], ten[2];
    double wsum[2];
    auto centroids = [&]() {
        for (int z = 0; z < 2; z++) { cen[z].assign(S, 0); ten[z].assign(NT, 0); wsum[z] = 0; }
        for (int t = 0; t < h.n; t++) {
            int q = core_of[nodes[t]], z = side[t];
            double w = blen[nodes[t]];
            wsum[z] += w;
            for (int s2 = 0; s2 < S; s2++) cen[z][s2] += w * lcov[(size_t)q * S + s2];
            for (int k = 0; k < NT; k++) ten[z][k] += w * tnf[(size_t)q * NT + k];
        }
        for (int z = 0; z < 2; z++) {
            if (wsum[z] <= 0) continue;
            for (auto& x : cen[z]) x /= wsum[z];
            for (auto& x : ten[z]) x /= wsum[z];
        }
    };
    for (int it = 0; it < P.refine_it; it++) {
        centroids();
        if (wsum[0] <= 0 || wsum[1] <= 0) break;
        int changed = 0;
        for (int t = 0; t < h.n; t++) {
            int q = core_of[nodes[t]];
            double d[2];
            for (int z = 0; z < 2; z++) {
                double dt = 0, dc = 0;
                for (int k = 0; k < NT; k++) { double x = tnf[(size_t)q * NT + k] - ten[z][k]; dt += x * x; }
                for (int s2 = 0; s2 < S; s2++) {
                    double x = lcov[(size_t)q * S + s2] - cen[z][s2];
                    dc += x * x / (vcov[(size_t)q * S + s2] + P.tau * P.tau);
                }
                d[z] = dc + P.beta * dt / (sig_t[q] + P.tnf_b);
            }
            char nz = d[1] < d[0];
            if (nz != side[t]) { side[t] = nz; changed++; }
        }
        if (changed == 0) break;
    }
    centroids();
    double cut = 0, va = 0, vb = 0, pa = 0, pb = 0;
    for (int t = 0; t < h.n; t++) {
        (side[t] ? pb : pa) += blen[nodes[t]];
        for (int64_t e = h.off[t]; e < h.off[t + 1]; e++) {
            (side[t] ? vb : va) += h.w[e];
            if (side[h.adj[e]] != side[t]) cut += h.w[e];
        }
    }
    double phi = cut / max(1e-12, min(va, vb));
    double cdiff = 0, tdiff = 0;
    if (wsum[0] > 0 && wsum[1] > 0) {
        for (int s2 = 0; s2 < S; s2++) { double d = cen[0][s2] - cen[1][s2]; cdiff += d * d; }
        cdiff = sqrt(cdiff / max(S, 1));
        for (int k = 0; k < NT; k++) { double d = ten[0][k] - ten[1][k]; tdiff += d * d; }
    }
    bool ok = (phi < P.split_phi || (tdiff > P.split_td && phi < P.split_phi2)) && pa >= P.split_min_bp && pb >= P.split_min_bp;
    if (getenv("TB_DEBUG"))
        logmsg("split test depth %d: %.0f bp -> %.0f + %.0f, phi=%.4f cd=%.3f td=%.3f %s", depth, bp, pa, pb, phi, cdiff, tdiff, ok ? "SPLIT" : "");
    if (!ok) { out.push_back(nodes); return; }
    vector<int> na_, nb_;
    for (int t = 0; t < h.n; t++) (side[t] == 0 ? na_ : nb_).push_back(nodes[t]);
    split_rec(g, na_, blen, out, depth + 1);
    split_rec(g, nb_, blen, out, depth + 1);
}

// ---------------------------------------------------------------- main
int main(int argc, char** argv) {
    T0 = omp_get_wtime();
    if (argc < 6) {
        fprintf(stderr, "usage: tetrabin contigs.fna depth.tsv bams out.tsv threads\n");
        return 1;
    }
    string fna = argv[1], dep = argv[2], out = argv[4];
    int threads = max(1, atoi(argv[5]));
    omp_set_num_threads(threads);
    P.load();
    init_canon();

    read_depth(dep);
    int nall = contigs.size();
    logmsg("depth table: %d contigs, %d samples", nall, S);
    unordered_map<string, int> idx;
    idx.reserve(nall * 2);
    for (int i = 0; i < nall; i++) idx[contigs[i].name] = i;

    vector<int> selpos(nall, -1);
    for (int i = 0; i < nall; i++)
        if (contigs[i].len >= P.min_feat) { selpos[i] = sel.size(); sel.push_back(i); }
    N = sel.size();
    tnf.assign((size_t)N * NT, 0);
    read_fasta(fna, idx, selpos);
    logmsg("TNF computed for %d contigs >= %d bp", N, P.min_feat);

    // coverage features
    int Sx = S;
    lcov.assign((size_t)N * max(Sx, 1), 0);
    vcov.assign((size_t)N * max(Sx, 1), 1);
    sig_t.resize(N);
    const double eps = P.cov_eps;
    for (int q = 0; q < N; q++) {
        int i = sel[q];
        double L = contigs[i].len;
        sig_t[q] = P.tnf_a / L + P.tnf_b;
        for (int s = 0; s < S; s++) {
            double m = depth_m[(size_t)i * S + s], v = depth_v[(size_t)i * S + s];
            lcov[(size_t)q * S + s] = log(m + eps);
            vcov[(size_t)q * S + s] = 150.0 * (v + eps) / ((m + eps) * (m + eps) * L);
        }
    }

    // embedding: TNF scaled at reference length + coverage
    DE = NT + S;
    emb.assign((size_t)N * DE, 0);
    {
        double sref = P.tnf_a / 5000.0 + P.tnf_b;
        float wt = sqrt(P.beta / (2 * sref));
        float wc = 1.0 / sqrt(2 * P.tau * P.tau + 0.01);
        for (int q = 0; q < N; q++) {
            for (int k = 0; k < NT; k++) emb[(size_t)q * DE + k] = tnf[(size_t)q * NT + k] * wt;
            for (int s = 0; s < S; s++) emb[(size_t)q * DE + NT + s] = lcov[(size_t)q * S + s] * wc;
        }
    }

    // core set: contigs >= min_len
    vector<int> core;
    for (int q = 0; q < N; q++)
        if (contigs[sel[q]].len >= P.min_len) core.push_back(q);
    int NC = core.size();
    logmsg("core contigs >= %d bp: %d", P.min_len, NC);
    core_of = core;
    vector<int> coreid(N, -1);
    for (int c = 0; c < NC; c++) coreid[core[c]] = c;

    IVF ivf;
    ivf.build(core);
    logmsg("IVF built: %d lists", ivf.nlist);

    // kNN graph on core
    int K = P.K;
    vector<vector<pair<float, int>>> nbr(NC);
#pragma omp parallel
    {
        vector<pair<float, int>> cand, cd;
#pragma omp for schedule(dynamic, 64)
        for (int c = 0; c < NC; c++) {
            int q = core[c];
            ivf.query(q, P.KC, P.nprobe, cand, cd);
            vector<pair<float, int>> r;
            r.reserve(cand.size());
            for (auto& x : cand) {
                float d = full_dist(q, x.second);
                if (d < P.dmax) r.emplace_back(d, coreid[x.second]);
            }
            sort(r.begin(), r.end());
            if ((int)r.size() > K) r.resize(K);
            nbr[c] = move(r);
        }
    }
    logmsg("kNN done");

    // symmetric graph
    Graph g;
    g.n = NC;
    g.self.assign(NC, 0);
    {
        vector<vector<pair<int, double>>> a(NC);
        vector<vector<int>> nid(NC);
        for (int c = 0; c < NC; c++) {
            for (auto& x : nbr[c]) nid[c].push_back(x.second);
            nid[c].push_back(c);
            sort(nid[c].begin(), nid[c].end());
        }
        for (int c = 0; c < NC; c++)
            for (auto& x : nbr[c]) {
                double w = exp(-x.first / P.dscale);
                if (P.snn > 0) {
                    const auto& A = nid[c];
                    const auto& B = nid[x.second];
                    size_t ia = 0, ib = 0;
                    int sh = 0;
                    while (ia < A.size() && ib < B.size()) {
                        if (A[ia] < B[ib]) ia++;
                        else if (A[ia] > B[ib]) ib++;
                        else { sh++; ia++; ib++; }
                    }
                    double j = (double)sh / (A.size() + B.size() - sh);
                    w *= pow(j, P.snn);
                }
                a[c].emplace_back(x.second, w);
                a[x.second].emplace_back(c, w);
            }
        g.off.assign(NC + 1, 0);
        for (int c = 0; c < NC; c++) {
            auto& v = a[c];
            sort(v.begin(), v.end());
            int o = 0;
            for (size_t t = 0; t < v.size(); t++) {
                if (o > 0 && v[o - 1].first == v[t].first) { v[o - 1].second = max(v[o - 1].second, v[t].second); continue; }
                v[o++] = v[t];
            }
            v.resize(o);
            g.off[c + 1] = g.off[c] + o;
        }
        g.adj.resize(g.off[NC]);
        g.w.resize(g.off[NC]);
        for (int c = 0; c < NC; c++) {
            int64_t p = g.off[c];
            for (auto& x : a[c]) { g.adj[p] = x.first; g.w[p] = x.second; p++; }
        }
    }
    logmsg("graph: %d nodes, %lld edges", NC, (long long)g.off[NC] / 2);

    // modularity resolution scaled with graph size so that the critical
    // community size (in contigs) stays roughly constant across datasets
    double gamma = P.gamma > 0 ? P.gamma : max(1.0, NC / P.ntarget);
    logmsg("louvain resolution %.2f", gamma);
    vector<int> memb = louvain(g, gamma);

    // split disconnected communities
    {
        vector<int> comp(NC, -1);
        int nc = 0;
        vector<int> st;
        for (int s = 0; s < NC; s++) {
            if (comp[s] >= 0) continue;
            comp[s] = nc;
            st.push_back(s);
            while (!st.empty()) {
                int u = st.back(); st.pop_back();
                for (int64_t e = g.off[u]; e < g.off[u + 1]; e++) {
                    int v = g.adj[e];
                    if (comp[v] < 0 && memb[v] == memb[u]) { comp[v] = nc; st.push_back(v); }
                }
            }
            nc++;
        }
        memb = comp;
    }

    // merge over-segmented fragments: greedy agglomeration of communities by
    // normalized connectivity W(A,B)/min(vol A, vol B) (large genomes exceed the
    // critical community size of modularity and get shattered by Louvain)
    if (P.merge_phi < 1) {
        int nb0 = 0;
        for (int m : memb) nb0 = max(nb0, m + 1);
        vector<unordered_map<int, double>> W(nb0);
        vector<double> vol(nb0, 0);
        vector<vector<double>> ct(nb0, vector<double>(NT, 0));
        vector<double> cw(nb0, 0);
        for (int c = 0; c < NC; c++) {
            int a = memb[c];
            double L = contigs[sel[core[c]]].len;
            cw[a] += L;
            for (int k = 0; k < NT; k++) ct[a][k] += L * tnf[(size_t)core[c] * NT + k];
            for (int64_t e = g.off[c]; e < g.off[c + 1]; e++) {
                vol[a] += g.w[e];
                int b = memb[g.adj[e]];
                if (b != a) W[a][b] += g.w[e];
            }
        }
        vector<int> uf(nb0);
        iota(uf.begin(), uf.end(), 0);
        vector<int> ver(nb0, 0);
        auto tdist = [&](int a, int b) {
            double d = 0;
            for (int k = 0; k < NT; k++) { double x = ct[a][k] / cw[a] - ct[b][k] / cw[b]; d += x * x; }
            return d;
        };
        auto score = [&](int a, int b) {
            auto it = W[a].find(b);
            if (it == W[a].end()) return 0.0;
            return it->second / max(1e-12, min(vol[a], vol[b]));
        };
        struct HE { double s; int a, b, va, vb; bool operator<(const HE& o) const { return s < o.s; } };
        vector<HE> heap;
        for (int a = 0; a < nb0; a++)
            for (auto& kv : W[a]) if (kv.first > a) {
                double sc = score(a, kv.first);
                if (sc > P.merge_phi) heap.push_back({sc, a, kv.first, 0, 0});
            }
        make_heap(heap.begin(), heap.end());
        int merges = 0;
        while (!heap.empty()) {
            pop_heap(heap.begin(), heap.end());
            HE h = heap.back();
            heap.pop_back();
            if (uf[h.a] != h.a || uf[h.b] != h.b || ver[h.a] != h.va || ver[h.b] != h.vb) continue;
            if (tdist(h.a, h.b) > P.split_td) continue;
            // merge b into a
            int a = h.a, b = h.b;
            uf[b] = a;
            vol[a] += vol[b];
            cw[a] += cw[b];
            for (int k = 0; k < NT; k++) ct[a][k] += ct[b][k];
            for (auto& kv : W[b]) {
                int c = kv.first;
                if (c == a) continue;
                W[a][c] += kv.second;
                W[c][a] += kv.second;
                W[c].erase(b);
            }
            W[a].erase(b);
            W[b].clear();
            ver[a]++;
            merges++;
            for (auto& kv : W[a]) {
                int c = kv.first;
                double sc = score(a, c);
                if (sc > P.merge_phi) {
                    heap.push_back({sc, a, c, ver[a], ver[c]});
                    push_heap(heap.begin(), heap.end());
                }
            }
        }
        // resolve union-find (all roots point to themselves; chains are 1 deep per merge, follow)
        for (int c = 0; c < NC; c++) {
            int r = memb[c];
            while (uf[r] != r) r = uf[r];
            memb[c] = r;
        }
        logmsg("fragment merging: %d merges", merges);
    }

    // recursive splitting of merged look-alike genomes
    {
        int nb0 = 0;
        for (int m : memb) nb0 = max(nb0, m + 1);
        vector<vector<int>> groups(nb0);
        for (int c = 0; c < NC; c++) groups[memb[c]].push_back(c);
        vector<double> blen(NC);
        for (int c = 0; c < NC; c++) blen[c] = contigs[sel[core[c]]].len;
        vector<vector<vector<int>>> res(nb0);
#pragma omp parallel for schedule(dynamic, 1)
        for (int b = 0; b < nb0; b++) split_rec(g, groups[b], blen, res[b], 0);
        int nid = 0;
        for (int b = 0; b < nb0; b++)
            for (auto& part : res[b]) { for (int c : part) memb[c] = nid; nid++; }
        logmsg("splitting: %d -> %d communities", nb0, nid);
    }

    // centroid reassignment + outlier removal
    {
        int nb0 = 0;
        for (int m : memb) nb0 = max(nb0, m + 1);
        vector<double> ccov, ctnf, cbp;
        auto centroids = [&]() {
            ccov.assign((size_t)nb0 * S, 0);
            ctnf.assign((size_t)nb0 * NT, 0);
            cbp.assign(nb0, 0);
            for (int c = 0; c < NC; c++) {
                int b = memb[c];
                if (b < 0) continue;
                int q = core[c];
                double w = contigs[sel[q]].len;
                cbp[b] += w;
                for (int s2 = 0; s2 < S; s2++) ccov[(size_t)b * S + s2] += w * lcov[(size_t)q * S + s2];
                for (int k = 0; k < NT; k++) ctnf[(size_t)b * NT + k] += w * tnf[(size_t)q * NT + k];
            }
            for (int b = 0; b < nb0; b++) {
                if (cbp[b] <= 0) continue;
                for (int s2 = 0; s2 < S; s2++) ccov[(size_t)b * S + s2] /= cbp[b];
                for (int k = 0; k < NT; k++) ctnf[(size_t)b * NT + k] /= cbp[b];
            }
        };
        auto cdist = [&](int q, int b) {
            double dt = 0, dc = 0;
            for (int k = 0; k < NT; k++) { double x = tnf[(size_t)q * NT + k] - ctnf[(size_t)b * NT + k]; dt += x * x; }
            for (int s2 = 0; s2 < S; s2++) {
                double x = lcov[(size_t)q * S + s2] - ccov[(size_t)b * S + s2];
                dc += x * x / (vcov[(size_t)q * S + s2] + P.tau * P.tau);
            }
            return dc + P.beta * dt / (sig_t[q] + P.tnf_b);
        };
        vector<float> down(NC, 0);
        for (int it = 0; it < P.reassign_it; it++) {
            centroids();
            vector<int> nm(memb);
            int moved = 0;
#pragma omp parallel for schedule(dynamic, 256) reduction(+ : moved)
            for (int c = 0; c < NC; c++) {
                int q = core[c];
                int best = memb[c];
                double bd = best >= 0 ? cdist(q, best) : 1e30;
                for (int64_t e = g.off[c]; e < g.off[c + 1]; e++) {
                    int b = memb[g.adj[e]];
                    if (b < 0 || b == best || cbp[b] < P.min_bin) continue;
                    double d = cdist(q, b);
                    if (d < bd * P.reassign_margin) { bd = d; best = b; }
                }
                if (best != memb[c]) moved++;
                nm[c] = best;
            }
            memb = nm;
            logmsg("reassign iteration %d: %d moved", it, moved);
            if (moved == 0) break;
        }
        centroids();
        int removed = 0;
        const char* dump = getenv("TB_DUMP");
        FILE* fd = dump ? fopen(dump, "w") : nullptr;
        for (int c = 0; c < NC; c++) {
            if (memb[c] < 0) continue;
            int q = core[c];
            double d = cdist(q, memb[c]);
            if (fd) fprintf(fd, "%s\t%d\t%d\t%.3f\n", contigs[sel[q]].name.c_str(), memb[c], contigs[sel[q]].len, d);
            if (d > P.outlier_d) { memb[c] = -1; removed++; }
        }
        if (fd) fclose(fd);
        logmsg("outliers removed: %d", removed);
    }

    // bin sizes
    int nb = 0;
    for (int m : memb) nb = max(nb, m + 1);
    vector<double> bsize(nb, 0);
    for (int c = 0; c < NC; c++) if (memb[c] >= 0) bsize[memb[c]] += contigs[sel[core[c]]].len;

    // label per feature contig
    vector<int> label(N, -1);
    for (int c = 0; c < NC; c++) label[core[c]] = memb[c];

    // recruit short contigs (min_feat <= len < min_len)
    {
        vector<int> shortc;
        for (int q = 0; q < N; q++)
            if (coreid[q] < 0) shortc.push_back(q);
        int rec = 0;
#pragma omp parallel
        {
            vector<pair<float, int>> cand, cd;
#pragma omp for schedule(dynamic, 64) reduction(+ : rec)
            for (size_t t = 0; t < shortc.size(); t++) {
                int q = shortc[t];
                ivf.query(q, P.KC, P.nprobe, cand, cd);
                vector<pair<float, int>> r;
                for (auto& x : cand) r.emplace_back(full_dist(q, x.second), x.second);
                sort(r.begin(), r.end());
                int kk = min<int>(r.size(), 7);
                if (kk == 0 || r[0].first > P.rec_dmax) continue;
                // vote weighted
                unordered_map<int, double> vote;
                double tw = 0;
                for (int u = 0; u < kk; u++) {
                    double w = exp(-r[u].first / P.dscale);
                    int mb = memb[coreid[r[u].second]];
                    if (mb >= 0) vote[mb] += w;
                    tw += w;
                }
                int best = -1;
                double bw = 0;
                for (auto& kv : vote) if (kv.second > bw) { bw = kv.second; best = kv.first; }
                if (bw >= 0.8 * tw) { label[q] = best; rec++; }
            }
        }
        logmsg("recruited %d of %zu short contigs", rec, shortc.size());
    }

    FILE* fo = fopen(out.c_str(), "w");
    if (!fo) { fprintf(stderr, "cannot write %s\n", out.c_str()); return 1; }
    int nout = 0, rows = 0;
    vector<int> used(nb, 0);
    for (int q = 0; q < N; q++) {
        int b = label[q];
        if (b < 0 || bsize[b] < P.min_bin) continue;
        fprintf(fo, "%s\tbin_%d\n", contigs[sel[q]].name.c_str(), b);
        rows++;
        if (!used[b]) { used[b] = 1; nout++; }
    }
    if (rows == 0) {
        // never leave an empty result: relax the bin-size filter, then fall back to one bin
        for (int q = 0; q < N; q++)
            if (label[q] >= 0) { fprintf(fo, "%s\tbin_%d\n", contigs[sel[q]].name.c_str(), label[q]); rows++; }
        if (rows == 0)
            for (int i = 0; i < nall; i++) { fprintf(fo, "%s\tbin_0\n", contigs[i].name.c_str()); rows++; }
    }
    fclose(fo);
    logmsg("wrote %d contigs in %d bins", rows, nout);
    return 0;
}
