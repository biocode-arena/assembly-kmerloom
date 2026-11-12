// KmerLoom - long-read bridging: unitigs (>= minLen) are anchors; raw long reads are threaded over the
// anchors with unique sampled k-mers; two anchor ends are joined when the reads agree on a unique,
// mutually-best, dominant partner. Collapsed-repeat anchors (several well supported partners at one end)
// are skipped over, the sequence between two joined anchors is taken from the best supporting read.
#pragma once
#include "common.h"
#include "graph.h"
#include <array>

struct BridgeParams {
    int k = 25;
    int sshift = 3;
    int minHits = 3;
    int minSupport = 3;
    double dom = 0.2;
    bool graphFill = false;
    bool consensus = true;     // multi-read consensus of the sequence between joined anchors
    double relSupport = 0.03;  // a join needs at least this fraction of the reads leaving either anchor end
    int endSlack = 150;
    int maxGap = 100000;
    u64 minRead = 1000;
};

static std::string revcomp_str(const std::string& x) {
    std::string y(x.rbegin(), x.rend());
    for (auto& c : y) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
    return y;
}

// banded global alignment (edit distance) of candidate C to backbone B; fills per-backbone-position
// votes (cnt) and insertion strings (ins[i] = inserted before backbone position i). Returns false if the
// alignment leaves the band or is too divergent.
static bool band_vote(const std::string& B, const std::string& C, std::vector<std::array<u16, 5>>& cnt,
                      std::vector<std::vector<std::string>>& ins) {
    long n = (long)B.size(), m = (long)C.size();
    if (n == 0 || m == 0) return false;
    long w = 40 + std::labs(n - m) + n / 40;
    if (w > 600) return false;
    long bw = 2 * w + 1;
    auto center = [&](long i) { return i * m / n; };
    const int INF = 1 << 29;
    std::vector<int> prev(bw, INF), cur(bw, INF);
    std::vector<u8> tb((size_t)(n + 1) * bw, 3);
    for (long j = 0; j <= std::min(m, w); j++) { prev[j - (center(0) - w)] = (int)j; tb[j - (center(0) - w)] = 2; }
    for (long i = 1; i <= n; i++) {
        long lo = center(i) - w, plo = center(i - 1) - w;
        std::fill(cur.begin(), cur.end(), INF);
        long j0 = std::max(0L, lo), j1 = std::min(m, lo + bw - 1);
        for (long j = j0; j <= j1; j++) {
            int best = INF; u8 mv = 3;
            long pj = j - plo;  // index of column j in the previous row
            if (pj >= 0 && pj < bw && prev[pj] < INF) { best = prev[pj] + 1; mv = 1; }                    // backbone base deleted
            if (j > 0 && pj - 1 >= 0 && pj - 1 < bw && prev[pj - 1] < INF) {
                int v = prev[pj - 1] + (B[i - 1] != C[j - 1]);
                if (v <= best) { best = v; mv = 0; }
            }
            if (j > j0 && cur[j - 1 - lo] < INF) { int v = cur[j - 1 - lo] + 1; if (v < best) { best = v; mv = 2; } }
            cur[j - lo] = best;
            tb[(size_t)i * bw + (j - lo)] = mv;
        }
        prev.swap(cur);
    }
    long lastlo = center(n) - w;
    if (m - lastlo < 0 || m - lastlo >= bw || prev[m - lastlo] >= INF) return false;
    if (prev[m - lastlo] > 0.25 * n + 10) return false;
    long i = n, j = m;
    std::string pend;
    auto code = [](char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3; };
    while (i > 0 || j > 0) {
        long lo = center(i) - w;
        if (j - lo < 0 || j - lo >= bw) return false;
        u8 mv = tb[(size_t)i * bw + (j - lo)];
        if (mv == 3) return false;
        if (mv == 2) { pend.push_back(C[j - 1]); j--; continue; }
        // moving up a row: flush insertions collected after backbone position i-1 ... they sit before position i
        if (!pend.empty()) { std::reverse(pend.begin(), pend.end()); if (i < n) ins[i].push_back(pend); pend.clear(); }
        if (mv == 0) { cnt[i - 1][code(C[j - 1])]++; i--; j--; }
        else { cnt[i - 1][4]++; i--; }
    }
    return true;
}

// consensus of the region between two anchors: backbone = representative read window (with F flanking
// bases on each side), others = the same window from further supporting reads. Returns the consensus of
// backbone[F, n-F).
static bool gap_consensus(const std::string& B, const std::vector<std::string>& others, int F, std::string& fill) {
    long n = (long)B.size();
    if (n < 2 * F + 1) return false;
    std::vector<std::array<u16, 5>> cnt(n);
    for (auto& c : cnt) c = {0, 0, 0, 0, 0};
    std::vector<std::vector<std::string>> ins(n + 1);
    int nv = 1;
    for (auto& C : others) if (band_vote(B, C, cnt, ins)) nv++;
    if (nv < 4) return false;
    auto code = [](char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3; };
    std::string cons;
    size_t so = 0, eo = 0;
    for (long i = 0; i < n; i++) {
        if (ins[i].size() * 2 > (size_t)nv) {
            // most common inserted string
            size_t bi = 0, bc = 0;
            for (size_t a = 0; a < ins[i].size(); a++) {
                size_t c = 0;
                for (size_t b = 0; b < ins[i].size(); b++) if (ins[i][b] == ins[i][a]) c++;
                if (c > bc) { bc = c; bi = a; }
            }
            cons += ins[i][bi];
        }
        if (i == F) so = cons.size();
        if (i == n - F) eo = cons.size();
        int bb = code(B[i]);
        int best = bb, bestc = cnt[i][bb] + 1;
        for (int x = 0; x < 5; x++) if (x != bb && cnt[i][x] > bestc) { best = x; bestc = cnt[i][x]; }
        if (best < 4) cons.push_back("ACGT"[best]);
    }
    if (eo < so) return false;
    fill = cons.substr(so, eo - so);
    return true;
}

struct BTrav { u32 aid; u8 strand; u32 rfirst, rlast, ufirst, ulast, nh; };
struct BRead { u32 store, read, tb, te; };
struct BLink { u64 a, b; int g; u32 store, read, ra, rb; u8 q; };

static void bridge_long(const std::vector<Contig>& unitigs, const std::vector<ReadStore>& raw, int K, size_t minLen,
                        const BridgeParams& bp, std::vector<Contig>& out) {
    const int k = bp.k;
    std::vector<u32> anchors;
    for (size_t i = 0; i < unitigs.size(); i++) if (unitigs[i].seq.size() >= minLen) anchors.push_back((u32)i);
    size_t nA = anchors.size();
    out.clear();
    if (nA == 0) return;
    // ---- index of unique sampled k-mers
    u64 totb = 0;
    for (auto& u : unitigs) totb += u.seq.size();
    u64 tsz = 1 << 16;
    while (tsz < (totb >> bp.sshift) * 3) tsz <<= 1;
    const u64 tmask = tsz - 1, smask = (1ULL << bp.sshift) - 1, kmask = (1ULL << (2 * k)) - 1;
    const u64 DUP = ~0ULL;
    std::vector<u64> keys(tsz, 0), vals(tsz, 0);
    std::vector<long> aidOf(unitigs.size(), -1);
    for (size_t ai = 0; ai < nA; ai++) aidOf[anchors[ai]] = (long)ai;
    // every unitig is scanned: a k-mer occurring in two unitigs (or twice) is not unique -> DUP;
    // k-mers of non-anchor unitigs are stored as DUP right away
    for (size_t ui = 0; ui < unitigs.size(); ui++) {
        const std::string& s = unitigs[ui].seq;
        long ai = aidOf[ui];
        u64 f = 0, r = 0;
        for (size_t i = 0; i < s.size(); i++) {
            u64 c = s[i] == 'A' ? 0 : s[i] == 'C' ? 1 : s[i] == 'G' ? 2 : 3;
            f = ((f << 2) | c) & kmask;
            r = (r >> 2) | ((3 - c) << (2 * (k - 1)));
            if (i + 1 < (size_t)k) continue;
            u64 cn = f < r ? f : r;
            u64 h = mix64(cn);
            if (h & smask) continue;
            u64 val = ai < 0 ? DUP : (((u64)(ai + 1) << 32) | ((u64)(i + 1 - k) << 1) | (f < r ? 1 : 0));
            u64 p = (h >> 8) & tmask;
            for (;;) {
                if (vals[p] == 0) { keys[p] = cn; vals[p] = val; break; }
                if (keys[p] == cn) { vals[p] = DUP; break; }
                p = (p + 1) & tmask;
            }
        }
    }
    // ---- thread reads over anchors
    std::vector<std::vector<BTrav>> ttr(NT);
    std::vector<std::vector<BRead>> trd(NT);
    for (size_t si = 0; si < raw.size(); si++) {
        const ReadStore& st = raw[si];
        pfor(st.n(), 256, [&](size_t b, size_t e, int tid) {
            struct H { u32 rpos, aid, upos; u8 strand; };
            std::vector<H> hits;
            std::vector<BTrav> gr;
            for (size_t ri = b; ri < e; ri++) {
                u64 off = st.off[ri], L = st.len(ri);
                if (L < bp.minRead) continue;
                hits.clear();
                u64 f = 0, r = 0;
                for (u64 i = 0; i < L; i++) {
                    u64 c = st.get(off + i);
                    f = ((f << 2) | c) & kmask;
                    r = (r >> 2) | ((3 - c) << (2 * (k - 1)));
                    if (i + 1 < (u64)k) continue;
                    u64 cn = f < r ? f : r;
                    u64 h = mix64(cn);
                    if (h & smask) continue;
                    u64 p = (h >> 8) & tmask;
                    for (;;) {
                        if (vals[p] == 0) break;
                        if (keys[p] == cn) {
                            u64 v = vals[p];
                            if (v != DUP) {
                                u32 aid = (u32)(v >> 32) - 1;
                                u32 upos = (u32)((v & 0xffffffffULL) >> 1);
                                bool same = ((v & 1) != 0) == (f < r);
                                u32 ulen = (u32)unitigs[anchors[aid]].seq.size();
                                hits.push_back({(u32)(i + 1 - k), aid, same ? upos : ulen - k - upos, (u8)(same ? 0 : 1)});
                            }
                            break;
                        }
                        p = (p + 1) & tmask;
                    }
                }
                if (hits.size() < (size_t)bp.minHits) continue;
                gr.clear();
                BTrav cur{}; bool open = false;
                auto closeg = [&]() {
                    if (!open) return;
                    open = false;
                    if ((int)cur.nh < bp.minHits) return;
                    if (!gr.empty()) {
                        BTrav& pv = gr.back();
                        if (pv.aid == cur.aid && pv.strand == cur.strand && cur.ufirst > pv.ulast) {
                            long d1 = (long)pv.rlast - pv.ulast, d2 = (long)cur.rfirst - cur.ufirst;
                            if (std::labs(d1 - d2) <= 50 + (long)(cur.rfirst - pv.rlast) / 8) {
                                pv.rlast = cur.rlast; pv.ulast = cur.ulast; pv.nh += cur.nh;
                                return;
                            }
                        }
                    }
                    gr.push_back(cur);
                };
                for (auto& hh : hits) {
                    if (open && hh.aid == cur.aid && hh.strand == cur.strand && hh.upos > cur.ulast) {
                        long d1 = (long)cur.rlast - cur.ulast, d2 = (long)hh.rpos - hh.upos;
                        if (std::labs(d1 - d2) <= 50 + (long)(hh.rpos - cur.rlast) / 8) {
                            cur.rlast = hh.rpos; cur.ulast = hh.upos; cur.nh++;
                            continue;
                        }
                    }
                    closeg();
                    cur.aid = hh.aid; cur.strand = hh.strand; cur.rfirst = cur.rlast = hh.rpos; cur.ufirst = cur.ulast = hh.upos; cur.nh = 1;
                    open = true;
                }
                closeg();
                if (gr.size() < 2) continue;
                BRead br{(u32)si, (u32)ri, (u32)ttr[tid].size(), (u32)(ttr[tid].size() + gr.size())};
                ttr[tid].insert(ttr[tid].end(), gr.begin(), gr.end());
                trd[tid].push_back(br);
            }
        });
    }
    std::vector<u64>().swap(keys);
    std::vector<u64>().swap(vals);
    auto alen = [&](u32 aid) { return (long)unitigs[anchors[aid]].seq.size(); };
    // link between two consecutive traversals of one read (A then B); returns false if the read does not
    // leave A through its end / enter B at its start
    auto mklink = [&](const BTrav& A, const BTrav& B, const BRead& rd, BLink& l) -> bool {
        long la = alen(A.aid);
        if (la - ((long)A.ulast + k) > bp.endSlack + K) return false;
        if ((long)B.ufirst > bp.endSlack + K) return false;
        long endA = (long)A.rlast + (la - A.ulast);
        long startB = (long)B.rfirst - B.ufirst;
        long g = startB - endA;
        if (g < -(long)(K + 100) || g > bp.maxGap) return false;
        l.a = (u64)A.aid * 2 + (A.strand == 0 ? 1 : 0);
        l.b = (u64)B.aid * 2 + (B.strand == 0 ? 0 : 1);
        l.g = (int)g;
        l.store = rd.store; l.read = rd.read;
        l.ra = (u32)std::max(0L, endA); l.rb = (u32)std::max(0L, startB);
        const ReadStore& st = raw[rd.store];
        l.q = st.q.empty() ? 0 : st.q[rd.read];
        return true;
    };
    struct PS { u64 e, p; u32 n; };
    auto endstats = [&](std::vector<BLink>& links, std::vector<PS>& ps) {
        // links sorted by (lo,hi); produce (end, partner, count) sorted by end, count desc
        ps.clear();
        for (size_t i = 0; i < links.size();) {
            u64 lo = std::min(links[i].a, links[i].b), hi = std::max(links[i].a, links[i].b);
            size_t j = i;
            while (j < links.size() && std::min(links[j].a, links[j].b) == lo && std::max(links[j].a, links[j].b) == hi) j++;
            ps.push_back({lo, hi, (u32)(j - i)});
            if (hi != lo) ps.push_back({hi, lo, (u32)(j - i)});
            i = j;
        }
        std::sort(ps.begin(), ps.end(), [](const PS& x, const PS& y) { return x.e != y.e ? x.e < y.e : x.n > y.n; });
    };
    auto linkless = [](const BLink& x, const BLink& y) {
        u64 xl = std::min(x.a, x.b), xh = std::max(x.a, x.b), yl = std::min(y.a, y.b), yh = std::max(y.a, y.b);
        if (xl != yl) return xl < yl;
        if (xh != yh) return xh < yh;
        return x.g < y.g;
    };
    // ---- pass 1: consecutive anchors -> repeat anchors
    std::vector<u8> repeat(nA, 0);
    std::vector<BLink> links;
    std::vector<PS> ps;
    for (int t = 0; t < NT; t++)
        for (auto& rd : trd[t])
            for (u32 i = rd.tb; i + 1 < rd.te; i++) {
                BLink l;
                // self links (tandem copies, circles) take part as ordinary partners
                if (mklink(ttr[t][i], ttr[t][i + 1], rd, l)) links.push_back(l);
            }
    std::sort(links.begin(), links.end(), linkless);
    endstats(links, ps);
    size_t nrep = 0;
    std::vector<u32> tot1(2 * nA, 0);  // reads leaving each anchor end towards any next anchor
    for (size_t i = 0; i < ps.size();) {
        size_t j = i;
        while (j < ps.size() && ps[j].e == ps[i].e) j++;
        for (size_t t = i; t < j; t++) tot1[ps[i].e] += ps[t].n;
        if (j - i >= 2) {
            u32 top = ps[i].n;
            if (ps[i + 1].n >= std::max<u32>(bp.minSupport, (u32)ceil(bp.dom * top))) { if (!repeat[ps[i].e >> 1]) nrep++; repeat[ps[i].e >> 1] = 1; }
        }
        i = j;
    }
    size_t nl1 = links.size();
    // ---- pass 2: links between consecutive non-repeat anchors
    links.clear();
    for (int t = 0; t < NT; t++)
        for (auto& rd : trd[t]) {
            long prev = -1;
            for (u32 i = rd.tb; i < rd.te; i++) {
                if (repeat[ttr[t][i].aid]) continue;
                if (prev >= 0) {
                    BLink l;
                    if (mklink(ttr[t][prev], ttr[t][i], rd, l)) links.push_back(l);
                }
                prev = i;
            }
        }
    std::sort(links.begin(), links.end(), linkless);
    endstats(links, ps);
    std::vector<long> best(2 * nA, -1), bestN(2 * nA, 0), secondN(2 * nA, 0);
    for (size_t i = 0; i < ps.size();) {
        size_t j = i;
        while (j < ps.size() && ps[j].e == ps[i].e) j++;
        best[ps[i].e] = (long)ps[i].p; bestN[ps[i].e] = ps[i].n;
        if (j - i >= 2) secondN[ps[i].e] = ps[i + 1].n;
        i = j;
    }
    std::vector<long> partner(2 * nA, -1), rep(2 * nA, -1);
    std::vector<std::vector<long>> jc(2 * nA);
    size_t njoin = 0;
    for (size_t i = 0; i < links.size();) {
        u64 lo = std::min(links[i].a, links[i].b), hi = std::max(links[i].a, links[i].b);
        size_t j = i;
        while (j < links.size() && std::min(links[j].a, links[j].b) == lo && std::max(links[j].a, links[j].b) == hi) j++;
        size_t n = j - i;
        if (lo != hi && (lo >> 1) != (hi >> 1) && n >= (size_t)bp.minSupport && best[lo] == (long)hi && best[hi] == (long)lo &&
            n >= bp.relSupport * tot1[lo] && n >= bp.relSupport * tot1[hi] &&
            secondN[lo] <= bp.dom * n && secondN[hi] <= bp.dom * n) {
            int med = links[i + n / 2].g;
            int tol = std::max(2, std::abs(med) / 50);
            long bi = -1;
            for (size_t t = i; t < j; t++)
                if (std::abs(links[t].g - med) <= tol && (bi < 0 || links[t].q > links[bi].q)) bi = (long)t;
            if (getenv("ASM_BDEBUG"))
                fprintf(stderr, "JOIN a=%llu(len %ld) b=%llu(len %ld) n=%zu second=%ld/%ld med=%d\n", (unsigned long long)lo, alen((u32)(lo >> 1)),
                        (unsigned long long)hi, alen((u32)(hi >> 1)), n, secondN[lo], secondN[hi], med);
            partner[lo] = (long)hi; partner[hi] = (long)lo;
            rep[lo] = rep[hi] = bi;
            {   // up to 8 further supporting reads (best quality first) for the gap consensus
                std::vector<long> cs;
                for (size_t t = i; t < j; t++) if ((long)t != bi && std::abs(links[t].g - med) <= 3 * tol + 10) cs.push_back((long)t);
                std::sort(cs.begin(), cs.end(), [&](long x, long y) { return links[x].q > links[y].q; });
                if (cs.size() > 8) cs.resize(8);
                jc[lo] = cs;
            }
            njoin++;
        }
        i = j;
    }
    // ---- repeat anchors that were bridged over at least once are not output separately
    std::vector<u8> consumed(nA, 0);
    for (int t = 0; t < NT; t++)
        for (auto& rd : trd[t]) {
            long prev = -1;
            for (u32 i = rd.tb; i < rd.te; i++) {
                if (repeat[ttr[t][i].aid]) continue;
                if (prev >= 0 && i - prev > 1) {
                    const BTrav& A = ttr[t][prev]; const BTrav& B = ttr[t][i];
                    u64 a = (u64)A.aid * 2 + (A.strand == 0 ? 1 : 0), b = (u64)B.aid * 2 + (B.strand == 0 ? 0 : 1);
                    if (partner[a] == (long)b)
                        for (u32 x = (u32)prev + 1; x < i; x++) consumed[ttr[t][x].aid] = 1;
                }
                prev = i;
            }
        }
    // ---- unitig adjacency ((K-1)-overlaps) for graph-guided gap filling
    const int K1 = K - 1;
    auto code = [](char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3; };
    auto obase = [&](u32 uid, int rev, size_t i) -> int {
        const std::string& q = unitigs[uid].seq;
        return rev ? 3 - code(q[q.size() - 1 - i]) : code(q[i]);
    };
    auto hrange = [&](u32 uid, int rev, size_t st) {
        u64 h = 1469598103934665603ULL;
        for (int i = 0; i < K1; i++) { h ^= (u64)(obase(uid, rev, st + i) + 1); h *= 1099511628211ULL; }
        return h;
    };
    std::vector<std::pair<u64, u32>> pre(2 * unitigs.size());
    pfor(unitigs.size(), 1024, [&](size_t b, size_t e, int) {
        for (size_t ui = b; ui < e; ui++)
            for (int rv = 0; rv < 2; rv++)
                pre[2 * ui + rv] = {unitigs[ui].seq.size() >= (size_t)K ? hrange((u32)ui, rv, 0) : 0, (u32)(ui * 2 + rv)};
    });
    std::sort(pre.begin(), pre.end());
    auto succs = [&](u32 ou, std::vector<u32>& ov) {
        ov.clear();
        u32 uid = ou >> 1; int rv = ou & 1;
        size_t len = unitigs[uid].seq.size();
        if (len < (size_t)K) return;
        u64 h = hrange(uid, rv, len - K1);
        auto it = std::lower_bound(pre.begin(), pre.end(), std::make_pair(h, (u32)0));
        for (; it != pre.end() && it->first == h; ++it) {
            u32 v = it->second;
            if (unitigs[v >> 1].seq.size() < (size_t)K) continue;
            bool eq = true;
            for (int i = 0; i < K1 && eq; i++) eq = obase(v >> 1, v & 1, i) == obase(uid, rv, len - K1 + i);
            if (eq) ov.push_back(v);
        }
    };
    auto newbases = [&](u32 ov, std::string& dst, size_t maxn) {
        size_t len = unitigs[ov >> 1].seq.size();
        for (size_t i = K1; i < len && maxn > 0; i++, maxn--) dst.push_back("ACGT"[obase(ov >> 1, ov & 1, i)]);
    };
    std::vector<u32> stamp(65536, 0);
    u32 sid = 0;
    // walk the unitig graph from oriented unitig a to oriented unitig b, choosing at forks the branch that
    // agrees with the read (guide = read sequence starting right after a); returns the exact graph sequence
    // between a and b
    auto guided = [&](u32 a, u32 b, const std::string& guide, long g, std::string& fill) -> bool {
        std::vector<u32> cands, c2;
        std::string newseq, la;
        u32 cur = a;
        long N = 0, tol = std::max(20L, g / 20);
        for (int step = 0; step < 100000; step++) {
            succs(cur, cands);
            if (cands.empty()) return false;
            bool hasB = false;
            for (u32 v : cands) if (v == b) hasB = true;
            if (hasB && std::labs(N - K1 - g) <= tol) {
                if (N < K1) return false;
                fill = newseq.substr(0, N - K1);
                return true;
            }
            long bestv = -1;
            if (cands.size() == 1) { if (cands[0] == b) return false; bestv = cands[0]; }
            else {
                long W = 30 + N / 40;
                long lo = std::max(0L, N - W), hi = std::min((long)guide.size(), N + 90 + W);
                if (++sid == 0) { std::fill(stamp.begin(), stamp.end(), 0); sid = 1; }
                u32 cd = 0;
                for (long i = lo; i < hi; i++) {
                    cd = ((cd << 2) | (u32)code(guide[i])) & 0xffff;
                    if (i - lo >= 7) stamp[cd] = sid;
                }
                double bs = -1, second = -1;
                for (u32 v : cands) {
                    if (v == b) continue;
                    la.clear();
                    newbases(v, la, 80);
                    u32 w = v;
                    for (int ext = 0; ext < 64 && la.size() < 80; ext++) {
                        succs(w, c2);
                        if (c2.size() != 1) break;
                        w = c2[0];
                        newbases(w, la, 80 - la.size());
                    }
                    if (la.size() < 8) continue;
                    u32 c8 = 0; int hit = 0, tot = 0;
                    for (size_t i = 0; i < la.size(); i++) {
                        c8 = ((c8 << 2) | (u32)code(la[i])) & 0xffff;
                        if (i >= 7) { tot++; if (stamp[c8] == sid) hit++; }
                    }
                    double sc = (double)hit / tot;
                    if (sc > bs) { second = bs; bs = sc; bestv = v; }
                    else if (sc > second) second = sc;
                }
                if (bestv < 0 || bs < 0.3) return false;
            }
            size_t before = newseq.size();
            newbases((u32)bestv, newseq, (size_t)-1);
            N += (long)(newseq.size() - before);
            cur = (u32)bestv;
            if (N > g + K1 + tol + 10) return false;
        }
        return false;
    };
    size_t ngraph = 0, nraw = 0, ncons = 0;
    // ---- build chains
    std::vector<u8> used(nA, 0);
    auto orient = [&](u32 aid, int o) { const std::string& s = unitigs[anchors[aid]].seq; return o == 0 ? s : revcomp_str(s); };
    size_t nchain = 0, nfail = 0, ndrop = 0;
    u64 fillb = 0, rawb = 0;
    for (size_t a0 = 0; a0 < nA; a0++) {
        if (used[a0]) continue;
        if (repeat[a0]) {
            used[a0] = 1;
            if (consumed[a0]) { ndrop++; continue; }
            out.push_back(unitigs[anchors[a0]]);
            continue;
        }
        u32 cur = (u32)a0; int o = 0;
        for (size_t steps = 0; steps < nA; steps++) {
            long P = partner[(u64)cur * 2 + (o == 0 ? 0 : 1)];
            if (P < 0) break;
            u32 w = (u32)(P >> 1);
            if (w == a0 || used[w]) break;
            o = (P & 1) ? 0 : 1; cur = w;
        }
        Contig c;
        const Contig& u0 = unitigs[anchors[cur]];
        c.seq = orient(cur, o);
        c.lconn = o == 0 ? u0.lconn : u0.rconn;
        c.rconn = o == 0 ? u0.rconn : u0.lconn;
        double covsum = (double)u0.cov * u0.seq.size(), lensum = (double)u0.seq.size();
        used[cur] = 1;
        size_t nin = 1;
        for (;;) {
            u64 ex = (u64)cur * 2 + (o == 0 ? 1 : 0);
            long F = partner[ex];
            if (F < 0) break;
            u32 v = (u32)(F >> 1);
            if (used[v]) break;
            int vo = (F & 1) ? 1 : 0;
            const BLink& l = links[rep[ex]];
            std::string nx = orient(v, vo);
            bool ok = true;
            if (l.g >= 12 || l.g > -12) {
                if (l.g > 0) {
                    const ReadStore& st = raw[l.store];
                    u64 off = st.off[l.read], L = st.len(l.read);
                    std::string fill, guide;
                    bool fwd = l.a == ex;
                    if (fwd) { for (u64 x = l.ra; x < (u64)l.rb + K + 150 && x < L; x++) guide.push_back("ACGT"[st.get(off + x)]); }
                    else {
                        for (u64 x = l.ra > (u64)K + 150 ? l.ra - K - 150 : 0; x < l.rb && x < L; x++) guide.push_back("ACGT"[st.get(off + x)]);
                        guide = revcomp_str(guide);
                    }
                    if (bp.graphFill && guided(anchors[cur] * 2 + (u32)o, anchors[v] * 2 + (u32)vo, guide, l.g, fill)) ngraph++;
                    else {
                        fill.clear();
                        const int F = 30;
                        bool done = false;
                        u64 jlo = std::min(l.a, l.b);
                        if (bp.consensus && l.ra >= (u32)F && (u64)l.rb + F <= L && jc[jlo].size() >= 3) {
                            auto window = [&](const BLink& x, std::string& w) -> bool {
                                const ReadStore& sx = raw[x.store];
                                u64 ox = sx.off[x.read], Lx = sx.len(x.read);
                                if (x.ra < (u32)F || (u64)x.rb + F > Lx || x.rb < x.ra) return false;
                                w.clear();
                                for (u64 y = x.ra - F; y < (u64)x.rb + F; y++) w.push_back("ACGT"[sx.get(ox + y)]);
                                return true;
                            };
                            std::string B;
                            std::vector<std::string> others;
                            if (window(l, B)) {
                                for (long ci : jc[jlo]) {
                                    std::string w;
                                    if (!window(links[ci], w)) continue;
                                    if (links[ci].a != l.a) w = revcomp_str(w);
                                    others.push_back(std::move(w));
                                }
                                if (gap_consensus(B, others, F, fill)) { done = true; ncons++; }
                            }
                        }
                        if (!done) {
                            fill.clear();
                            for (u64 x = l.ra; x < l.rb && x < L; x++) fill.push_back("ACGT"[st.get(off + x)]);
                            nraw++;
                            rawb += fill.size();
                        }
                        if (!fwd) fill = revcomp_str(fill);
                    }
                    c.seq += fill;
                    fillb += fill.size();
                    c.seq += nx;
                } else {
                    size_t ov = (size_t)(-l.g);
                    if (ov < nx.size()) c.seq.append(nx, ov, std::string::npos); else ok = false;
                }
            } else {
                long o0 = -l.g, found = -1;
                for (long d = 0; d <= 12 && found < 0; d++)
                    for (int sgn = 0; sgn < 2 && found < 0; sgn++) {
                        long ov = sgn == 0 ? o0 + d : o0 - d;
                        if (ov < 12 || ov > (long)c.seq.size() || ov >= (long)nx.size()) continue;
                        if (c.seq.compare(c.seq.size() - ov, ov, nx, 0, ov) == 0) found = ov;
                    }
                if (found < 0) ok = false;
                else c.seq.append(nx, found, std::string::npos);
            }
            if (!ok) { nfail++; break; }
            const Contig& uv = unitigs[anchors[v]];
            c.rconn = vo == 0 ? uv.rconn : uv.lconn;
            covsum += (double)uv.cov * uv.seq.size(); lensum += (double)uv.seq.size();
            cur = v; o = vo; used[v] = 1; nin++;
        }
        c.cov = (float)(covsum / lensum);
        if (nin > 1) nchain++;
        out.push_back(std::move(c));
    }
    logmsg("bridge: %zu anchors, %zu pass-1 links, %zu repeat anchors (%zu dropped as bridged), %zu pass-2 links, %zu joins, %zu multi-anchor chains, %zu failed overlaps, %llu fill bases (%zu consensus fills, %zu graph-guided fills, %zu raw-read fills = %llu bases), %zu contigs",
           nA, nl1, nrep, ndrop, links.size(), njoin, nchain, nfail, (unsigned long long)fillb, ncons, ngraph, nraw, (unsigned long long)rawb, out.size());
}
