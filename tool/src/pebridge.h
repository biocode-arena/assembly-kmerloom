// KmerLoom - paired-end bridging for short reads: two unitigs (>= minLen, "anchors") are joined when
// (1) read pairs place the two anchor ends face to face as mutually-best, dominant partners and
// (2) the unitig graph contains exactly one path between them (through short unitigs only) that fits
// the insert size. The joined sequence is the exact graph path; nothing is taken from raw reads.
#pragma once
#include "common.h"
#include "graph.h"
#include "bridge.h"

struct PEParams {
    int k = 25;
    int sshift = 2;
    int minHits = 3;
    int minSupport = 5;
    double dom = 0.1;
};

static void bridge_pairs(const std::vector<Contig>& unitigs, const std::vector<ReadStore>& raw, int K, size_t minLen,
                         const PEParams& bp, std::vector<Contig>& out) {
    const int k = bp.k;
    std::vector<u32> anchors;
    std::vector<long> aidOf(unitigs.size(), -1);
    for (size_t i = 0; i < unitigs.size(); i++)
        if (unitigs[i].seq.size() >= minLen) { aidOf[i] = (long)anchors.size(); anchors.push_back((u32)i); }
    size_t nA = anchors.size();
    out.clear();
    auto passthrough = [&]() { for (u32 a : anchors) out.push_back(unitigs[a]); };
    if (nA == 0) return;
    // ---- unique sampled k-mer index over all unitigs
    u64 totb = 0;
    for (auto& u : unitigs) totb += u.seq.size();
    u64 tsz = 1 << 16;
    while (tsz < (totb >> bp.sshift) * 3) tsz <<= 1;
    const u64 tmask = tsz - 1, smask = (1ULL << bp.sshift) - 1, kmask = (1ULL << (2 * k)) - 1;
    const u64 DUP = ~0ULL;
    std::vector<u64> keys(tsz, 0), vals(tsz, 0);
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
    auto alen = [&](u32 aid) { return (long)unitigs[anchors[aid]].seq.size(); };
    // placement of one read: anchor, strand, start of the read in oriented anchor coordinates
    struct Place { long aid; int strand; long p; };
    auto place = [&](const ReadStore& st, size_t ri) -> Place {
        Place pl{-1, 0, 0};
        u64 off = st.off[ri], L = st.len(ri);
        if (L < (u64)k + 10) return pl;
        long caid = -1; int cs = 0, nh = 0; long cd = 0;
        long baid = -1; int bs = 0, bnh = 0; long bd = 0;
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
                        long aid = (long)(v >> 32) - 1;
                        long upos = (long)((v & 0xffffffffULL) >> 1);
                        bool same = ((v & 1) != 0) == (f < r);
                        long ou = same ? upos : alen((u32)aid) - k - upos;
                        long d = ou - (long)(i + 1 - k);
                        int s = same ? 0 : 1;
                        if (aid == caid && s == cs && std::labs(d - cd) <= 3) nh++;
                        else { caid = aid; cs = s; cd = d; nh = 1; }
                        if (nh > bnh) { baid = caid; bs = cs; bnh = nh; bd = cd; }
                    }
                    break;
                }
                p = (p + 1) & tmask;
            }
        }
        if (bnh >= bp.minHits) { pl.aid = baid; pl.strand = bs; pl.p = bd; }
        return pl;
    };
    // ---- place all pairs
    struct PL { u64 a, b; };
    std::vector<std::vector<PL>> tl(NT);
    std::vector<std::vector<int>> tins(NT);
    std::vector<u64> nsame(NT, 0), nfr(NT, 0);
    for (size_t si = 0; si + 1 < raw.size(); si += 2) {
        const ReadStore& s1 = raw[si]; const ReadStore& s2 = raw[si + 1];
        pfor(s1.n(), 4096, [&](size_t b, size_t e, int tid) {
            for (size_t ri = b; ri < e; ri++) {
                Place p1 = place(s1, ri);
                if (p1.aid < 0) continue;
                Place p2 = place(s2, ri);
                if (p2.aid < 0) continue;
                long d1 = alen((u32)p1.aid) - p1.p, d2 = alen((u32)p2.aid) - p2.p;  // read start -> exit end
                if (p1.aid == p2.aid) {
                    nsame[tid]++;
                    if (p1.strand != p2.strand) {
                        long ins = d1 + d2 - alen((u32)p1.aid);
                        if (ins > 0 && ins < 5000) { nfr[tid]++; if (tins[tid].size() < 200000) tins[tid].push_back((int)ins); }
                    }
                    continue;
                }
                if (d1 + d2 > 3000) continue;
                u64 a = (u64)p1.aid * 2 + (p1.strand == 0 ? 1 : 0), bb = (u64)p2.aid * 2 + (p2.strand == 0 ? 1 : 0);
                // pack the distance sum into the high bits is not needed; keep ends only
                tl[tid].push_back({std::min(a, bb), std::max(a, bb) | ((u64)std::min(4095L, std::max(0L, (d1 + d2) / 1)) << 40)});
            }
        });
    }
    std::vector<u64>().swap(keys);
    std::vector<u64>().swap(vals);
    u64 ns = 0, nf = 0;
    std::vector<int> ins;
    for (int t = 0; t < NT; t++) { ns += nsame[t]; nf += nfr[t]; ins.insert(ins.end(), tins[t].begin(), tins[t].end()); }
    if (ns < 1000 || nf < 0.8 * ns || ins.size() < 1000) {
        logmsg("pe-bridge: pairs do not look like FR paired-end (%llu same-anchor pairs, %llu FR) - skipped", (unsigned long long)ns, (unsigned long long)nf);
        passthrough();
        return;
    }
    std::sort(ins.begin(), ins.end());
    long insMed = ins[ins.size() / 2], insMax = ins[(size_t)(ins.size() * 0.98)];
    // ---- aggregate links (pairs must fit the insert size even with the smallest possible gap)
    std::vector<PL> links;
    for (int t = 0; t < NT; t++) {
        for (auto& l : tl[t]) {
            long dsum = (long)(l.b >> 40);
            if (dsum - (K - 1) > insMax) continue;
            links.push_back({l.a, l.b & ((1ULL << 40) - 1)});
        }
        std::vector<PL>().swap(tl[t]);
    }
    std::sort(links.begin(), links.end(), [](const PL& x, const PL& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });
    struct PS { u64 e, p; u32 n; };
    std::vector<PS> ps;
    for (size_t i = 0; i < links.size();) {
        size_t j = i;
        while (j < links.size() && links[j].a == links[i].a && links[j].b == links[i].b) j++;
        ps.push_back({links[i].a, links[i].b, (u32)(j - i)});
        if (links[i].a != links[i].b) ps.push_back({links[i].b, links[i].a, (u32)(j - i)});
        i = j;
    }
    std::sort(ps.begin(), ps.end(), [](const PS& x, const PS& y) { return x.e != y.e ? x.e < y.e : x.n > y.n; });
    std::vector<long> best(2 * nA, -1), bestN(2 * nA, 0), secondN(2 * nA, 0);
    for (size_t i = 0; i < ps.size();) {
        size_t j = i;
        while (j < ps.size() && ps[j].e == ps[i].e) j++;
        best[ps[i].e] = (long)ps[i].p; bestN[ps[i].e] = ps[i].n;
        if (j - i >= 2) secondN[ps[i].e] = ps[i + 1].n;
        i = j;
    }
    // ---- unitig adjacency by (K-1)-overlap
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
    // unique path from oriented unitig a to oriented unitig b through non-anchor unitigs, at most maxNew new bases
    auto unique_path = [&](u32 a, u32 b, long maxNew, std::vector<u32>& path) -> bool {
        int found = 0, expansions = 0;
        std::vector<u32> cur;
        std::vector<std::vector<u32>> sstack;
        std::vector<size_t> idx;
        std::vector<long> nlen;
        sstack.emplace_back(); succs(a, sstack.back()); idx.push_back(0); nlen.push_back(0);
        while (!sstack.empty()) {
            if (idx.back() >= sstack.back().size()) {
                sstack.pop_back(); idx.pop_back(); nlen.pop_back();
                if (!cur.empty()) cur.pop_back();
                continue;
            }
            u32 v = sstack.back()[idx.back()++];
            if (v == b) { if (++found > 1) return false; path = cur; continue; }
            if (aidOf[v >> 1] >= 0) continue;  // never walk through another anchor
            long nl = nlen.back() + (long)unitigs[v >> 1].seq.size() - K1;
            if (nl > maxNew) continue;
            if (++expansions > 400 || sstack.size() > 60) return false;
            cur.push_back(v);
            sstack.emplace_back(); succs(v, sstack.back()); idx.push_back(0); nlen.push_back(nl);
        }
        return found == 1;
    };
    // ---- joins
    std::vector<long> partner(2 * nA, -1);
    std::vector<std::vector<u32>> jpath(2 * nA);
    size_t njoin = 0, ncand = 0, nopath = 0;
    for (auto& x : ps) {
        u64 lo = x.e, hi = x.p;
        if (lo >= hi || (lo >> 1) == (hi >> 1)) continue;
        if (x.n < (u32)bp.minSupport || best[lo] != (long)hi || best[hi] != (long)lo) continue;
        if (secondN[lo] > bp.dom * x.n || secondN[hi] > bp.dom * x.n) continue;
        ncand++;
        // orientation: leave A through end lo, enter B through end hi
        u32 a = anchors[lo >> 1] * 2 + ((lo & 1) ? 0 : 1);
        u32 b = anchors[hi >> 1] * 2 + ((hi & 1) ? 1 : 0);
        std::vector<u32> path;
        if (!unique_path(a, b, insMax + K, path)) { nopath++; continue; }
        partner[lo] = (long)hi; partner[hi] = (long)lo;
        jpath[lo] = path;
        std::vector<u32> rp(path.rbegin(), path.rend());
        for (auto& v : rp) v ^= 1;
        jpath[hi] = rp;
        njoin++;
    }
    // ---- chains
    std::vector<u8> used(nA, 0);
    auto orient = [&](u32 ou) { const std::string& s = unitigs[ou >> 1].seq; return (ou & 1) ? revcomp_str(s) : s; };
    size_t nchain = 0;
    for (size_t a0 = 0; a0 < nA; a0++) {
        if (used[a0]) continue;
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
        c.seq = orient(anchors[cur] * 2 + (u32)o);
        c.lconn = o == 0 ? u0.lconn : u0.rconn;
        c.rconn = o == 0 ? u0.rconn : u0.lconn;
        c.cov = u0.cov;
        used[cur] = 1;
        size_t nin = 1;
        for (;;) {
            u64 ex = (u64)cur * 2 + (o == 0 ? 1 : 0);
            long F = partner[ex];
            if (F < 0) break;
            u32 v = (u32)(F >> 1);
            if (used[v]) break;
            int vo = (F & 1) ? 1 : 0;
            for (u32 pv : jpath[ex]) { std::string s = orient(pv); c.seq.append(s, K1, std::string::npos); }
            std::string nx = orient(anchors[v] * 2 + (u32)vo);
            c.seq.append(nx, K1, std::string::npos);
            const Contig& uv = unitigs[anchors[v]];
            c.rconn = vo == 0 ? uv.rconn : uv.lconn;
            cur = v; o = vo; used[v] = 1; nin++;
        }
        if (nin > 1) nchain++;
        out.push_back(std::move(c));
    }
    logmsg("pe-bridge: %zu anchors, insert median %ld (98%% <= %ld), %zu links, %zu candidate joins, %zu without unique graph path, %zu joins, %zu multi-anchor chains, %zu contigs",
           nA, insMed, insMax, links.size(), ncand, nopath, njoin, nchain, out.size());
}
