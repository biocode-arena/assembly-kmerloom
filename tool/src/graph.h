// KmerLoom - one de Bruijn graph iteration at a fixed K (templated on the number of 64-bit words)
#pragma once
#include "common.h"

struct Params {
    int minc = 2;          // solid k-mer threshold
    int P = 256;           // number of partitions (power of two)
    int mlen = 13;         // minimizer length
    double lowRatio = 0.1; // low local coverage ratio
    int rounds = 6;
    double tipMul = 2.0;   // tips shorter than tipMul*K bases are removed
    double tipRatio = 0.5; // ... if their coverage is below tipRatio * (coverage of the rest of the junction)
    size_t minLen = 500;   // minimum output contig length
    int adoptDepth = 0;    // max short unitigs adopted per contig end (0 disables)
    int ctgMin = 2;        // weight of a previous-iteration contig k-mer (>= minc: always solid)
    double bubMul = 4.0;   // bubbles up to bubMul*K kmers are popped
    double bubRatio = 1.0; // ... if the weaker branch has coverage <= bubRatio * stronger branch (non-final K)
    double bubRatioFinal = 1.0;
    std::string tmp;
};

struct Contig {
    std::string seq;
    float cov;
    bool lconn, rconn;  // has graph neighbours at the left / right end
};

template <int W>
struct KM {
    u64 w[W];
    bool operator<(const KM& o) const {
        for (int i = 0; i < W; i++) if (w[i] != o.w[i]) return w[i] < o.w[i];
        return false;
    }
    bool operator==(const KM& o) const {
        for (int i = 0; i < W; i++) if (w[i] != o.w[i]) return false;
        return true;
    }
};

static inline u64 rc64(u64 x) {
    x = __builtin_bswap64(x);
    x = ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL) | ((x & 0x0F0F0F0F0F0F0F0FULL) << 4);
    x = ((x >> 2) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
    return ~x;
}

template <int W>
struct KOps {
    int K, topbits, topshift, rsh;
    u64 topmask;
    explicit KOps(int k) : K(k) {
        topbits = 2 * K - 64 * (W - 1);
        topmask = topbits == 64 ? ~0ULL : ((1ULL << topbits) - 1);
        topshift = topbits - 2;
        rsh = 64 - topbits;
    }
    inline void shl(KM<W>& x, u64 b) const {
        for (int i = 0; i < W - 1; i++) x.w[i] = (x.w[i] << 2) | (x.w[i + 1] >> 62);
        x.w[W - 1] = (x.w[W - 1] << 2) | b;
        x.w[0] &= topmask;
    }
    inline void shr(KM<W>& x, u64 b) const {
        for (int i = W - 1; i > 0; i--) x.w[i] = (x.w[i] >> 2) | (x.w[i - 1] << 62);
        x.w[0] = (x.w[0] >> 2) | (b << topshift);
    }
    inline KM<W> rc(const KM<W>& x) const {
        u64 t[W];
        for (int i = 0; i < W; i++) t[i] = rc64(x.w[W - 1 - i]);
        KM<W> o;
        if (rsh == 0) { for (int i = 0; i < W; i++) o.w[i] = t[i]; return o; }
        for (int i = W - 1; i > 0; i--) o.w[i] = (t[i] >> rsh) | (t[i - 1] << (64 - rsh));
        o.w[0] = t[0] >> rsh;
        return o;
    }
    inline u64 hash(const KM<W>& x) const {
        u64 h = 0x9E3779B97F4A7C15ULL;
        for (int i = 0; i < W; i++) { h ^= x.w[i]; h *= 0xff51afd7ed558ccdULL; h ^= h >> 32; }
        h *= 0xc4ceb9fe1a85ec53ULL; h ^= h >> 29;
        return h;
    }
    inline int first(const KM<W>& x) const { return (int)((x.w[0] >> topshift) & 3); }
    inline int last(const KM<W>& x) const { return (int)(x.w[W - 1] & 3); }
    inline int baseAt(const KM<W>& x, int i) const {
        int bo = 2 * (K - 1 - i);
        return (int)((x.w[W - 1 - (bo >> 6)] >> (bo & 63)) & 3);
    }
};

enum { F_DEL = 1, F_VIS = 2 };

template <int W>
struct Slot {
    KM<W> k;
    u32 cnt;
    u8 adj;
    u8 flag;
    u16 pad;
};

template <int W>
struct Solid {
    KM<W> k;
    u32 c;
    u32 pad;
};

struct PartFiles {
    int P;
    std::vector<FILE*> fp;
    std::unique_ptr<std::mutex[]> mu;
    std::string dir;
    std::string name(int p) const { return dir + "/part_" + std::to_string(p) + ".bin"; }
    void open(const std::string& d, int P_) {
        dir = d; P = P_;
        fp.assign(P, nullptr);
        mu.reset(new std::mutex[P]);
        for (int p = 0; p < P; p++) {
            fp[p] = fopen(name(p).c_str(), "wb");
            if (!fp[p]) { fprintf(stderr, "cannot open partition file %s\n", name(p).c_str()); exit(1); }
            setvbuf(fp[p], nullptr, _IONBF, 0);
        }
    }
    void close() { for (auto& f : fp) if (f) { fclose(f); f = nullptr; } }
};

static inline void emit_superkmer(const ReadStore& st, u64 basepos, u32 len, bool flag, std::vector<u8>& buf) {
    u16 h = (u16)(len | (flag ? 0x8000 : 0));
    size_t o = buf.size();
    u32 nbytes = (len + 3) / 4, nwords = (len + 31) / 32;
    buf.resize(o + 2 + (size_t)nwords * 8);
    memcpy(&buf[o], &h, 2);
    for (u32 w = 0; w < nwords; w++) {
        u64 v = st.word(basepos + 32ull * w);
        memcpy(&buf[o + 2 + 8ull * w], &v, 8);
    }
    buf.resize(o + 2 + nbytes);
}

// split all segments of a store into super-k-mers and write them to the partition files
static void partition_store(const ReadStore& st, int K, int m, bool flag, PartFiles& pf) {
    int P = pf.P;
    u64 pmask = P - 1;
    size_t n = st.n();
    if (n == 0) return;
    size_t chunk = std::max<size_t>(1, std::min<size_t>(4096, n / (NT * 8) + 1));
    std::vector<std::vector<std::vector<u8>>> bufs(NT, std::vector<std::vector<u8>>(P));
    std::vector<std::vector<u64>> mhs(NT);
    const u64 mmask = (m == 32) ? ~0ULL : ((1ULL << (2 * m)) - 1);
    const size_t FL = 1 << 14;
    pfor(n, chunk, [&](size_t b, size_t e, int tid) {
        auto& tb = bufs[tid];
        auto& mh = mhs[tid];
        for (size_t ri = b; ri < e; ri++) {
            u64 off = st.off[ri], L = st.len(ri);
            if (L < (u64)K) continue;
            mh.resize(L - m + 1);
            u64 f = 0, r = 0;
            for (u64 i = 0; i < L; i++) {
                u64 c = st.get(off + i);
                f = ((f << 2) | c) & mmask;
                r = (r >> 2) | ((3 - c) << (2 * (m - 1)));
                if (i >= (u64)m - 1) mh[i - m + 1] = mix64(f < r ? f : r);
            }
            u64 w = K - m + 1, nk = L - K + 1;
            u64 minpos = 0;
            for (u64 i = 1; i < w; i++) if (mh[i] < mh[minpos]) minpos = i;
            u64 curpid = mh[minpos] & pmask, runStart = 0;
            auto flush = [&](u64 s, u64 eK) {  // kmers [s, eK)
                auto& bf = tb[curpid];
                emit_superkmer(st, off + s, (u32)(eK - s + K - 1), flag, bf);
                if (bf.size() >= FL) {
                    std::lock_guard<std::mutex> g(pf.mu[curpid]);
                    fwrite(bf.data(), 1, bf.size(), pf.fp[curpid]);
                    bf.clear();
                }
            };
            for (u64 j = 1; j < nk; j++) {
                u64 ni = j + w - 1;
                if (minpos < j) {
                    minpos = j;
                    for (u64 i = j + 1; i <= ni; i++) if (mh[i] < mh[minpos]) minpos = i;
                } else if (mh[ni] < mh[minpos]) minpos = ni;
                u64 pid = mh[minpos] & pmask;
                if (pid != curpid || (j - runStart + K) >= 30000) {
                    flush(runStart, j);
                    runStart = j; curpid = pid;
                }
            }
            flush(runStart, nk);
        }
    });
    for (int t = 0; t < NT; t++)
        for (int p = 0; p < P; p++)
            if (!bufs[t][p].empty()) fwrite(bufs[t][p].data(), 1, bufs[t][p].size(), pf.fp[p]);
}

template <int W>
struct Graph {
    KOps<W> ops;
    int K;
    Slot<W>* tab = nullptr;
    u64 cap = 0;
    explicit Graph(int k) : ops(k), K(k) {}
    ~Graph() { free(tab); }

    struct Node {
        long slot;
        int o;
        KM<W> f, r;
    };
    struct Uni {
        u64 s, e, pk, sk;
        u32 nk;
        float cov;
        u8 sIn, eOut, pOut, nIn;
        u32 pc, nc;
    };

    inline u64 home(const KM<W>& c) const { return (u64)(((unsigned __int128)ops.hash(c) * cap) >> 64); }
    inline long find(const KM<W>& c) const {
        u64 i = home(c);
        for (;;) {
            const Slot<W>& s = tab[i];
            if (s.cnt == 0) return -1;
            if (s.k == c) return (s.flag & F_DEL) ? -1 : (long)i;
            if (++i == cap) i = 0;
        }
    }
    inline void insert(const KM<W>& c, u32 cnt) {
        u64 i = home(c);
        for (;;) {
            u32 exp = 0;
            if (__atomic_load_n(&tab[i].cnt, __ATOMIC_RELAXED) == 0 &&
                __atomic_compare_exchange_n(&tab[i].cnt, &exp, cnt, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
                tab[i].k = c;
                return;
            }
            if (++i == cap) i = 0;
        }
    }
    inline int outnib(long slot, int o) const { return o == 0 ? (tab[slot].adj & 15) : (tab[slot].adj >> 4); }
    inline Node load(long slot, int o) const {
        Node n; n.slot = slot; n.o = o;
        if (o == 0) { n.f = tab[slot].k; n.r = ops.rc(n.f); }
        else { n.r = tab[slot].k; n.f = ops.rc(n.r); }
        return n;
    }
    inline Node flip(const Node& a) const { Node n; n.slot = a.slot; n.o = 1 - a.o; n.f = a.r; n.r = a.f; return n; }
    inline Node succ(const Node& a, int b) const {
        Node n; n.f = a.f; n.r = a.r;
        ops.shl(n.f, (u64)b); ops.shr(n.r, (u64)(3 - b));
        if (n.f < n.r) { n.o = 0; n.slot = find(n.f); }
        else { n.o = 1; n.slot = find(n.r); }
        return n;
    }

    // ---- build: count k-mers by partition, load solid ones into the hash table
    void build(const std::vector<ReadStore>& reads, const ReadStore* contigs, const Params& pr) {
        double t0 = now_s();
        PartFiles pf;
        pf.open(pr.tmp, pr.P);
        int m = std::min(pr.mlen, K - 2);
        for (auto& st : reads) partition_store(st, K, m, false, pf);
        if (contigs) partition_store(*contigs, K, m, true, pf);
        pf.close();
        double t1 = now_s();
        // phase 2: sort & count each partition
        std::vector<FILE*> sf(NT);
        std::vector<u64> scount(NT, 0), tcount(NT, 0);
        for (int t = 0; t < NT; t++) {
            std::string nm = pr.tmp + "/solid_" + std::to_string(t) + ".bin";
            sf[t] = fopen(nm.c_str(), "wb");
            if (!sf[t]) { fprintf(stderr, "cannot open %s\n", nm.c_str()); exit(1); }
        }
        int minc = pr.minc, cmult = pr.ctgMin;
        pfor(pr.P, 1, [&](size_t pb, size_t pe, int tid) {
            for (size_t p = pb; p < pe; p++) {
                std::string nm = pf.name((int)p);
                struct stat stt;
                if (stat(nm.c_str(), &stt) != 0 || stt.st_size == 0) { remove(nm.c_str()); continue; }
                std::vector<u8> buf(stt.st_size);
                FILE* f = fopen(nm.c_str(), "rb");
                size_t got = fread(buf.data(), 1, buf.size(), f);
                fclose(f);
                remove(nm.c_str());
                buf.resize(got);
                size_t nkm = 0, pos = 0;
                while (pos + 2 <= buf.size()) {
                    u16 h; memcpy(&h, &buf[pos], 2);
                    u32 len = h & 0x7fff;
                    nkm += (size_t)(len - K + 1) * ((h & 0x8000) ? cmult : 1);
                    pos += 2 + (len + 3) / 4;
                }
                std::vector<KM<W>> v;
                v.reserve(nkm);
                pos = 0;
                while (pos + 2 <= buf.size()) {
                    u16 h; memcpy(&h, &buf[pos], 2);
                    u32 len = h & 0x7fff;
                    int mult = (h & 0x8000) ? cmult : 1;
                    const u8* p8 = &buf[pos + 2];
                    KM<W> fw, rv;
                    memset(&fw, 0, sizeof(fw)); memset(&rv, 0, sizeof(rv));
                    for (u32 i = 0; i < len; i++) {
                        u64 c = (p8[i >> 2] >> ((i & 3) * 2)) & 3;
                        ops.shl(fw, c); ops.shr(rv, 3 - c);
                        if (i >= (u32)K - 1) {
                            const KM<W>& cn = fw < rv ? fw : rv;
                            for (int q = 0; q < mult; q++) v.push_back(cn);
                        }
                    }
                    pos += 2 + (len + 3) / 4;
                }
                std::vector<u8>().swap(buf);
                std::sort(v.begin(), v.end());
                std::vector<Solid<W>> out;
                size_t i = 0, nv = v.size();
                while (i < nv) {
                    size_t j = i + 1;
                    while (j < nv && v[j] == v[i]) j++;
                    if (j - i >= (size_t)minc) {
                        Solid<W> s; s.k = v[i]; s.c = (u32)std::min<size_t>(j - i, 0xffffff); s.pad = 0;
                        out.push_back(s);
                        if (out.size() >= 65536) { fwrite(out.data(), sizeof(Solid<W>), out.size(), sf[tid]); scount[tid] += out.size(); out.clear(); }
                    }
                    i = j;
                }
                tcount[tid] += nv;
                if (!out.empty()) { fwrite(out.data(), sizeof(Solid<W>), out.size(), sf[tid]); scount[tid] += out.size(); }
            }
        });
        u64 S = 0, T = 0;
        for (int t = 0; t < NT; t++) { fclose(sf[t]); S += scount[t]; T += tcount[t]; }
        double t2 = now_s();
        cap = (u64)(S / 0.65) + 1024;
        tab = (Slot<W>*)calloc(cap, sizeof(Slot<W>));
        if (!tab) { fprintf(stderr, "out of memory allocating k-mer table (%llu slots)\n", (unsigned long long)cap); exit(1); }
        pfor(NT, 1, [&](size_t tb, size_t te, int) {
            for (size_t t = tb; t < te; t++) {
                std::string nm = pr.tmp + "/solid_" + std::to_string(t) + ".bin";
                FILE* f = fopen(nm.c_str(), "rb");
                std::vector<Solid<W>> buf(65536);
                size_t got;
                while ((got = fread(buf.data(), sizeof(Solid<W>), buf.size(), f)) > 0)
                    for (size_t i = 0; i < got; i++) insert(buf[i].k, buf[i].c);
                fclose(f);
                remove(nm.c_str());
            }
        });
        double t3 = now_s();
        // adjacency
        pfor(cap, 1 << 16, [&](size_t b, size_t e, int) {
            for (size_t i = b; i < e; i++) {
                if (tab[i].cnt == 0) continue;
                KM<W> f = tab[i].k, r = ops.rc(f);
                u8 adj = 0;
                for (int bb = 0; bb < 4; bb++) {
                    KM<W> a = f, c = r;
                    ops.shl(a, bb); ops.shr(c, 3 - bb);
                    if (find(a < c ? a : c) >= 0) adj |= (u8)(1 << bb);
                    a = r; c = f;
                    ops.shl(a, bb); ops.shr(c, 3 - bb);
                    if (find(a < c ? a : c) >= 0) adj |= (u8)(16 << bb);
                }
                tab[i].adj = adj;
            }
        });
        logmsg("K=%d: %llu k-mer instances, %llu solid; partition %.1fs count %.1fs load %.1fs adj %.1fs", K,
               (unsigned long long)T, (unsigned long long)S, t1 - t0, t2 - t1, t3 - t2, now_s() - t3);
    }

    // walk a unitig from an oriented start node
    inline void walk(const Node& st, Uni& u, bool& forced, std::string* seq) {
        Node cur = st;
        u64 sum = tab[cur.slot].cnt;
        u32 nk = 1;
        forced = false;
        __atomic_fetch_or(&tab[cur.slot].flag, (u8)F_VIS, __ATOMIC_RELAXED);
        if (seq) { seq->clear(); for (int i = 0; i < K; i++) seq->push_back("ACGT"[ops.baseAt(cur.f, i)]); }
        for (;;) {
            int on = outnib(cur.slot, cur.o);
            if (__builtin_popcount(on) != 1) break;
            int b = __builtin_ctz(on);
            Node nx = succ(cur, b);
            if (nx.slot < 0) break;
            if (nx.slot == cur.slot) break;
            if (nx.slot == st.slot) { forced = true; break; }
            if (__builtin_popcount(outnib(nx.slot, 1 - nx.o)) != 1) break;
            cur = nx;
            nk++; sum += tab[cur.slot].cnt;
            __atomic_fetch_or(&tab[cur.slot].flag, (u8)F_VIS, __ATOMIC_RELAXED);
            if (seq) seq->push_back("ACGT"[b]);
        }
        u.s = (u64)st.slot * 2 + st.o;
        u.e = (u64)cur.slot * 2 + cur.o;
        u.nk = nk;
        u.cov = (float)((double)sum / nk);
        u.sIn = (u8)__builtin_popcount(outnib(st.slot, 1 - st.o));
        u.eOut = (u8)__builtin_popcount(outnib(cur.slot, cur.o));
        u.pk = u.sk = ~0ULL; u.pOut = u.nIn = 0; u.pc = u.nc = 0;
        if (u.sIn == 1) {
            Node fl = flip(st);
            Node nx = succ(fl, __builtin_ctz(outnib(fl.slot, fl.o)));
            if (nx.slot >= 0) {
                u.pk = (u64)nx.slot * 2 + (1 - nx.o);
                u.pOut = (u8)__builtin_popcount(outnib(nx.slot, 1 - nx.o));
                u.pc = tab[nx.slot].cnt;
            }
        }
        if (u.eOut == 1) {
            Node nx = succ(cur, __builtin_ctz(outnib(cur.slot, cur.o)));
            if (nx.slot >= 0) {
                u.sk = (u64)nx.slot * 2 + nx.o;
                u.nIn = (u8)__builtin_popcount(outnib(nx.slot, 1 - nx.o));
                u.nc = tab[nx.slot].cnt;
            }
        }
    }

    inline bool is_start(const Node& n) const {
        int in = outnib(n.slot, 1 - n.o);
        if (__builtin_popcount(in) != 1) return true;
        Node fl = flip(n);
        Node nx = succ(fl, __builtin_ctz(in));
        if (nx.slot < 0 || nx.slot == n.slot) return true;
        return __builtin_popcount(outnib(nx.slot, 1 - nx.o)) != 1;
    }

    void extract(std::vector<Uni>& unis) {
        std::vector<std::vector<Uni>> tu(NT);
        pfor(cap, 1 << 14, [&](size_t b, size_t e, int tid) {
            for (size_t i = b; i < e; i++) {
                if (tab[i].cnt == 0) continue;
                if (tab[i].flag & F_DEL) continue;
                __atomic_fetch_and(&tab[i].flag, (u8)~F_VIS, __ATOMIC_RELAXED);
            }
        });
        pfor(cap, 1 << 14, [&](size_t b, size_t e, int tid) {
            for (size_t i = b; i < e; i++) {
                if (tab[i].cnt == 0 || (tab[i].flag & F_DEL)) continue;
                for (int o = 0; o < 2; o++) {
                    Node n = load((long)i, o);
                    if (!is_start(n)) continue;
                    Uni u; bool forced;
                    walk(n, u, forced, nullptr);
                    u64 keyE = u.e ^ 1;
                    if (forced || u.s <= keyE) tu[tid].push_back(u);
                }
            }
        });
        unis.clear();
        for (auto& v : tu) { unis.insert(unis.end(), v.begin(), v.end()); std::vector<Uni>().swap(v); }
        // perfect cycles (serial)
        size_t ncyc = 0;
        for (size_t i = 0; i < cap; i++) {
            if (tab[i].cnt == 0 || (tab[i].flag & (F_DEL | F_VIS))) continue;
            Node n = load((long)i, 0);
            Uni u; bool forced;
            walk(n, u, forced, nullptr);
            unis.push_back(u);
            ncyc++;
        }
        (void)ncyc;
    }

    inline void clearbit(long slot, int o, int b) {
        if (o == 0) tab[slot].adj &= (u8)~(1 << b);
        else tab[slot].adj &= (u8)~(16 << b);
    }

    void remove_unitig(const Uni& u) {
        Node st = load((long)(u.s >> 1), (int)(u.s & 1));
        // detach predecessors of the start
        {
            Node fl = flip(st);
            int in = outnib(fl.slot, fl.o);
            int lb = ops.last(st.f);
            for (int b = 0; b < 4; b++) if (in & (1 << b)) {
                Node nx = succ(fl, b);
                if (nx.slot >= 0) clearbit(nx.slot, 1 - nx.o, lb);
            }
        }
        Node cur = st;
        for (u32 i = 0;; i++) {
            if (i + 1 >= u.nk) break;
            int on = outnib(cur.slot, cur.o);
            if (__builtin_popcount(on) != 1) break;
            Node nx = succ(cur, __builtin_ctz(on));
            tab[cur.slot].flag |= F_DEL;
            if (nx.slot < 0) { cur.slot = -1; break; }
            cur = nx;
        }
        if (cur.slot < 0) return;
        // detach successors of the end
        {
            int on = outnib(cur.slot, cur.o);
            int fb = 3 - ops.first(cur.f);
            tab[cur.slot].flag |= F_DEL;  // mark first so self-lookups fail
            for (int b = 0; b < 4; b++) if (on & (1 << b)) {
                Node nx = succ(cur, b);
                if (nx.slot >= 0) clearbit(nx.slot, 1 - nx.o, fb);
            }
        }
    }

    size_t clean_round(std::vector<Uni>& unis, const Params& pr, bool apply, bool final) {
        size_t n = unis.size();
        const double br = final ? pr.bubRatioFinal : pr.bubRatio;
        std::vector<u8> rem(n, 0);
        u32 tipK = (u32)(pr.tipMul * K) - K + 1;  // nk + K - 1 < tipMul*K
        u32 bubK = (u32)(pr.bubMul * K);
        struct TipC { u64 key; u32 idx; u32 deg; };
        struct BubC { u64 a, b; float cov; u32 idx; };
        std::vector<TipC> tips;
        std::vector<BubC> bubs;
        size_t nlow = 0, ntip = 0, nbub = 0;
        for (size_t i = 0; i < n; i++) {
            const Uni& u = unis[i];
            if (u.sIn == 0 && u.eOut == 1 && u.nIn >= 2 && u.nk < tipK && u.sk != ~0ULL) {
                if (u.cov < pr.tipRatio * ((double)u.nc - u.cov)) tips.push_back({u.sk ^ 1, (u32)i, u.nIn});
            } else if (u.eOut == 0 && u.sIn == 1 && u.pOut >= 2 && u.nk < tipK && u.pk != ~0ULL) {
                if (u.cov < pr.tipRatio * ((double)u.pc - u.cov)) tips.push_back({u.pk, (u32)i, u.pOut});
            }
            else if (u.sIn == 1 && u.eOut == 1 && u.pOut >= 2 && u.nIn >= 2 && u.pk != ~0ULL && u.sk != ~0ULL) {
                if (u.nk <= bubK) {
                    u64 a = u.pk, b = u.sk, a2 = u.sk ^ 1, b2 = u.pk ^ 1;
                    if (a2 < a || (a2 == a && b2 < b)) { a = a2; b = b2; }
                    bubs.push_back({a, b, u.cov, (u32)i});
                }
                if (u.nk <= (u32)(2 * K) && u.cov < pr.lowRatio * std::min(u.pc, u.nc)) { rem[i] = 1; nlow++; }
            }
        }
        std::sort(tips.begin(), tips.end(), [&](const TipC& x, const TipC& y) { return x.key < y.key; });
        for (size_t i = 0; i < tips.size();) {
            size_t j = i;
            while (j < tips.size() && tips[j].key == tips[i].key) j++;
            size_t spare = (size_t)-1;
            if (j - i >= tips[i].deg) {  // every branch is a tip: keep the best one
                spare = i;
                for (size_t t = i + 1; t < j; t++) {
                    const Uni& a = unis[tips[t].idx]; const Uni& b = unis[tips[spare].idx];
                    if (a.nk > b.nk || (a.nk == b.nk && a.cov > b.cov)) spare = t;
                }
            }
            for (size_t t = i; t < j; t++) if (t != spare) { if (!rem[tips[t].idx]) ntip++; rem[tips[t].idx] = 1; }
            i = j;
        }
        std::sort(bubs.begin(), bubs.end(), [&](const BubC& x, const BubC& y) {
            if (x.a != y.a) return x.a < y.a;
            if (x.b != y.b) return x.b < y.b;
            if (x.cov != y.cov) return x.cov > y.cov;
            return x.idx < y.idx;
        });
        for (size_t i = 0; i < bubs.size();) {
            size_t j = i;
            while (j < bubs.size() && bubs[j].a == bubs[i].a && bubs[j].b == bubs[i].b) j++;
            if (j - i >= 2) {
                size_t keep = i;
                while (keep < j && rem[bubs[keep].idx]) keep++;
                if (keep < j) {
                    u32 nk0 = unis[bubs[keep].idx].nk;
                    for (size_t t = keep + 1; t < j; t++) {
                        u32 nk1 = unis[bubs[t].idx].nk;
                        u32 d = nk1 > nk0 ? nk1 - nk0 : nk0 - nk1;
                        if (d <= std::max<u32>(4, nk0 / 8) && bubs[t].cov <= br * bubs[keep].cov) { if (!rem[bubs[t].idx]) nbub++; rem[bubs[t].idx] = 1; }
                    }
                }
            }
            i = j;
        }
        size_t nrem = ntip + nbub + nlow;
        if (apply)
            for (size_t i = 0; i < n; i++) if (rem[i]) remove_unitig(unis[i]);
        logmsg("K=%d: %zu unitigs; tips %zu bubbles %zu lowcov %zu%s", K, n, ntip, nbub, nlow, apply ? "" : " (not applied)");
        return nrem;
    }

    void run(const std::vector<ReadStore>& reads, const ReadStore* contigs, const Params& pr, std::vector<Contig>& out, bool final) {
        build(reads, contigs, pr);
        std::vector<Uni> unis;
        for (int round = 0;; round++) {
            double t0 = now_s();
            extract(unis);
            bool last = round >= pr.rounds;
            size_t nrem = clean_round(unis, pr, !last, final);
            logmsg("K=%d: round %d %.1fs", K, round, now_s() - t0);
            if (nrem == 0 || last) break;
        }
        {
            size_t dead = 0, br = 0, mg = 0, both = 0, n5 = 0;
            for (auto& u : unis) {
                if (u.nk + K - 1 < 500) continue;
                n5++;
                for (int side = 0; side < 2; side++) {
                    int own = side ? u.eOut : u.sIn, oth = side ? u.nIn : u.pOut;
                    if (own == 0) dead++;
                    else if (own >= 2) br++;
                    else if (oth >= 2) mg++;
                    else both++;
                }
            }
            logmsg("K=%d: ends of %zu unitigs>=500bp: dead %zu, fork-here %zu, fork-at-neighbour %zu, other %zu", K, n5, dead, br, mg, both);
        }
        // sequences
        out.clear();
        if (!final || pr.adoptDepth <= 0) {
            out.resize(unis.size());
            pfor(unis.size(), 256, [&](size_t b, size_t e, int) {
                for (size_t i = b; i < e; i++) {
                    const Uni& u = unis[i];
                    Node st = load((long)(u.s >> 1), (int)(u.s & 1));
                    Uni u2; bool forced;
                    walk(st, u2, forced, &out[i].seq);
                    out[i].cov = u2.cov;
                    out[i].lconn = u2.sIn > 0;
                    out[i].rconn = u2.eOut > 0;
                }
            });
            return;
        }
        // final iteration: long unitigs adopt adjacent short unitigs (each short unitig at most once).
        // A path a->b is always a real adjacency; a->b->c is only followed when b has a unique predecessor.
        size_t n = unis.size();
        u32 longK = pr.minLen > (size_t)K ? (u32)(pr.minLen - K + 1) : 1;
        std::vector<std::pair<u64, u32>> km;
        km.reserve(2 * n);
        for (size_t i = 0; i < n; i++) { km.push_back({unis[i].s, (u32)(i * 2)}); km.push_back({unis[i].e ^ 1, (u32)(i * 2 + 1)}); }
        std::sort(km.begin(), km.end());
        auto lookup = [&](u64 key) -> long {
            auto it = std::lower_bound(km.begin(), km.end(), std::make_pair(key, (u32)0));
            if (it == km.end() || it->first != key) return -1;
            return (long)it->second;
        };
        std::vector<u8> claimed(n, 0);
        std::vector<u32> order;
        for (size_t i = 0; i < n; i++) if (unis[i].nk >= longK) order.push_back((u32)i);
        std::sort(order.begin(), order.end(), [&](u32 x, u32 y) { return unis[x].nk > unis[y].nk; });
        std::vector<std::vector<u32>> extR(order.size()), extL(order.size());
        size_t nad = 0, adk = 0;
        auto extend = [&](u64 endKey, std::vector<u32>& chain) {
            u64 cur = endKey;
            for (int depth = 0; depth < pr.adoptDepth; depth++) {
                Node nd = load((long)(cur >> 1), (int)(cur & 1));
                int on = outnib(nd.slot, nd.o);
                long best = -1; u32 bestlen = 0;
                for (int bb = 0; bb < 4; bb++) if (on & (1 << bb)) {
                    Node nx = succ(nd, bb);
                    if (nx.slot < 0) continue;
                    long v = lookup((u64)nx.slot * 2 + nx.o);
                    if (v < 0) continue;
                    u32 j = (u32)(v >> 1);
                    if (claimed[j] || unis[j].nk >= longK) continue;
                    if (unis[j].nk > bestlen) { best = v; bestlen = unis[j].nk; }
                }
                if (best < 0) break;
                u32 j = (u32)(best >> 1); int rev = (int)(best & 1);
                claimed[j] = 1; chain.push_back((u32)best);
                nad++; adk += unis[j].nk;
                int indeg = rev ? unis[j].eOut : unis[j].sIn;
                if (indeg != 1) break;
                cur = rev ? (unis[j].s ^ 1) : unis[j].e;
            }
        };
        for (size_t oi = 0; oi < order.size(); oi++) {
            const Uni& u = unis[order[oi]];
            extend(u.e, extR[oi]);
            extend(u.s ^ 1, extL[oi]);
        }
        logmsg("K=%d: %zu long unitigs adopted %zu short unitigs (%zu bp gained)", K, order.size(), nad, adk);
        out.resize(order.size());
        auto rcs = [](const std::string& x) {
            std::string y(x.rbegin(), x.rend());
            for (auto& c : y) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
            return y;
        };
        pfor(order.size(), 16, [&](size_t b, size_t e, int) {
            std::string tmp;
            for (size_t oi = b; oi < e; oi++) {
                const Uni& u = unis[order[oi]];
                Uni u2; bool forced;
                Contig& c = out[oi];
                walk(load((long)(u.s >> 1), (int)(u.s & 1)), u2, forced, &c.seq);
                c.cov = u2.cov;
                c.lconn = u2.sIn > 0;
                c.rconn = u2.eOut > 0;
                for (u32 v : extR[oi]) {
                    const Uni& w = unis[v >> 1];
                    u64 sk = (v & 1) ? (w.e ^ 1) : w.s;
                    walk(load((long)(sk >> 1), (int)(sk & 1)), u2, forced, &tmp);
                    c.seq.append(tmp, K - 1, std::string::npos);
                    c.rconn = u2.eOut > 0;
                }
                if (!extL[oi].empty()) {
                    std::string ext;
                    for (u32 v : extL[oi]) {
                        const Uni& w = unis[v >> 1];
                        u64 sk = (v & 1) ? (w.e ^ 1) : w.s;
                        walk(load((long)(sk >> 1), (int)(sk & 1)), u2, forced, &tmp);
                        ext.append(tmp, K - 1, std::string::npos);
                        c.lconn = u2.eOut > 0;
                    }
                    c.seq = rcs(ext) + c.seq;
                }
            }
        });
    }
};
