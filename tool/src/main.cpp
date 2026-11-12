// KmerLoom - abundance-aware multi-k de Bruijn graph metagenome assembler
// usage: kmerloom <manifest.tsv> <out.fa> <threads> <tmpdir>
#include "common.h"
#include "graph.h"
#include "bridge.h"
#include "pebridge.h"

int NT = 8;
static std::chrono::steady_clock::time_point T0 = std::chrono::steady_clock::now();
double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count(); }
void logmsg(const char* fmt, ...) {
    static std::mutex mu;
    std::lock_guard<std::mutex> g(mu);
    struct rusage ru; getrusage(RUSAGE_SELF, &ru);
    fprintf(stderr, "[%8.1fs %6.2fG] ", now_s(), ru.ru_maxrss / 1048576.0);
    va_list ap; va_start(ap, fmt); vfprintf(stderr, fmt, ap); va_end(ap);
    fputc('\n', stderr);
}

static double envd(const char* name, double def) { const char* v = getenv(name); return v && *v ? atof(v) : def; }

void parse_fastq(const std::string& path, const std::string& decomp, ReadStore& st, bool wantq, int minlen, bool single) {
    bool gz = path.size() > 3 && path.compare(path.size() - 3, 3, ".gz") == 0;
    std::string cmd = (gz ? decomp : std::string("cat")) + " '" + path + "'";
    FILE* f = popen(cmd.c_str(), "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", path.c_str()); exit(1); }
    struct stat stt;
    if (stat(path.c_str(), &stt) == 0) st.data.reserve((size_t)(stt.st_size * (gz ? 2.0 : 0.5) / 32) + 1024);
    u8 tab[256]; memset(tab, 4, 256);
    tab['A'] = tab['a'] = 0; tab['C'] = tab['c'] = 1; tab['G'] = tab['g'] = 2; tab['T'] = tab['t'] = 3;
    double perr[256];
    for (int i = 0; i < 256; i++) perr[i] = pow(10.0, -std::max(0, i - 33) / 10.0);
    std::vector<char> buf(1 << 24);
    size_t have = 0, pos = 0;
    u64 ln = 0;
    bool eof = false;
    int nseg = 0;
    auto process = [&](const char* p, size_t n) {
        while (n > 0 && (p[n - 1] == '\r' || p[n - 1] == '\n')) n--;
        int ph = (int)(ln & 3);
        if (ph == 1) {
            nseg = 0;
            size_t i = 0;
            if (single) {  // exactly one segment per record (longest ACGT run) so that mates stay index-aligned
                size_t ba = 0, bz = 0;
                while (i < n) {
                    while (i < n && tab[(u8)p[i]] > 3) i++;
                    size_t j = i;
                    while (j < n && tab[(u8)p[j]] < 4) j++;
                    if (j - i > bz - ba) { ba = i; bz = j; }
                    i = j;
                }
                for (size_t k = ba; k < bz; k++) st.push(tab[(u8)p[k]]);
                st.endseg();
                nseg = 1;
            }
            while (i < n) {
                while (i < n && tab[(u8)p[i]] > 3) i++;
                size_t j = i;
                while (j < n && tab[(u8)p[j]] < 4) j++;
                if (j - i >= (size_t)minlen) {
                    for (size_t k = i; k < j; k++) st.push(tab[(u8)p[k]]);
                    st.endseg();
                    nseg++;
                }
                i = j;
            }
        } else if (ph == 3 && wantq) {
            double e = 0;
            for (size_t i = 0; i < n; i++) e += perr[(u8)p[i]];
            double me = n ? e / n : 1.0;
            int qb = (int)(-10.0 * log10(std::max(me, 1e-7)) * 4 + 0.5);
            qb = std::max(0, std::min(255, qb));
            for (int s = 0; s < nseg; s++) st.q.push_back((u8)qb);
        }
        ln++;
    };
    for (;;) {
        char* nl = (char*)memchr(buf.data() + pos, '\n', have - pos);
        if (!nl) {
            if (eof) { if (pos < have) process(buf.data() + pos, have - pos); break; }
            memmove(buf.data(), buf.data() + pos, have - pos);
            have -= pos; pos = 0;
            if (have == buf.size()) buf.resize(buf.size() * 2);
            size_t r = fread(buf.data() + have, 1, buf.size() - have, f);
            if (r == 0) eof = true;
            have += r;
            continue;
        }
        process(buf.data() + pos, nl - (buf.data() + pos));
        pos = nl + 1 - buf.data();
    }
    pclose(f);
    st.finish();
}

template <int W>
static void run_k(int K, const std::vector<ReadStore>& reads, const ReadStore* ctg, const Params& pr, std::vector<Contig>& out, bool final) {
    Graph<W> g(K);
    g.run(reads, ctg, pr, out, final);
}

static void dispatch(int K, const std::vector<ReadStore>& reads, const ReadStore* ctg, const Params& pr, std::vector<Contig>& out, bool final) {
    int W = (2 * K + 63) / 64;
    switch (W) {
        case 1: run_k<1>(K, reads, ctg, pr, out, final); break;
        case 2: run_k<2>(K, reads, ctg, pr, out, final); break;
        case 3: run_k<3>(K, reads, ctg, pr, out, final); break;
        case 4: run_k<4>(K, reads, ctg, pr, out, final); break;
        case 5: run_k<5>(K, reads, ctg, pr, out, final); break;
        case 6: run_k<6>(K, reads, ctg, pr, out, final); break;
        case 7: run_k<7>(K, reads, ctg, pr, out, final); break;
        case 8: run_k<8>(K, reads, ctg, pr, out, final); break;
        default: fprintf(stderr, "K too large\n"); exit(1);
    }
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: %s <manifest.tsv> <out.fa> <threads> <tmpdir>\n", argv[0]); return 2; }
    std::string manifest = argv[1], outfa = argv[2], tmp = argv[4];
    NT = std::max(1, atoi(argv[3]));
    {
        struct rlimit rl;
        if (getrlimit(RLIMIT_NOFILE, &rl) == 0) { rl.rlim_cur = rl.rlim_max; setrlimit(RLIMIT_NOFILE, &rl); }
    }
    // ---- manifest
    std::string mdir = ".";
    { size_t p = manifest.find_last_of('/'); if (p != std::string::npos) mdir = manifest.substr(0, p); }
    std::vector<std::string> files;
    bool isLong = false;
    {
        FILE* f = fopen(manifest.c_str(), "r");
        if (!f) { fprintf(stderr, "cannot open manifest %s\n", manifest.c_str()); return 1; }
        char line[1 << 16];
        bool first = true;
        while (fgets(line, sizeof(line), f)) {
            std::string s(line);
            while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
            if (s.empty()) continue;
            std::vector<std::string> col;
            size_t a = 0;
            for (;;) { size_t b = s.find('\t', a); col.push_back(s.substr(a, b == std::string::npos ? b : b - a)); if (b == std::string::npos) break; a = b + 1; }
            if (first) { first = false; if (col[0] == "sample") continue; }
            if (col.size() < 3) continue;
            if (col[1] == "ont" || col[1] == "hifi" || col[1] == "pacbio" || col[1] == "nanopore") isLong = true;
            size_t x = 0;
            for (;;) {
                size_t y = col[2].find(',', x);
                std::string fn = col[2].substr(x, y == std::string::npos ? y : y - x);
                if (!fn.empty()) files.push_back(fn[0] == '/' ? fn : mdir + "/" + fn);
                if (y == std::string::npos) break;
                x = y + 1;
            }
        }
        fclose(f);
    }
    if (files.empty()) { fprintf(stderr, "no input files in manifest\n"); return 1; }
    std::string decomp;
    if (system("command -v pigz >/dev/null 2>&1") == 0) decomp = "pigz -dc";
    else if (system("command -v gzip >/dev/null 2>&1") == 0) decomp = "gzip -dc";
    else decomp = "python3 -c 'import sys,gzip,shutil; shutil.copyfileobj(gzip.open(sys.argv[1],\"rb\"), sys.stdout.buffer, 1<<22)'";
    logmsg("tech=%s files=%zu threads=%d decomp=%s", isLong ? "long" : "short", files.size(), NT, decomp.c_str());

    // ---- parameters
    const int k1 = (int)envd("ASM_K1", isLong ? 21 : 25);
    const int sshift = (int)envd("ASM_SSHIFT", isLong ? 3 : 2);
    const double ratio = envd("ASM_RATIO", isLong ? 0.2 : 0.1);
    const double ctarget = envd("ASM_CTARGET", isLong ? 150 : 1e9);
    const int KMIN = 31;
    Params pr;
    pr.tmp = tmp;
    pr.minc = (int)envd("ASM_MINC", 2);
    pr.lowRatio = envd("ASM_LOWRATIO", 0.1);
    pr.tipMul = envd("ASM_TIPMUL", 2.0);
    pr.tipRatio = envd("ASM_TIPRATIO", 0.5);
    pr.ctgMin = (int)envd("ASM_CTGMIN", pr.minc);
    pr.minLen = (size_t)envd("ASM_MINLEN", 500);
    pr.bubRatio = envd("ASM_BUBRATIO", isLong ? 1.0 : 0.5);
    pr.bubRatioFinal = envd("ASM_BUBRATIO_FINAL", 1.0);
    pr.adoptDepth = (int)envd("ASM_ADOPT", 0);
    pr.rounds = (int)envd("ASM_ROUNDS", 6);

    // ---- stage A: load reads
    std::vector<ReadStore> raw(files.size());
    {
        std::vector<std::thread> th;
        for (size_t i = 0; i < files.size(); i++)
            th.emplace_back([&, i]() { parse_fastq(files[i], decomp, raw[i], isLong, k1 + 2, !isLong); });
        for (auto& t : th) t.join();
    }
    u64 totalBases = 0, totalReads = 0;
    for (auto& s : raw) { totalBases += s.nb; totalReads += s.n(); }
    bool paired = !isLong && raw.size() % 2 == 0;
    if (paired) for (size_t i = 0; i + 1 < raw.size(); i += 2) if (raw[i].n() != raw[i + 1].n()) paired = false;
    logmsg("loaded %llu segments, %llu bases", (unsigned long long)totalReads, (unsigned long long)totalBases);
    if (totalReads == 0) { FILE* o = fopen(outfa.c_str(), "w"); if (o) fclose(o); fprintf(stderr, "no reads\n"); return 1; }

    // quality rank table (long reads): fraction of bases in reads of better quality
    double cumBetter[256], binFrac[256];
    {
        double hist[256]; memset(hist, 0, sizeof(hist));
        double tot = 0;
        for (auto& s : raw) if (!s.q.empty()) for (size_t i = 0; i < s.n(); i++) { hist[s.q[i]] += (double)s.len(i); tot += (double)s.len(i); }
        double c = 0;
        for (int qb = 255; qb >= 0; qb--) { cumBetter[qb] = tot > 0 ? c / tot : 0; binFrac[qb] = tot > 0 ? hist[qb] / tot : 0; c += hist[qb]; }
        if (isLong && tot > 0) {
            double acc = 0; int med = 0;
            for (int qb = 255; qb >= 0; qb--) { acc += hist[qb]; if (acc >= tot / 2) { med = qb; break; } }
            logmsg("median read quality (base-weighted): Q%.1f", med / 4.0);
        }
    }

    // ---- (debug) reload unitigs of a previous run and only redo the bridging / output
    std::vector<Contig> contigs;
    std::vector<int> klist;
    const char* loadU = getenv("ASM_LOAD_UNITIGS");
    if (loadU && *loadU) {
        FILE* f = fopen(loadU, "r");
        if (!f) { fprintf(stderr, "cannot open %s\n", loadU); return 1; }
        int kk = 0, lc, rc; float cv;
        if (fscanf(f, "%d", &kk) != 1) return 1;
        klist.push_back(kk);
        static char sb[1 << 26];
        while (fscanf(f, "%67108000s %f %d %d", sb, &cv, &lc, &rc) == 4) { Contig c; c.seq = sb; c.cov = cv; c.lconn = lc; c.rconn = rc; contigs.push_back(std::move(c)); }
        fclose(f);
        logmsg("loaded %zu unitigs (K=%d) from %s", contigs.size(), kk, loadU);
    }
    const bool doPE = !isLong && paired && envd("ASM_PEBRIDGE", 0) != 0;
    const bool doBridge = (isLong && envd("ASM_BRIDGE", 1) != 0) || doPE;
    std::vector<ReadStore> reads(NT);
    if (!(loadU && *loadU)) {
    // ---- stage B: sampled k1-mer count sketch
    u64 tsize = 1ULL << 26;
    while (tsize < totalBases / 4 && tsize < (1ULL << 31)) tsize <<= 1;
    const u64 tmask = tsize - 1, smask = (1ULL << sshift) - 1;
    u16* sk = (u16*)calloc(tsize, sizeof(u16));
    if (!sk) { fprintf(stderr, "out of memory (sketch)\n"); return 1; }
    const u64 k1mask = (1ULL << (2 * k1)) - 1;
    for (auto& st : raw) {
        pfor(st.n(), 1024, [&](size_t b, size_t e, int) {
            for (size_t ri = b; ri < e; ri++) {
                u64 off = st.off[ri], L = st.len(ri);
                u64 f = 0, r = 0;
                for (u64 i = 0; i < L; i++) {
                    u64 c = st.get(off + i);
                    f = ((f << 2) | c) & k1mask;
                    r = (r >> 2) | ((3 - c) << (2 * (k1 - 1)));
                    if (i >= (u64)k1 - 1) {
                        u64 h = mix64(f < r ? f : r);
                        if ((h & smask) == 0) {
                            u64 idx = (h >> 8) & tmask;
                            if (__atomic_load_n(&sk[idx], __ATOMIC_RELAXED) < 65535) __atomic_fetch_add(&sk[idx], 1, __ATOMIC_RELAXED);
                        }
                    }
                }
            }
        });
    }
    logmsg("k1=%d sketch built (%llu cells)", k1, (unsigned long long)tsize);

    // ---- stage C: abundance-aware trusted segments (+ depth-capped subsampling for long reads)
    std::vector<u64> dropped(NT, 0), keptReads(NT, 0);
    for (size_t si = 0; si < raw.size(); si++) {
        const ReadStore& st = raw[si];
        const ReadStore* mate = paired ? &raw[si ^ 1] : nullptr;
        struct Samp { u32 pos; u16 cnt; };
        pfor(st.n(), 1024, [&](size_t b, size_t e, int tid) {
            std::vector<Samp> sv;
            std::vector<u16> tmpc, thr;
            std::vector<u64> mh;
            ReadStore& dst = reads[tid];
            for (size_t ri = b; ri < e; ri++) {
                u64 off = st.off[ri], L = st.len(ri);
                sv.clear();
                u64 f = 0, r = 0;
                if (mate) {  // k-mers shared with the mate count once (overlapping mates are one observation)
                    mh.clear();
                    u64 moff = mate->off[ri], ML = mate->len(ri);
                    for (u64 i = 0; i < ML; i++) {
                        u64 c = mate->get(moff + i);
                        f = ((f << 2) | c) & k1mask;
                        r = (r >> 2) | ((3 - c) << (2 * (k1 - 1)));
                        if (i >= (u64)k1 - 1) { u64 h = mix64(f < r ? f : r); if ((h & smask) == 0) mh.push_back(h); }
                    }
                    std::sort(mh.begin(), mh.end());
                    f = r = 0;
                }
                for (u64 i = 0; i < L; i++) {
                    u64 c = st.get(off + i);
                    f = ((f << 2) | c) & k1mask;
                    r = (r >> 2) | ((3 - c) << (2 * (k1 - 1)));
                    if (i >= (u64)k1 - 1) {
                        u64 h = mix64(f < r ? f : r);
                        if ((h & smask) == 0) {
                            u16 c16 = sk[(h >> 8) & tmask];
                            if (mate && c16 > 0 && c16 < 65535 && std::binary_search(mh.begin(), mh.end(), h)) c16--;
                            sv.push_back({(u32)(i - k1 + 1), c16});
                        }
                    }
                }
                if (sv.size() < 2) continue;
                tmpc.resize(sv.size());
                for (size_t i = 0; i < sv.size(); i++) tmpc[i] = sv[i].cnt;
                std::nth_element(tmpc.begin(), tmpc.begin() + tmpc.size() / 2, tmpc.end());
                double med = tmpc[tmpc.size() / 2];
                if (med > ctarget) {
                    double fkeep = ctarget / med;
                    double u = (double)(mix64(((u64)si << 40) + ri + 0x1234567) >> 11) * (1.0 / 9007199254740992.0);
                    bool keep;
                    if (!st.q.empty()) { int qb = st.q[ri]; keep = cumBetter[qb] + u * binFrac[qb] <= fkeep; }
                    else keep = u <= fkeep;
                    if (!keep) { dropped[tid] += L; continue; }
                }
                keptReads[tid]++;
                // window thresholds
                size_t nw = std::max<u64>(1, L / 2000);
                thr.assign(nw, 0);
                {
                    size_t a = 0;
                    for (size_t w = 0; w < nw; w++) {
                        u64 wend = (w + 1 == nw) ? L : (w + 1) * L / nw;
                        size_t z = a;
                        while (z < sv.size() && sv[z].pos < wend) z++;
                        double m = med;
                        if (z - a >= 8) {
                            tmpc.resize(z - a);
                            for (size_t i = a; i < z; i++) tmpc[i - a] = sv[i].cnt;
                            std::nth_element(tmpc.begin(), tmpc.begin() + tmpc.size() / 2, tmpc.end());
                            m = tmpc[tmpc.size() / 2];
                        }
                        double t = std::max(2.0, ratio * m);
                        thr[w] = (u16)std::min(65535.0, ceil(t));
                        a = z;
                    }
                }
                long segS = -1, segE = -1;
                bool nobridge = false;
                auto emit = [&](long a, long z) {
                    if (z - a < KMIN) return;
                    for (long i = a; i < z; i++) dst.push(st.get(off + i));
                    dst.endseg();
                };
                for (size_t i = 0; i < sv.size(); i++) {
                    long p = sv[i].pos;
                    size_t w = std::min<size_t>(nw - 1, (size_t)((u64)p * nw / L));
                    bool strong = sv[i].cnt >= thr[w];
                    if (strong) {
                        // consecutive strong sampled k-mers are bridged (an unsampled stretch carries no
                        // evidence of error) unless a weak k-mer lies in between
                        if (segS < 0) { segS = p; segE = p + k1; nobridge = false; }
                        else if (p < segE || !nobridge) { segE = p + k1; nobridge = false; }
                        else { emit(segS, segE); segS = p; segE = p + k1; nobridge = false; }
                    } else if (segS >= 0) {
                        emit(segS, std::min(segE, p + k1 - 1));
                        if (segE > p + 1) { segS = p + 1; nobridge = true; } else segS = -1;
                    }
                }
                if (segS >= 0) emit(segS, segE);
            }
        });
    }
    free(sk);
    if (!doBridge) {
        for (auto& s : raw) { std::vector<u64>().swap(s.data); std::vector<u64>().swap(s.off); std::vector<u8>().swap(s.q); }
        raw.clear();
    }
    u64 tb = 0, ts = 0, dr = 0, kr = 0;
    for (int t = 0; t < NT; t++) { reads[t].finish(); tb += reads[t].nb; ts += reads[t].n(); dr += dropped[t]; kr += keptReads[t]; }
    logmsg("trusted segments: %llu segs, %llu bases (%.1f%% of input); subsampling dropped %llu bases; kept reads %llu",
           (unsigned long long)ts, (unsigned long long)tb, 100.0 * tb / totalBases, (unsigned long long)dr, (unsigned long long)kr);

    // ---- choose K list
    std::vector<int> cand;
    if (getenv("ASM_K") && *getenv("ASM_K")) {
        std::string s = getenv("ASM_K");
        size_t a = 0;
        for (;;) { size_t b = s.find(',', a); cand.push_back(atoi(s.substr(a, b == std::string::npos ? b : b - a).c_str())); if (b == std::string::npos) break; a = b + 1; }
    } else if (isLong) cand = {31, 61, 91, 127};
    else cand = {31, 51, 71, 91, 111, 127};
    {
        double minFrac = envd("ASM_KFRAC", 0.25);
        std::vector<double> km(cand.size(), 0);
        for (auto& st : reads)
            for (size_t i = 0; i < st.n(); i++) {
                u64 L = st.len(i);
                for (size_t c = 0; c < cand.size(); c++) if (L >= (u64)cand[c]) km[c] += (double)(L - cand[c] + 1);
            }
        for (size_t c = 0; c < cand.size(); c++) {
            int K = cand[c] | 1;
            if (K > 255) K = 255;
            if (c == 0 || km[c] >= minFrac * (double)tb) klist.push_back(K);
            logmsg("K candidate %d: k-mer instances %.3g (%.1f%% of trusted bases)", K, km[c], 100.0 * km[c] / std::max<double>(1, (double)tb));
        }
    }
    // partitions
    {
        int P = 64;
        while (P < 2048 && (double)tb / P > 6e6) P <<= 1;
        struct rlimit rl;
        if (getrlimit(RLIMIT_NOFILE, &rl) == 0) while (P > 16 && (u64)P + 64 > rl.rlim_cur) P >>= 1;
        pr.P = P;
        logmsg("partitions: %d", P);
    }

    // ---- stage D: multi-k iterations
    ReadStore ctgStore;
    for (size_t ki = 0; ki < klist.size(); ki++) {
        int K = klist[ki];
        ReadStore* cs = nullptr;
        ReadStore tmpStore;
        if (ki > 0) {
            for (auto& c : contigs) {
                if ((int)c.seq.size() < K) continue;
                for (char ch : c.seq) tmpStore.push(ch == 'A' ? 0 : ch == 'C' ? 1 : ch == 'G' ? 2 : 3);
                tmpStore.endseg();
            }
            tmpStore.finish();
            cs = &tmpStore;
        }
        std::vector<Contig> next;
        dispatch(K, reads, cs, pr, next, ki + 1 == klist.size());
        contigs.swap(next);
        u64 tot = 0, n500 = 0, tot500 = 0;
        for (auto& c : contigs) { tot += c.seq.size(); if (c.seq.size() >= 500) { n500++; tot500 += c.seq.size(); } }
        logmsg("K=%d done: %zu unitigs, %llu bp; >=500bp: %llu contigs, %llu bp", K, contigs.size(), (unsigned long long)tot,
               (unsigned long long)n500, (unsigned long long)tot500);
    }

    }  // end of !loadU
    if (getenv("ASM_DUMP_UNITIGS") && *getenv("ASM_DUMP_UNITIGS")) {
        FILE* f = fopen(getenv("ASM_DUMP_UNITIGS"), "w");
        if (f) {
            fprintf(f, "%d\n", klist.back());
            for (auto& c : contigs) fprintf(f, "%s %f %d %d\n", c.seq.c_str(), c.cov, (int)c.lconn, (int)c.rconn);
            fclose(f);
        }
    }
    // ---- output (written once before bridging as a fallback, then replaced by the bridged contigs)
    int Kf = klist.back();
    auto writeFasta = [&](const std::vector<Contig>& ctgs) -> bool {
        int trim = (Kf - 1) / 2;
        size_t minLen = pr.minLen;
        std::string tmpName = outfa + ".tmp";
        FILE* o = fopen(tmpName.c_str(), "w");
        if (!o) { fprintf(stderr, "cannot write %s\n", tmpName.c_str()); return false; }
        u64 nout = 0, bout = 0;
        for (auto& c : ctgs) {
            size_t L = c.seq.size();
            if (L < minLen) continue;
            size_t a = c.lconn ? trim : 0, z = c.rconn ? L - trim : L;
            if (z <= a || z - a < minLen) { a = 0; z = L; }
            fprintf(o, ">ctg%llu len=%zu cov=%.1f ends=%d%d\n", (unsigned long long)++nout, z - a, c.cov, (int)c.lconn, (int)c.rconn);
            fwrite(c.seq.data() + a, 1, z - a, o);
            fputc('\n', o);
            bout += z - a;
        }
        if (fclose(o) != 0) return false;
        if (rename(tmpName.c_str(), outfa.c_str()) != 0) { fprintf(stderr, "cannot rename %s\n", tmpName.c_str()); return false; }
        logmsg("wrote %llu contigs, %llu bp", (unsigned long long)nout, (unsigned long long)bout);
        return true;
    };
    if (!writeFasta(contigs)) return 1;
    // ---- long reads: bridge unitigs with the raw reads
    if (doBridge) {
        for (auto& st : reads) { std::vector<u64>().swap(st.data); std::vector<u64>().swap(st.off); }
        if (doPE) {
            PEParams pp;
            pp.minSupport = (int)envd("ASM_PESUPPORT", 5);
            pp.dom = envd("ASM_PEDOM", 0.1);
            std::vector<Contig> bridged;
            bridge_pairs(contigs, raw, Kf, pr.minLen, pp, bridged);
            contigs.swap(bridged);
        } else {
        BridgeParams bp;
        bp.minSupport = (int)envd("ASM_BSUPPORT", 3);
        bp.dom = envd("ASM_BDOM", 0.2);
        bp.relSupport = envd("ASM_BREL", 0.03);
        bp.graphFill = envd("ASM_GRAPHFILL", 0) != 0;
        bp.consensus = envd("ASM_CONSENSUS", 1) != 0;
        std::vector<Contig> bridged;
        bridge_long(contigs, raw, Kf, pr.minLen, bp, bridged);
        contigs.swap(bridged);
        }
        if (!writeFasta(contigs)) return 1;
    }
    return 0;
}
