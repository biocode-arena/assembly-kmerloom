// KmerLoom - common utilities, read store, FASTQ parsing
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cstdarg>
#include <cmath>
#include <string>
#include <vector>
#include <algorithm>
#include <thread>
#include <mutex>
#include <atomic>
#include <chrono>
#include <memory>
#include <sys/resource.h>
#include <sys/stat.h>
#include <unistd.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef uint16_t u16;
typedef uint8_t u8;

extern int NT;
double now_s();
void logmsg(const char* fmt, ...);

template <class F>
static void pfor(size_t n, size_t chunk, F f) {
    std::atomic<size_t> next(0);
    auto worker = [&](int tid) {
        for (;;) {
            size_t b = next.fetch_add(chunk);
            if (b >= n) break;
            size_t e = std::min(n, b + chunk);
            f(b, e, tid);
        }
    };
    std::vector<std::thread> th;
    for (int t = 1; t < NT; t++) th.emplace_back(worker, t);
    worker(0);
    for (auto& x : th) x.join();
}

static inline u64 mix64(u64 x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

// 2-bit packed collection of sequence segments
struct ReadStore {
    std::vector<u64> data;
    u64 nb = 0, cur = 0;
    std::vector<u64> off;
    std::vector<u8> q;  // optional per-segment quality bin (quarter-Phred of mean error)
    bool finished = false;
    ReadStore() { off.push_back(0); }
    inline void push(u8 b) {
        cur |= (u64)b << ((nb & 31) * 2);
        if ((++nb & 31) == 0) { data.push_back(cur); cur = 0; }
    }
    inline void endseg() { off.push_back(nb); }
    void finish() { if (!finished) { data.push_back(cur); data.push_back(0); finished = true; } }
    inline u8 get(u64 i) const { return (data[i >> 5] >> ((i & 31) * 2)) & 3; }
    size_t n() const { return off.size() - 1; }
    u64 len(size_t i) const { return off[i + 1] - off[i]; }
    inline u64 word(u64 p) const {
        u64 qi = p >> 5; int r = (int)(p & 31) * 2;
        u64 v = data[qi] >> r;
        if (r) v |= data[qi + 1] << (64 - r);
        return v;
    }
};

void parse_fastq(const std::string& path, const std::string& decomp, ReadStore& st, bool wantq, int minlen, bool single);
