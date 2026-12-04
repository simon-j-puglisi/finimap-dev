// Finimizer lookup study: Finimap's two structures (Pino for short finimizers, the prefix table
// for long ones) against "bands": one Elias-Fano-like structure per range of finimizer lengths.
//
//   lookup_bench INDEX_PREFIX QUERIES.fna [max_queries] [filter]
//
// With "filter", it studies the negative side instead: a table indexed by the first c
// characters of a key that tells, for each band, whether some finimizer of the band starts with
// those characters. A key probes only the bands whose bit is set; with no bit set it has no
// finimizer, without probing any band.
//
// The finimizers are read out of an existing Finimap index, the queries are the keys Finimap
// looks up for every position of the reads (31 characters, 2 bits each from the top bit, zero
// padded, with the number of valid characters). The set is prefix-free, so the finimizer that
// is a prefix of a key, if any, is its predecessor among the zero-padded finimizers, and at most
// one band can hold it. Every method's answers are checked against Finimap's.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <immintrin.h>
#include <iostream>
#include <string>
#include <vector>

#include "ColoredFinimizers.hh"
#include "packed_ints.hh"

using namespace std;

static uint64_t bench_ns()
{
    return chrono::duration_cast<chrono::nanoseconds>(chrono::steady_clock::now().time_since_epoch()).count();
}

struct Fin
{
    uint64_t key; // characters from the top bit, 2 bits each, zero padded
    uint8_t len;
};

// ---------------------------------------------------------------- a band of lengths [a, b]
struct Band
{
    uint64_t a = 0, b = 0, W = 0, n = 0, h = 0, l = 0, lenbits = 0;
    uint64_t lmask = 0;
    PackedInts lows, lens;
    vector<uint64_t> upper;  // per bucket: its elements as 1s, then a 0
    vector<uint32_t> zsamp;  // position of zero number 256 m
    uint64_t nbuckets = 0;

    void build(const vector<Fin> &all, uint64_t a_, uint64_t b_)
    {
        a = a_;
        b = b_;
        W = 2 * b;
        vector<uint64_t> vals, ls;
        for (const Fin &f : all)
            if (f.len >= a && f.len <= b)
            {
                vals.push_back(f.key >> (64 - W));
                ls.push_back(f.len - a);
            }
        n = vals.size(); // sorted already: the keys are sorted, and padding keeps the order
        h = n <= 1 ? 1 : (uint64_t)llround(log2((double)n));
        h = min(h, W - 1);
        l = W - h;
        if (l > 57)
        {
            l = 57;
            h = W - l;
        }
        lmask = (uint64_t(1) << l) - 1;
        vector<uint64_t> lo(n);
        for (uint64_t i = 0; i < n; i++)
            lo[i] = vals[i] & lmask;
        lows.build(lo.data(), n, l);
        lenbits = b > a ? PackedInts::bits_for(b - a) : 0;
        if (lenbits)
            lens.build(ls.data(), n, lenbits);
        nbuckets = uint64_t(1) << h;
        const uint64_t nbits = n + nbuckets + 1;
        upper.assign(nbits / 64 + 2, 0);
        zsamp.clear();
        uint64_t pos = 0, i = 0, z = 0;
        for (uint64_t j = 0; j <= nbuckets; j++) // one extra bucket at the end
        {
            while (i < n && (vals[i] >> l) == j)
            {
                upper[pos >> 6] |= uint64_t(1) << (pos & 63);
                pos++;
                i++;
            }
            if ((z & 255) == 0)
                zsamp.push_back((uint32_t)pos);
            pos++; // the zero
            z++;
        }
        if (i != n)
        {
            cerr << "band build error\n";
            exit(1);
        }
    }

    uint64_t bits() const
    {
        return n * l + n * lenbits + upper.size() * 64 + zsamp.size() * 32;
    }

    static uint64_t select_in_word(uint64_t x, uint64_t r) { return __builtin_ctzll(_pdep_u64(uint64_t(1) << r, x)); }

    // Position of zero number z, from a sampled position
    uint64_t select0(uint64_t z) const
    {
        uint64_t pos = zsamp[z >> 8], r = z & 255;
        uint64_t w = pos >> 6;
        uint64_t x = ~upper[w] & (~uint64_t(0) << (pos & 63));
        for (;;)
        {
            const uint64_t c = __builtin_popcountll(x);
            if (r < c)
                return w * 64 + select_in_word(x, r);
            r -= c;
            x = ~upper[++w];
        }
    }
    // The next zero at or after position pos
    uint64_t next0(uint64_t pos) const
    {
        uint64_t w = pos >> 6;
        uint64_t x = ~upper[w] & (~uint64_t(0) << (pos & 63));
        while (x == 0)
            x = ~upper[++w];
        return w * 64 + __builtin_ctzll(x);
    }
    // Elements of bucket j: [S, E)
    void bucket(uint64_t j, uint64_t &S, uint64_t &E) const
    {
        if (j == 0)
        {
            S = 0;
            E = next0(0);
            return;
        }
        const uint64_t p = select0(j - 1);
        S = p - (j - 1);
        E = next0(p + 1) - j;
    }
    const void *sample_addr(uint64_t j) const { return &zsamp[(j == 0 ? 0 : j - 1) >> 8]; }

    // The finimizer of this band that is a prefix of the key q with at most m valid characters:
    // returns its length (0 if none) and sets fkey (zero-padded to 64 bits)
    uint64_t lookup_range(uint64_t q, uint64_t m, uint64_t S, uint64_t E, uint64_t &fkey) const
    {
        if (n == 0)
            return 0;
        const uint64_t v = q >> (64 - W), j = v >> l, lowv = v & lmask;
        int64_t i = -1;
        bool known = false;
        for (uint64_t t = S; t < E && lows[t] <= lowv; t++)
        {
            i = t;
            known = true;
        }
        if (!known)
        {
            if (S == 0 || a == b)
                return 0; // a single length: the finimizer would be v itself, in bucket j
            i = S - 1;
        }
        const uint64_t L = lenbits ? a + lens[i] : b;
        if (L > m)
            return 0;
        const uint64_t sh = 2 * (b - L);
        const uint64_t want = (v >> sh) << sh;
        if (known)
        {
            if (((j << l) | lows[i]) != want)
                return 0;
        }
        else
        {
            const uint64_t jw = want >> l;
            if (jw >= j || lows[i] != (want & lmask))
                return 0;
            uint64_t S2, E2;
            bucket(jw, S2, E2);
            if ((uint64_t)i < S2 || (uint64_t)i >= E2)
                return 0;
        }
        fkey = want << (64 - W);
        return L;
    }
    uint64_t lookup(uint64_t q, uint64_t m, uint64_t &fkey) const
    {
        if (n == 0)
            return 0;
        const uint64_t j = (q >> (64 - W)) >> l;
        uint64_t S, E;
        bucket(j, S, E);
        return lookup_range(q, m, S, E, fkey);
    }
};

// ---------------------------------------------------------------- queries
static int code(char c)
{
    switch (c)
    {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
    }
}

struct Queries
{
    vector<uint64_t> key;
    vector<uint8_t> maxlen;
    vector<uint32_t> read; // read number, for the correlation of neighbours
};

static void add_read(const string &r, uint32_t rid, Queries &Q, uint64_t limit)
{
    const uint64_t K = 31, len = r.size();
    if (len < K)
        return;
    vector<uint8_t> run(len);
    uint64_t c = 0;
    for (uint64_t p = len; p-- > 0;)
    {
        c = code(r[p]) < 4 ? min<uint64_t>(c + 1, K) : 0;
        run[p] = (uint8_t)c;
    }
    uint64_t key = 0;
    for (uint64_t q = 0; q < len + K - 1 && Q.key.size() < limit; q++)
    {
        const uint64_t cd = q < len ? (code(r[q]) & 3) : 0;
        key = (key << 2) | (cd << 2);
        if (q + 1 >= K)
        {
            const uint64_t p = q + 1 - K;
            if (run[p] > 0)
            {
                Q.key.push_back(key);
                Q.maxlen.push_back(run[p]);
                Q.read.push_back(rid);
            }
        }
    }
}

static Queries read_queries(const string &fn, uint64_t limit)
{
    Queries Q;
    ifstream in(fn);
    string line, seq;
    uint32_t rid = 0;
    bool fastq = false;
    uint64_t lineno = 0;
    while (getline(in, line) && Q.key.size() < limit)
    {
        if (lineno == 0)
            fastq = !line.empty() && line[0] == '@';
        if (fastq)
        {
            if (lineno % 4 == 1)
                add_read(line, rid++, Q, limit);
        }
        else if (!line.empty() && line[0] == '>')
        {
            if (!seq.empty())
                add_read(seq, rid++, Q, limit);
            seq.clear();
        }
        else
            seq += line;
        lineno++;
    }
    if (!fastq && !seq.empty())
        add_read(seq, rid++, Q, limit);
    return Q;
}

// ---------------------------------------------------------------- band configurations
static double band_bits_estimate(const vector<uint64_t> &cnt, uint64_t a, uint64_t b)
{
    double n = 0;
    for (uint64_t L = a; L <= b; L++)
        n += cnt[L];
    if (n == 0)
        return 64; // a band costs a little even when empty
    double h = n <= 1 ? 1 : llround(log2(n));
    double lb = b > a ? ceil(log2((double)(b - a + 1))) : 0;
    return n * (2 * b - h) + n + pow(2, h) * (1 + 32.0 / 256) + n * lb;
}

// The partition of [lo, hi] into m bands of least estimated space
static vector<pair<uint64_t, uint64_t>> best_bands(const vector<uint64_t> &cnt, uint64_t lo, uint64_t hi, uint64_t m)
{
    const uint64_t N = hi - lo + 1;
    const double INF = 1e300;
    vector<vector<double>> D(m + 1, vector<double>(N + 1, INF));
    vector<vector<uint64_t>> P(m + 1, vector<uint64_t>(N + 1, 0));
    D[0][0] = 0;
    for (uint64_t t = 1; t <= m; t++)
        for (uint64_t e = 1; e <= N; e++)
            for (uint64_t s = 0; s < e; s++)
                if (D[t - 1][s] < INF)
                {
                    const double v = D[t - 1][s] + band_bits_estimate(cnt, lo + s, lo + e - 1);
                    if (v < D[t][e])
                    {
                        D[t][e] = v;
                        P[t][e] = s;
                    }
                }
    vector<pair<uint64_t, uint64_t>> out;
    uint64_t e = N;
    for (uint64_t t = m; t >= 1; t--)
    {
        const uint64_t s = P[t][e];
        out.push_back({lo + s, lo + e - 1});
        e = s;
    }
    reverse(out.begin(), out.end());
    return out;
}

// ---------------------------------------------------------------- main
int main(int argc, char **argv)
{
    if (argc < 3)
    {
        cerr << "usage: lookup_bench INDEX_PREFIX QUERIES.fna [max_queries] [filter]\n";
        return 1;
    }
    const uint64_t limit = argc > 3 ? stoull(argv[3]) : 20000000;
    const bool filter_mode = argc > 4 && string(argv[4]) == "filter";
    CompressedColoredFinimizers index;
    index.load(argv[1]);
    Fluke8 &f8 = index.f8;
    PrefTab &pt = index.pt;

    // ---- the finimizers, and the answer of each rank
    vector<Fin> fins;
    const Pino &P = f8._pino;
    const uint64_t U = f8.getUpperlen();
    const uint64_t n_f8 = f8.getn();
    vector<uint64_t> rank_key(n_f8 + pt.nfins());
    vector<uint8_t> rank_len(n_f8 + pt.nfins());
    {
        const uint64_t nb = (P.max() >> 8) + 1;
        for (uint64_t j = 0; j < nb; j++)
            for (uint64_t i = P.bucket_start(j), e = P.bucket_start(j + 1); i < e; i++)
            {
                const uint64_t v = (j << 8) | P.low(i);
                rank_key[i] = v << (64 - 2 * U);
                rank_len[i] = (uint8_t)f8.length(i);
            }
        const uint64_t pl = pt.preflen();
        for (uint64_t p = 0; p < pt.nprefs(); p++)
        {
            const uint32_t x = pt.bucket_entry(p);
            if (x & 1)
                continue;
            const uint32_t s = x >> 1, y = pt.bucket_entry(p + 1);
            const uint32_t blen = (y >> 1) + (y & 1) - s;
            for (uint32_t i = s; i < s + blen; i++)
            {
                rank_key[n_f8 + i] = (p << (64 - 2 * pl)) | (pt.A(i) >> (2 * pl));
                rank_len[n_f8 + i] = (uint8_t)pt.len(i);
            }
        }
        for (uint64_t r = 0; r < rank_key.size(); r++)
            fins.push_back({rank_key[r], rank_len[r]});
        // check: every finimizer is found by Finimap's own lookup, with its rank
        uint64_t bad = 0;
        for (uint64_t r = 0; r < rank_key.size(); r += 97)
        {
            auto x = r < n_f8 ? f8.finiLookup(rank_key[r], 31) : pt.finiLookup(rank_key[r], 31);
            const int64_t want = r < n_f8 ? (int64_t)r : (int64_t)(r - n_f8);
            if (x.first != want || x.second != rank_len[r])
                bad++;
        }
        sort(fins.begin(), fins.end(), [](const Fin &x, const Fin &y) { return x.key < y.key; });
        for (uint64_t i = 1; i < fins.size(); i++)
            if (fins[i].key == fins[i - 1].key)
                bad++;
        cerr << "finimizers: " << fins.size() << " (" << n_f8 << " short, " << pt.nfins() << " long), enumeration errors: " << bad << "\n";
        if (bad)
            return 1;
    }
    vector<uint64_t> cnt(32, 0);
    uint64_t lo = 31, hi = 0;
    for (const Fin &f : fins)
    {
        cnt[f.len]++;
        lo = min<uint64_t>(lo, f.len);
        hi = max<uint64_t>(hi, f.len);
    }
    const double nf = fins.size();
    const uint64_t finimap_bytes = f8.sizeInBytes() + pt.sizeInBytes();
    cout << "SET n=" << fins.size() << " lengths " << lo << ".." << hi << "  Finimap structures: "
         << finimap_bytes / 1e6 << " MB (" << finimap_bytes * 8 / nf << " bits/finimizer)\n";

    // ---- queries
    Queries Q = read_queries(argv[2], limit);
    const uint64_t nq = Q.key.size();
    cout << "QUERIES " << nq << " keys from " << (Q.read.empty() ? 0 : Q.read.back() + 1) << " reads of " << argv[2] << "\n";

    // ---- Finimap's lookup: the reference answers
    // Answers: the finimizer's zero-padded key | 1 (its low bits are free, and in a prefix-free
    // set the padded key identifies the finimizer), 0 if none
    vector<uint64_t> ref(nq);
    vector<uint8_t> ref_len(nq, 0);
    vector<uint32_t> order(nq);
    auto sort_queries = [&]() {
        vector<uint64_t> start(65537, 0);
        for (uint64_t i = 0; i < nq; i++)
            start[(Q.key[i] >> 48) + 1]++;
        for (uint64_t i = 0; i < 65536; i++)
            start[i + 1] += start[i];
        for (uint64_t i = 0; i < nq; i++)
            order[start[Q.key[i] >> 48]++] = (uint32_t)i;
    };
    {
        uint64_t t0 = bench_ns();
        sort_queries();
        uint64_t t1 = bench_ns();
        cout << "SORT " << (t1 - t0) / (double)nq << " ns/query (bucket sort by the top 16 bits, as in Finimap)\n";
    }
    // The queries in each order, contiguous: key, valid characters, position (where the answer goes)
    struct Q3
    {
        uint64_t key;
        uint32_t pos;
        uint8_t m;
    };
    vector<Q3> qs_sorted(nq), qs_plain(nq);
    for (uint64_t t = 0; t < nq; t++)
    {
        qs_sorted[t] = {Q.key[order[t]], order[t], Q.maxlen[order[t]]};
        qs_plain[t] = {Q.key[t], (uint32_t)t, Q.maxlen[t]};
    }
    auto finimap_lookup = [&](bool sorted, vector<uint64_t> &ans) {
        ans.assign(nq, 0);
        const vector<Q3> &qs = sorted ? qs_sorted : qs_plain;
        for (uint64_t t = 0; t < nq; t++)
        {
            const uint64_t i = qs[t].pos;
            auto x = pt.finiLookup(qs[t].key, qs[t].m);
            if (x.first >= 0)
            {
                ans[i] = rank_key[n_f8 + x.first] | 1;
                ref_len[i] = (uint8_t)x.second;
            }
        }
        for (uint64_t t = 0; t < nq; t++)
        {
            const uint64_t i = qs[t].pos;
            if (ans[i])
                continue;
            auto x = f8.finiLookup(qs[t].key, qs[t].m);
            if (x.first >= 0)
            {
                ans[i] = rank_key[x.first] | 1;
                ref_len[i] = (uint8_t)x.second;
            }
        }
    };
    const int REPS = 3;
    auto timeit = [&](auto f) {
        uint64_t best = UINT64_MAX;
        for (int r = 0; r < REPS; r++)
        {
            uint64_t t0 = bench_ns();
            f();
            best = min(best, bench_ns() - t0);
        }
        return best / (double)nq;
    };
    vector<uint64_t> ans;
    double fs = timeit([&] { finimap_lookup(true, ref); });
    double fu = timeit([&] { finimap_lookup(false, ans); });
    uint64_t found = 0;
    vector<uint64_t> hitlen(32, 0);
    for (uint64_t i = 0; i < nq; i++)
        if (ref[i])
        {
            found++;
            hitlen[ref_len[i]]++;
        }
    if (ans != ref)
        cout << "WARNING Finimap's lookup differs between orders\n";
    cout << "FINIMAP " << finimap_bytes * 8 / nf << " bits/finimizer, sorted " << fs << " ns/query, unsorted " << fu
         << " ns/query; " << 100.0 * found / nq << "% of the keys have a finimizer\n";
    cout << "HITS by length:";
    for (uint64_t L = lo; L <= hi; L++)
        cout << " " << L << ":" << hitlen[L];
    cout << "\n";

    if (filter_mode)
    {
        // ---- the negative side: band masks by the first c characters
        uint64_t misses = 0;
        for (uint64_t i = 0; i < nq; i++)
            misses += ref[i] == 0;
        cout << "MISSES " << 100.0 * misses / nq << "% of the keys have no finimizer\n";
        struct Cfg
        {
            string name;
            vector<pair<uint64_t, uint64_t>> ranges;
            bool finimap; // Finimap's own structures as the two bands (short, long)
        };
        vector<Cfg> cfgs{{"finimap+mask", {{lo, U}, {U + 1, hi}}, true},
                         {"bands2", {{lo, 16}, {17, hi}}, false},
                         {"bands4", best_bands(cnt, lo, hi, 4), false},
                         {"bands8", best_bands(cnt, lo, hi, 8), false}};
        for (const Cfg &cf : cfgs)
        {
            const uint64_t B = cf.ranges.size();
            vector<Band> bands;
            uint64_t band_bits = finimap_bytes * 8;
            if (!cf.finimap)
            {
                bands.resize(B);
                band_bits = 0;
                for (uint64_t j = 0; j < B; j++)
                {
                    bands[j].build(fins, cf.ranges[j].first, cf.ranges[j].second);
                    band_bits += bands[j].bits();
                }
            }
            const uint64_t w = B <= 1 ? 1 : B <= 2 ? 2 : B <= 4 ? 4 : 8; // bits per table entry
            vector<int8_t> band_of(nq, -1);
            vector<uint64_t> hits(B, 0);
            for (uint64_t i = 0; i < nq; i++)
                if (ref[i])
                    for (uint64_t j = 0; j < B; j++)
                        if (ref_len[i] >= cf.ranges[j].first && ref_len[i] <= cf.ranges[j].second)
                            band_of[i] = (int8_t)j, hits[j]++;
            vector<uint64_t> byp(B);
            {
                vector<uint64_t> train(B, 0);
                for (uint64_t i = 0; i < max<uint64_t>(nq / 100, 1); i++)
                    if (band_of[i] >= 0)
                        train[band_of[i]]++;
                for (uint64_t j = 0; j < B; j++)
                    byp[j] = j;
                stable_sort(byp.begin(), byp.end(), [&](uint64_t x, uint64_t y) { return train[x] > train[y]; });
                if (cf.finimap)
                    byp = {1, 0}; // Finimap probes the long finimizers first
            }
            cout << "\nFILTER-CONFIG " << cf.name << " bands";
            for (auto &r : cf.ranges)
                cout << " [" << r.first << "-" << r.second << "]";
            cout << "  structures " << band_bits / 8e6 << " MB (" << band_bits / nf << " bits/finimizer)\n";

            // without a table: every miss probes every band
            auto probe_once = [&](uint64_t j, uint64_t key, uint64_t m, uint64_t &fk) -> uint64_t {
                if (!cf.finimap)
                    return bands[j].lookup(key, m, fk);
                auto x = j == 1 ? pt.finiLookup(key, m) : f8.finiLookup(key, m);
                if (x.first < 0)
                    return 0;
                fk = j == 1 ? rank_key[n_f8 + x.first] : rank_key[x.first];
                return x.second;
            };
            vector<uint64_t> out(nq);
            auto check = [&](const string &what, double ns) {
                uint64_t bad = 0;
                for (uint64_t i = 0; i < nq; i++)
                    bad += out[i] != ref[i];
                cout << "  " << what << ": " << ns << " ns/query" << (bad ? "  MISMATCHES " + to_string(bad) : "") << "\n";
            };
            auto plain = [&](bool sorted) {
                const vector<Q3> &qs = sorted ? qs_sorted : qs_plain;
                for (const Q3 &q : qs)
                {
                    out[q.pos] = 0;
                    for (uint64_t r = 0; r < B; r++)
                    {
                        uint64_t fk;
                        if (probe_once(byp[r], q.key, q.m, fk))
                        {
                            out[q.pos] = fk | 1;
                            break;
                        }
                    }
                }
            };
            double probes0 = 0;
            for (uint64_t i = 0; i < nq; i++)
            {
                if (band_of[i] < 0)
                    probes0 += B;
                else
                    for (uint64_t r = 0; r < B; r++)
                        if ((int)byp[r] == band_of[i])
                        {
                            probes0 += r + 1;
                            break;
                        }
            }
            cout << "  no table: " << probes0 / nq << " probes/query\n";
            check("no table, one at a time, sorted", timeit([&] { plain(true); }));
            check("no table, one at a time, unsorted", timeit([&] { plain(false); }));

            for (uint64_t c : {11, 12, 13, 14})
            {
                // the table: entry x (the first c characters) has bit j if a finimizer of band j
                // starts with x; a finimizer shorter than c sets the bit of all its extensions
                const uint64_t entries = uint64_t(1) << (2 * c);
                vector<uint64_t> tab((entries * w + 63) / 64 + 1, 0);
                auto setbit = [&](uint64_t x, uint64_t j) { const uint64_t b = x * w + j; tab[b >> 6] |= uint64_t(1) << (b & 63); };
                auto entry = [&](uint64_t x) -> uint64_t { const uint64_t b = x * w; return (tab[b >> 6] >> (b & 63)) & ((uint64_t(1) << w) - 1); };
                for (const Fin &f : fins)
                {
                    uint64_t j = 0;
                    while (f.len > cf.ranges[j].second)
                        j++;
                    const uint64_t x = f.key >> (64 - 2 * c);
                    const uint64_t ext = f.len >= c ? 1 : uint64_t(1) << (2 * (c - f.len));
                    for (uint64_t e = 0; e < ext; e++)
                        setbit(x + e, j);
                }
                uint64_t nonzero = 0;
                for (uint64_t x = 0; x < entries; x++)
                    nonzero += entry(x) != 0;
                const uint64_t all = (uint64_t(1) << B) - 1;
                auto mask_of = [&](const Q3 &q) -> uint64_t { return q.m < c ? all : entry(q.key >> (64 - 2 * c)); };
                // statistics
                uint64_t rej = 0, rej_miss = 0, lost = 0;
                double probes = 0;
                for (const Q3 &q : qs_plain)
                {
                    const uint64_t m = mask_of(q);
                    const int bo = band_of[q.pos];
                    if (m == 0)
                    {
                        rej++;
                        rej_miss += bo < 0;
                    }
                    if (bo >= 0 && !((m >> bo) & 1))
                        lost++;
                    for (uint64_t r = 0; r < B; r++)
                        if ((m >> byp[r]) & 1)
                        {
                            probes++;
                            if ((int)byp[r] == bo)
                                break;
                        }
                }
                cout << "  c=" << c << ": table " << entries * w / 8e6 << " MB (" << w << " bits/entry, " << 100.0 * nonzero / entries
                     << "% of entries nonzero); answers 'none' for " << 100.0 * rej / nq << "% of the keys (" << (misses ? 100.0 * rej_miss / misses : 0)
                     << "% of the misses); " << probes / nq << " probes/query" << (lost ? "  LOST HITS " + to_string(lost) : "") << "\n";
                // timing: one at a time, the table first
                auto with_tab = [&](bool sorted) {
                    const vector<Q3> &qs = sorted ? qs_sorted : qs_plain;
                    for (const Q3 &q : qs)
                    {
                        out[q.pos] = 0;
                        const uint64_t m = mask_of(q);
                        for (uint64_t r = 0; r < B && m; r++)
                        {
                            if (!((m >> byp[r]) & 1))
                                continue;
                            uint64_t fk;
                            if (probe_once(byp[r], q.key, q.m, fk))
                            {
                                out[q.pos] = fk | 1;
                                break;
                            }
                        }
                    }
                };
                check("  c=" + to_string(c) + ", one at a time, sorted", timeit([&] { with_tab(true); }));
                check("  c=" + to_string(c) + ", one at a time, unsorted", timeit([&] { with_tab(false); }));
                if (cf.finimap)
                    continue;
                // prefetched: table entries for a group, then that group's probes of its set bands
                auto with_tab_pf = [&](bool sorted) {
                    const vector<Q3> &qs = sorted ? qs_sorted : qs_plain;
                    const uint64_t G = 16;
                    uint64_t M[G], S[G * 8], E[G * 8];
                    for (uint64_t g0 = 0; g0 < nq; g0 += G)
                    {
                        const uint64_t g1 = min(nq, g0 + G);
                        for (uint64_t t = g0; t < g1; t++)
                            __builtin_prefetch(&tab[((qs[t].key >> (64 - 2 * c)) * w) >> 6]);
                        for (uint64_t t = g0; t < g1; t++)
                        {
                            const uint64_t m = M[t - g0] = mask_of(qs[t]);
                            for (uint64_t j = 0; j < B; j++)
                                if ((m >> j) & 1)
                                    __builtin_prefetch(bands[j].sample_addr((qs[t].key >> (64 - bands[j].W)) >> bands[j].l));
                        }
                        for (uint64_t t = g0; t < g1; t++)
                            for (uint64_t j = 0; j < B; j++)
                                if ((M[t - g0] >> j) & 1)
                                {
                                    const Band &bd = bands[j];
                                    const uint64_t bj = (qs[t].key >> (64 - bd.W)) >> bd.l;
                                    const uint64_t p = bd.zsamp[(bj == 0 ? 0 : bj - 1) >> 8];
                                    __builtin_prefetch(bd.upper.data() + (p >> 6));
                                    __builtin_prefetch(bd.upper.data() + (p >> 6) + 8);
                                }
                        for (uint64_t t = g0; t < g1; t++)
                            for (uint64_t j = 0; j < B; j++)
                                if ((M[t - g0] >> j) & 1)
                                {
                                    const Band &bd = bands[j];
                                    uint64_t s0, e0;
                                    bd.bucket((qs[t].key >> (64 - bd.W)) >> bd.l, s0, e0);
                                    S[(t - g0) * 8 + j] = s0;
                                    E[(t - g0) * 8 + j] = e0;
                                    __builtin_prefetch(bd.lows.address(s0 == 0 ? 0 : s0 - 1));
                                    if (bd.lenbits)
                                        __builtin_prefetch(bd.lens.address(s0 == 0 ? 0 : s0 - 1));
                                }
                        for (uint64_t t = g0; t < g1; t++)
                        {
                            const Q3 &q = qs[t];
                            out[q.pos] = 0;
                            for (uint64_t j = 0; j < B; j++)
                                if ((M[t - g0] >> j) & 1)
                                {
                                    uint64_t fk;
                                    if (bands[j].lookup_range(q.key, q.m, S[(t - g0) * 8 + j], E[(t - g0) * 8 + j], fk))
                                    {
                                        out[q.pos] = fk | 1;
                                        break;
                                    }
                                }
                        }
                    }
                };
                check("  c=" + to_string(c) + ", prefetched, sorted", timeit([&] { with_tab_pf(true); }));
                check("  c=" + to_string(c) + ", prefetched, unsorted", timeit([&] { with_tab_pf(false); }));
            }
        }
        cout << "\nDONE\n";
        return 0;
    }

    // ---- band configurations
    vector<pair<string, vector<pair<uint64_t, uint64_t>>>> configs;
    configs.push_back({"finimap-split", {{lo, 16}, {17, hi}}});
    for (uint64_t m : {2, 3, 4, 6, 8})
        configs.push_back({"best" + to_string(m), best_bands(cnt, lo, hi, m)});
    {
        vector<pair<uint64_t, uint64_t>> each;
        for (uint64_t L = lo; L <= hi; L++)
            each.push_back({L, L});
        configs.push_back({"per-length", each});
    }

    for (auto &[name, ranges] : configs)
    {
        const uint64_t B = ranges.size();
        vector<Band> bands(B);
        uint64_t total_bits = 0;
        for (uint64_t j = 0; j < B; j++)
        {
            bands[j].build(fins, ranges[j].first, ranges[j].second);
            total_bits += bands[j].bits();
        }
        // which band answers each query, and how often each band answers
        vector<int8_t> band_of(nq, -1);
        vector<uint64_t> hits(B, 0);
        for (uint64_t i = 0; i < nq; i++)
            if (ref[i])
                for (uint64_t j = 0; j < B; j++)
                    if (ref_len[i] >= bands[j].a && ref_len[i] <= bands[j].b)
                    {
                        band_of[i] = (int8_t)j;
                        hits[j]++;
                    }
        cout << "\nCONFIG " << name << " bands";
        for (uint64_t j = 0; j < B; j++)
            cout << " [" << ranges[j].first << "-" << ranges[j].second << "]";
        cout << "  " << total_bits / 8e6 << " MB (" << total_bits / nf << " bits/finimizer)\n";
        cout << "  band sizes (MB):";
        for (uint64_t j = 0; j < B; j++)
            cout << " " << bands[j].bits() / 8e6;
        cout << "\n  share of the hits:";
        for (uint64_t j = 0; j < B; j++)
            cout << " " << (found ? 100.0 * hits[j] / found : 0) << "%";
        cout << "\n";

        // probe orders: by length up, down, by share of the hits (estimated from the first 1%)
        vector<uint64_t> up(B), down(B), byp(B);
        for (uint64_t j = 0; j < B; j++)
            up[j] = j, down[j] = B - 1 - j;
        {
            vector<uint64_t> train(B, 0);
            for (uint64_t i = 0; i < max<uint64_t>(nq / 100, 1); i++)
                if (band_of[i] >= 0)
                    train[band_of[i]]++;
            byp = up;
            stable_sort(byp.begin(), byp.end(), [&](uint64_t x, uint64_t y) { return train[x] > train[y]; });
        }
        // expected probes, sequential with early exit; and with the band of the previous
        // position of the same read first (adaptive)
        auto probes = [&](const vector<uint64_t> &ord) {
            vector<uint64_t> rank(B);
            for (uint64_t r = 0; r < B; r++)
                rank[ord[r]] = r;
            double s = 0;
            for (uint64_t i = 0; i < nq; i++)
                s += band_of[i] < 0 ? B : rank[band_of[i]] + 1;
            return s / nq;
        };
        double adapt = 0;
        uint64_t same_as_prev = 0, with_prev = 0;
        {
            vector<uint64_t> rank(B);
            for (uint64_t r = 0; r < B; r++)
                rank[byp[r]] = r;
            int prev = -1;
            for (uint64_t i = 0; i < nq; i++)
            {
                if (i == 0 || Q.read[i] != Q.read[i - 1])
                    prev = -1;
                const int bo = band_of[i];
                if (bo < 0)
                    adapt += B;
                else if (prev >= 0 && bo == prev)
                    adapt += 1;
                else if (prev >= 0)
                    adapt += 1 + rank[bo] + (rank[bo] < rank[prev] ? 1 : 0);
                else
                    adapt += rank[bo] + 1;
                if (prev >= 0 && bo >= 0)
                {
                    with_prev++;
                    same_as_prev += bo == prev;
                }
                if (bo >= 0)
                    prev = bo;
            }
            adapt /= nq;
        }
        cout << "  probes per query (sequential, stop at the hit): by length up " << probes(up) << ", down " << probes(down)
             << ", by share of hits " << probes(byp) << ", previous position's band first " << adapt
             << " (same band as the previous hit: " << (with_prev ? 100.0 * same_as_prev / with_prev : 0) << "%)\n";

        // timed methods
        vector<uint64_t> out(nq);
        auto check = [&](const char *what, double ns) {
            uint64_t bad = 0;
            for (uint64_t i = 0; i < nq; i++)
                bad += out[i] != ref[i];
            cout << "  " << what << ": " << ns << " ns/query" << (bad ? "  MISMATCHES " + to_string(bad) : "") << "\n";
        };
        // (1) sequential with early exit, one query at a time, in a given probe order
        auto seq = [&](const vector<uint64_t> &ord, bool sorted) {
            const vector<Q3> &qs = sorted ? qs_sorted : qs_plain;
            for (uint64_t t = 0; t < nq; t++)
            {
                const Q3 &q = qs[t];
                out[q.pos] = 0;
                for (uint64_t r = 0; r < B; r++)
                {
                    uint64_t fk;
                    if (bands[ord[r]].lookup(q.key, q.m, fk))
                    {
                        out[q.pos] = fk | 1;
                        break;
                    }
                }
            }
        };
        // (2) rounds: in each round, the queries without an answer yet probe the round's bands,
        // in groups of G queries whose probes (three dependent loads each) are prefetched in
        // stages, so that many are in flight at once
        vector<Q3> pend, next;
        auto rounds = [&](const vector<vector<uint64_t>> &rs, bool sorted) {
            const uint64_t G = 16;
            const uint64_t MB = B;
            vector<uint64_t> S(G * MB), E(G * MB);
            pend = sorted ? qs_sorted : qs_plain;
            for (const Q3 &q : pend)
                out[q.pos] = 0;
            for (const vector<uint64_t> &rb : rs)
            {
                next.clear();
                const uint64_t R = rb.size();
                const uint64_t np = pend.size();
                for (uint64_t g0 = 0; g0 < np; g0 += G)
                {
                    const uint64_t g1 = min(np, g0 + G);
                    for (uint64_t t = g0; t < g1; t++)
                        for (uint64_t r = 0; r < R; r++)
                        {
                            const Band &bd = bands[rb[r]];
                            if (bd.n)
                                __builtin_prefetch(bd.sample_addr((pend[t].key >> (64 - bd.W)) >> bd.l));
                        }
                    for (uint64_t t = g0; t < g1; t++)
                        for (uint64_t r = 0; r < R; r++)
                        {
                            const Band &bd = bands[rb[r]];
                            if (!bd.n)
                                continue;
                            const uint64_t bj = (pend[t].key >> (64 - bd.W)) >> bd.l;
                            const uint64_t p = bd.zsamp[(bj == 0 ? 0 : bj - 1) >> 8];
                            __builtin_prefetch(bd.upper.data() + (p >> 6));
                            __builtin_prefetch(bd.upper.data() + (p >> 6) + 8);
                        }
                    for (uint64_t t = g0; t < g1; t++)
                        for (uint64_t r = 0; r < R; r++)
                        {
                            const Band &bd = bands[rb[r]];
                            if (!bd.n)
                                continue;
                            const uint64_t bj = (pend[t].key >> (64 - bd.W)) >> bd.l;
                            uint64_t s0, e0;
                            bd.bucket(bj, s0, e0);
                            S[(t - g0) * MB + r] = s0;
                            E[(t - g0) * MB + r] = e0;
                            __builtin_prefetch(bd.lows.address(s0 == 0 ? 0 : s0 - 1));
                            if (bd.lenbits)
                                __builtin_prefetch(bd.lens.address(s0 == 0 ? 0 : s0 - 1));
                        }
                    for (uint64_t t = g0; t < g1; t++)
                    {
                        const Q3 &q = pend[t];
                        bool hit = false;
                        for (uint64_t r = 0; r < R && !hit; r++)
                        {
                            uint64_t fk;
                            if (bands[rb[r]].lookup_range(q.key, q.m, S[(t - g0) * MB + r], E[(t - g0) * MB + r], fk))
                            {
                                out[q.pos] = fk | 1;
                                hit = true;
                            }
                        }
                        if (!hit)
                            next.push_back(q);
                    }
                }
                swap(pend, next);
            }
        };
        vector<vector<uint64_t>> all_at_once{up}, one_by_one, top_then_rest;
        for (uint64_t r = 0; r < B; r++)
            one_by_one.push_back({byp[r]});
        top_then_rest.push_back({byp[0]});
        if (B > 1)
            top_then_rest.push_back(vector<uint64_t>(byp.begin() + 1, byp.end()));
        for (bool sorted : {true, false})
        {
            const string sfx = sorted ? ", sorted" : ", unsorted";
            check(("one query at a time, by length up" + sfx).c_str(), timeit([&] { seq(up, sorted); }));
            check(("one query at a time, by share of hits" + sfx).c_str(), timeit([&] { seq(byp, sorted); }));
            check(("prefetched, all bands at once" + sfx).c_str(), timeit([&] { rounds(all_at_once, sorted); }));
            check(("prefetched, one band per round by share of hits" + sfx).c_str(), timeit([&] { rounds(one_by_one, sorted); }));
            if (B > 2)
                check(("prefetched, likeliest band, then the rest at once" + sfx).c_str(), timeit([&] { rounds(top_then_rest, sorted); }));
        }
    }
    cout << "\nDONE\n";
    return 0;
}
