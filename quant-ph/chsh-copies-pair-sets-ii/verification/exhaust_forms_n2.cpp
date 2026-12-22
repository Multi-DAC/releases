// Exhaustive check of condition (iii') at two copies: K(1_S, 1_S) >= 0 for EVERY spanned subset S of Omega^2.
//
// For each form in forms_n2.json (two forms and two controls) the program evaluates the integer
//     V(S) = c(S)^T DI c(S),        c(S)[m] = sum over x in S of m(x),        K(1_S, 1_S) = V(S) / (65536 den),
// for all 55,720,396,530 spanned subsets S of the 256 points of Omega^2 (the empty set included). Every number in the
// evaluation is an integer. Nothing is skipped, nothing is rounded, and no floating point is used in the decision.
//
// 1. Which sets. Omega^2 is a product of four wings A1, B1, A2, B2; a wing has four points (n0, n1), its outcomes at
//    settings 0 and 1, and W_2 is spanned by the products of 1, (-1)^n0, (-1)^n1 on each wing. A 0/1 function f is in
//    W_2 iff on each wing, with the other three fixed, f(00) + f(11) = f(01) + f(10). So the spanned sets of k wings
//    are the quadruples (g00, g01, g10, g11) of spanned sets of k - 1 wings with 1_g00 + 1_g11 = 1_g01 + 1_g10.
//    The numbers for k = 1, 2, 3 are 6, 90, 51678 (built below), and for k = 4 the sets are the pairs of ordered
//    pairs (g00, g11), (g01, g10) that have the same sum h. All sums h are visited, so all spanned sets are.
// 2. The value. Let z(g) be the 27 monomial sums of a three-wing set g. With h = g00 + g11, u = z(h),
//    x = z(g00) - z(g11), y = z(g01) - z(g10), the 81 sums c(S) are, in the last wing's basis (1, (-1)^n0, (-1)^n1),
//    (2 u, x + y, x - y). So for a symmetric DI with 27 x 27 blocks D11, D12, D13, D22, D23, D33:
//        V = 4 u'D11 u + 4 u'D12 (x + y) + 4 u'D13 (x - y) + (x + y)'D22 (x + y) + (x - y)'D33 (x - y)
//            + 2 (x + y)'D23 (x - y)
//          = c0 + lx(x) + qx(x) + ly(y) + qy(y) + t(x, y),   t(x, y) = 2 x'M y,  M = D22 - D33 - D23 + D23'.
//    Exchanging g00 and g11 changes the sign of x, and exchanging g01 and g10 that of y; the four sets so obtained
//    share c0, qx, qy and |lx|, |ly|, |t|, so one product x'M y serves four sets.
// 3. No overflow. |c(S)[m]| <= 256, and every partial sum is at most 64 * 256^2 * (sum of |DI|) in absolute value;
//    the program stops unless that is below 2^63. For speed the vector w = 2 M'x is split as w = 2^20 w1 + w0 with
//    0 <= w0 < 2^20, and w1.y and w0.y are summed in 32 bits: the program stops unless |w1| < 2^20 and every
//    |x_m| <= 64, and 27 * 64 * 2^20 < 2^31.
// 4. Self-checks. The numbers 6, 90, 51678 and 55720396530 must be met exactly; for one set in every task, and for
//    every example printed, S is rebuilt as 256 points, tested for spannedness wing by wing, and V(S) is computed
//    again from the definition c'DI c; the two controls must give negative values.
//
// Build and run (g++ 13; any C++17 compiler with OpenMP):
//     g++ -O3 -march=native -fopenmp -o exhaust_forms_n2 exhaust_forms_n2.cpp
//     ./exhaust_forms_n2 forms_n2.json                 all four
//     ./exhaust_forms_n2 forms_n2.json md nb           only the ones named (md, nb, md_above, nb_above)
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <string>
#include <vector>
#include <omp.h>
typedef int64_t i64;
typedef uint64_t u64;
static const i64 EXPECTED = 55720396530LL;

static void die(const std::string& s) { printf("STOP: %s\n", s.c_str()); exit(1); }

// ---------------------------------------------------------------------------------------------- spanned sets
// a set of k wings is a 4^k-bit number: block n (of 4^(k-1) bits) is the part with last wing at n = 2 n0 + n1
static std::vector<u64> next_level(const std::vector<u64>& S, int bits) {
    std::map<std::pair<u64, u64>, std::vector<std::pair<u64, u64>>> by_sum;   // sum of two indicators = (xor, and)
    for (u64 a : S) for (u64 d : S) by_sum[{a ^ d, a & d}].push_back({a, d});
    std::vector<u64> out;
    for (auto& kv : by_sum)
        for (auto& ad : kv.second) for (auto& bc : kv.second)
            out.push_back(ad.first | bc.first << bits | bc.second << 2 * bits | ad.second << 3 * bits);
    std::sort(out.begin(), out.end());
    if (std::adjacent_find(out.begin(), out.end()) != out.end()) die("a set was built twice");
    return out;
}

static int mono(int name, int n) { return name == 0 ? 1 : name == 1 ? ((n >> 1) ? -1 : 1) : ((n & 1) ? -1 : 1); }

// ---------------------------------------------------------------------------------------------- the forms
struct Form { std::string name; i64 p, d, den; std::vector<i64> D; bool control; };

static size_t skip_to(const std::string& s, const std::string& key, size_t at) {
    size_t r = s.find("\"" + key + "\"", at);
    if (r == std::string::npos) die("key not found: " + key);
    return r + key.size() + 2;
}
static i64 next_int(const std::string& s, size_t& at) {
    while (at < s.size() && !(isdigit((unsigned char)s[at]) || s[at] == '-')) at++;
    char* e;
    i64 v = strtoll(s.c_str() + at, &e, 10);
    at = e - s.c_str();
    return v;
}
static Form read_form(const std::string& s, const std::string& name, size_t from, bool control) {
    Form F; F.name = name; F.control = control; F.D.resize(6561);
    size_t at = skip_to(s, name, from), q = skip_to(s, "q", at), e = skip_to(s, "den", at), m = skip_to(s, "DI", at);
    F.p = next_int(s, q); F.d = next_int(s, q); F.den = next_int(s, e);
    for (auto& v : F.D) v = next_int(s, m);
    return F;
}

// the index of a monomial of W_2 in forms_n2.json is 27 A1 + 9 B1 + 3 A2 + B2, each name 0 (none), 1, 2 (setting 0, 1)
static i64 from_definition(const std::vector<i64>& D, const u64 g[4], bool& spanned, int& size) {
    static thread_local int f[4][4][4][4];
    size = 0;
    for (int n4 = 0; n4 < 4; n4++) for (int t = 0; t < 64; t++) {
        int v = g[n4] >> t & 1;                                  // t = nA1 + 4 nB1 + 16 nA2
        f[t & 3][t >> 2 & 3][t >> 4][n4] = v; size += v;
    }
    spanned = true;
    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) for (int c = 0; c < 4; c++) {
        spanned &= f[0][a][b][c] + f[3][a][b][c] == f[1][a][b][c] + f[2][a][b][c];
        spanned &= f[a][0][b][c] + f[a][3][b][c] == f[a][1][b][c] + f[a][2][b][c];
        spanned &= f[a][b][0][c] + f[a][b][3][c] == f[a][b][1][c] + f[a][b][2][c];
        spanned &= f[a][b][c][0] + f[a][b][c][3] == f[a][b][c][1] + f[a][b][c][2];
    }
    i64 c[81], V = 0;
    for (int m = 0; m < 81; m++) {
        c[m] = 0;
        for (int p = 0; p < 256; p++) {
            int n1 = p >> 6, n2 = p >> 4 & 3, n3 = p >> 2 & 3, n4 = p & 3;
            c[m] += f[n1][n2][n3][n4] * mono(m / 27, n1) * mono(m / 9 % 3, n2) * mono(m / 3 % 3, n3) * mono(m % 3, n4);
        }
    }
    for (int i = 0; i < 81; i++) for (int j = 0; j < 81; j++) V += c[i] * D[81 * i + j] * c[j];
    return V;
}

// (2^20 w1 + w0).y ; the enumeration and the self-check both use this
static inline i64 dot(const int32_t* w0, const int32_t* w1, const int32_t* y) {
    int32_t t0 = 0, t1 = 0;
    for (int m = 0; m < 32; m++) { t0 += w0[m] * y[m]; t1 += w1[m] * y[m]; }
    return (i64)t1 * (1 << 20) + t0;
}

struct Result {
    i64 sets = 0, neg = 0, zero = 0, rechecked = 0, min = INT64_MAX, at_min = 0;
    u64 ex[4] = {0, 0, 0, 0};
    std::map<int, i64> sizes;                                    // |S| of the sets that attain the minimum
};

int main(int argc, char** argv) {
    std::ifstream in(argc > 1 ? argv[1] : "forms_n2.json", std::ios::binary);
    std::string s((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (s.empty()) die("cannot read the data file");
    size_t fo = skip_to(s, "forms", 0), co = s.rfind("\"controls\"");
    std::vector<Form> forms = {read_form(s, "md", fo, false), read_form(s, "nb", fo, false),
                               read_form(s, "md_above", co, true), read_form(s, "nb_above", co, true)};

    if (argc > 2) {
        std::vector<Form> keep;
        for (int i = 2; i < argc; i++) {
            size_t before = keep.size();
            for (auto& F : forms) if (F.name == argv[i]) keep.push_back(F);
            if (keep.size() == before) die(std::string("no form is called ") + argv[i]);
        }
        forms = keep;
    }

    std::vector<u64> S1, S2, S3;
    for (u64 m = 0; m < 16; m++) if ((m & 1) + (m >> 3 & 1) == (m >> 1 & 1) + (m >> 2 & 1)) S1.push_back(m);
    S2 = next_level(S1, 4);
    S3 = next_level(S2, 16);
    printf("spanned sets of 1, 2, 3 wings: %zu, %zu, %zu (must be 6, 90, 51678)\n", S1.size(), S2.size(), S3.size());
    if (S1.size() != 6 || S2.size() != 90 || S3.size() != 51678) die("wrong number of sets");
    const int N = (int)S3.size();
    std::vector<int32_t> Z(27 * (size_t)N);                      // z(g), index 9 A1 + 3 B1 + A2
    for (int g = 0; g < N; g++) for (int m = 0; m < 27; m++) {
        int v = 0;
        for (int t = 0; t < 64; t++) if (S3[g] >> t & 1) v += mono(m / 9, t & 3) * mono(m / 3 % 3, t >> 2 & 3) * mono(m % 3, t >> 4);
        Z[27 * (size_t)g + m] = v;
    }
    // Tasks: unordered pairs {g, g'} of S3 split by the sum of their first blocks (n_A2 = 0). Within a task the sum h
    // is fixed by the sums of blocks 1 and 2, because block 3 of h is block 1 + block 2 - block 0.
    std::vector<std::vector<int>> first(65536);
    for (int g = 0; g < N; g++) first[S3[g] & 65535].push_back(g);
    std::map<std::pair<u64, u64>, std::vector<std::pair<int, int>>> tmap;
    for (size_t a = 0; a < S2.size(); a++) for (size_t d = a; d < S2.size(); d++)
        tmap[{S2[a] ^ S2[d], S2[a] & S2[d]}].push_back({(int)S2[a], (int)S2[d]});
    std::vector<std::pair<i64, const std::vector<std::pair<int, int>>*>> tasks;
    for (auto& kv : tmap) {
        i64 n = 0;
        for (auto& ad : kv.second) {
            i64 na = first[ad.first].size(), nd = first[ad.second].size();
            n += ad.first == ad.second ? na * (na + 1) / 2 : na * nd;
        }
        tasks.push_back({n, &kv.second});
    }
    std::sort(tasks.begin(), tasks.end(), [](auto& a, auto& b) { return a.first > b.first; });

    const int NF = (int)forms.size();
    std::vector<std::vector<i64>> A(NF), LX(NF), LY(NF), QX(NF), QY(NF), M(NF);
    for (int k = 0; k < NF; k++) {
        const std::vector<i64>& D = forms[k].D;
        unsigned __int128 tot = 0;
        for (int i = 0; i < 81; i++) for (int j = 0; j < 81; j++) {
            if (D[81 * i + j] != D[81 * j + i]) die("DI is not symmetric");
            tot += (unsigned __int128)llabs(D[81 * i + j]);
        }
        if (tot * 64 * 65536 >= ((unsigned __int128)1 << 63)) die("overflow bound");
        auto B = [&](int s, int t, int i, int j) { return D[81 * (3 * i + s) + 3 * j + t]; };
        for (auto* v : {&A[k], &LX[k], &LY[k], &QX[k], &QY[k], &M[k]}) v->resize(729);
        for (int i = 0; i < 27; i++) for (int j = 0; j < 27; j++) {
            int e = 27 * i + j;
            A[k][e] = 4 * B(0, 0, i, j);
            LX[k][e] = 4 * (B(0, 1, i, j) + B(0, 2, i, j));
            LY[k][e] = 4 * (B(0, 1, i, j) - B(0, 2, i, j));
            QX[k][e] = B(1, 1, i, j) + B(2, 2, i, j) + B(1, 2, i, j) + B(1, 2, j, i);   // both symmetric
            QY[k][e] = B(1, 1, i, j) + B(2, 2, i, j) - B(1, 2, i, j) - B(1, 2, j, i);
            M[k][e] = 2 * (B(1, 1, i, j) - B(2, 2, i, j) - B(1, 2, i, j) + B(1, 2, j, i));
        }
    }

    // For every three-wing set g: QX z(g), QY z(g), M'z(g), and the numbers z(g)'QX z(g), z(g)'QY z(g). For x = z(a) - z(d),
    // x'Q x = z(a)'Q z(a) + z(d)'Q z(d) - 2 z(a)'Q z(d).
    struct Pre { i64 qx[27], qy[27], m[27], xx, yy; };
    std::vector<std::vector<Pre>> pre(NF, std::vector<Pre>(N));
#pragma omp parallel for
    for (int g = 0; g < N; g++) for (int k = 0; k < NF; k++) {
        const int32_t* z = &Z[27 * (size_t)g];
        Pre& R = pre[k][g];
        R.xx = R.yy = 0;
        for (int c = 0; c < 27; c++) {
            R.qx[c] = R.qy[c] = R.m[c] = 0;
            for (int i = 0; i < 27; i++) { R.qx[c] += z[i] * QX[k][27 * i + c]; R.qy[c] += z[i] * QY[k][27 * i + c]; R.m[c] += z[i] * M[k][27 * i + c]; }
            R.xx += R.qx[c] * z[c]; R.yy += R.qy[c] * z[c];
        }
    }

    std::vector<Result> res(NF);
    double t0 = omp_get_wtime();
#pragma omp parallel
    {
        std::vector<Result> loc(NF);
        std::vector<std::pair<u64, std::pair<int, int>>> P;
        std::vector<int32_t> X, W0, W1;                                     // rows of 32, the last five entries 0
        std::vector<i64> lx, ly, qx, qy;
        std::vector<int> mult;
#pragma omp for schedule(dynamic, 1)
        for (int ti = 0; ti < (int)tasks.size(); ti++) {
            P.clear(); P.reserve(tasks[ti].first);
            for (auto& ad : *tasks[ti].second) {
                auto &La = first[ad.first], &Ld = first[ad.second];
                for (size_t i = 0; i < La.size(); i++) for (size_t j = ad.first == ad.second ? i : 0; j < Ld.size(); j++) {
                    u64 a = S3[La[i]] >> 16 & 0xFFFFFFFFULL, d = S3[Ld[j]] >> 16 & 0xFFFFFFFFULL;
                    P.push_back({(a ^ d) | (a & d) << 32, {La[i], Ld[j]}});
                }
            }
            std::sort(P.begin(), P.end());
            bool recheck = true;
            for (size_t lo = 0, hi; lo < P.size(); lo = hi) {
                for (hi = lo + 1; hi < P.size() && P[hi].first == P[lo].first;) hi++;
                int n = (int)(hi - lo);
                X.assign(32 * (size_t)n, 0); W0.assign(32 * (size_t)n, 0); W1.assign(32 * (size_t)n, 0); mult.resize(n);
                lx.resize(n); ly.resize(n); qx.resize(n); qy.resize(n);
                i64 u[27], ordered = 0;
                const int32_t *a0 = &Z[27 * (size_t)P[lo].second.first], *d0 = &Z[27 * (size_t)P[lo].second.second];
                for (int m = 0; m < 27; m++) u[m] = a0[m] + d0[m];
                for (int i = 0; i < n; i++) {
                    auto gd = P[lo + i].second;
                    const int32_t *a = &Z[27 * (size_t)gd.first], *d = &Z[27 * (size_t)gd.second];
                    for (int m = 0; m < 27; m++) {
                        X[32 * (size_t)i + m] = a[m] - d[m];
                        if (abs(a[m] - d[m]) > 64) die("|x| > 64");
                    }
                    mult[i] = gd.first == gd.second ? 1 : 2;
                    ordered += mult[i];
                }
                for (int k = 0; k < NF; k++) {
                    Result& R = loc[k];
                    R.sets += ordered * ordered;
                    i64 c0 = 0, ux[27], uy[27];
                    for (int j = 0; j < 27; j++) {
                        i64 ua = 0; ux[j] = uy[j] = 0;
                        for (int i = 0; i < 27; i++) {
                            ua += u[i] * A[k][27 * i + j]; ux[j] += u[i] * LX[k][27 * i + j]; uy[j] += u[i] * LY[k][27 * i + j];
                        }
                        c0 += ua * u[j];
                    }
                    for (int i = 0; i < n; i++) {
                        const int32_t *x = &X[32 * (size_t)i], *za = &Z[27 * (size_t)P[lo + i].second.first];
                        const Pre &a = pre[k][P[lo + i].second.first], &d = pre[k][P[lo + i].second.second];
                        i64 l1 = 0, l2 = 0, cx = 0, cy = 0;
                        for (int c = 0; c < 27; c++) {
                            l1 += ux[c] * x[c]; l2 += uy[c] * x[c]; cx += d.qx[c] * za[c]; cy += d.qy[c] * za[c];
                            i64 w = a.m[c] - d.m[c], high = w >> 20;         // w = 2^20 high + low, 0 <= low < 2^20
                            if (high <= -(1 << 20) || high >= (1 << 20)) die("w does not fit");
                            W1[32 * (size_t)i + c] = (int32_t)high; W0[32 * (size_t)i + c] = (int32_t)(w - high * (1 << 20));
                        }
                        lx[i] = l1; ly[i] = l2; qx[i] = a.xx + d.xx - 2 * cx; qy[i] = a.yy + d.yy - 2 * cy;
                    }
                    for (int i = 0; i < n; i++) {
                        const int32_t *w0 = &W0[32 * (size_t)i], *w1 = &W1[32 * (size_t)i];
                        for (int j = 0; j < n; j++) {
                            i64 t = dot(w0, w1, &X[32 * (size_t)j]), q = c0 + qx[i] + qy[j], a = lx[i], b = ly[j];
                            i64 least = q + std::min(std::min(a + b + t, a - b - t), std::min(-a + b - t, -a - b + t));
                            if (least > R.min && least > 0) continue;       // none of the four is <= 0 or a new minimum
                            for (int sx = 0; sx < mult[i]; sx++) for (int sy = 0; sy < mult[j]; sy++) {
                                i64 v = q + (sx ? -lx[i] : lx[i]) + (sy ? -ly[j] : ly[j]) + (sx != sy ? -t : t);
                                if (v > R.min && v > 0) continue;
                                auto x2 = P[lo + i].second, y2 = P[lo + j].second;
                                u64 g[4] = {S3[sx ? x2.second : x2.first], S3[sy ? y2.second : y2.first],
                                            S3[sy ? y2.first : y2.second], S3[sx ? x2.first : x2.second]};
                                bool empty = !(g[0] | g[1] | g[2] | g[3]);
                                R.neg += v < 0; R.zero += v == 0;
                                if (empty || v > R.min) continue;           // the minimum is over the non-empty sets
                                int size = 0;
                                for (int b = 0; b < 4; b++) size += __builtin_popcountll(g[b]);
                                if (v < R.min) { R.min = v; R.at_min = 0; R.sizes.clear(); for (int b = 0; b < 4; b++) R.ex[b] = g[b]; }
                                R.at_min++; R.sizes[size]++;
                            }
                        }
                    }
                    if (recheck) {                                          // one set of this task, from the definition
                        int i = n / 2, j = n / 3; bool sp; int size;
                        auto x2 = P[lo + i].second, y2 = P[lo + j].second;
                        u64 g[4] = {S3[x2.first], S3[y2.first], S3[y2.second], S3[x2.second]};
                        i64 t = dot(&W0[32 * (size_t)i], &W1[32 * (size_t)i], &X[32 * (size_t)j]);
                        if (from_definition(forms[k].D, g, sp, size) != c0 + qx[i] + qy[j] + lx[i] + ly[j] + t || !sp)
                            die("a value or a set disagrees with the definition");
                        R.rechecked++;
                    }
                }
                if (n > 2 || hi == P.size()) recheck = false;               // prefer a group with several members
            }
        }
#pragma omp critical
        for (int k = 0; k < NF; k++) {
            Result &R = res[k], &L = loc[k];
            R.sets += L.sets; R.neg += L.neg; R.zero += L.zero; R.rechecked += L.rechecked;
            if (L.min < R.min) { R.min = L.min; R.at_min = 0; R.sizes.clear(); for (int b = 0; b < 4; b++) R.ex[b] = L.ex[b]; }
            if (L.min == R.min) { R.at_min += L.at_min; for (auto& kv : L.sizes) R.sizes[kv.first] += kv.second; }
        }
    }
    fprintf(stderr, "%d tasks, %d threads, %.0f s\n", (int)tasks.size(), omp_get_max_threads(), omp_get_wtime() - t0);

    bool all = true;
    for (int k = 0; k < NF; k++) {
        const Form& F = forms[k]; const Result& R = res[k];
        bool sp; int size;
        i64 again = from_definition(F.D, R.ex, sp, size), num = R.min, den = 65536 * F.den;
        i64 a = llabs(num), b = den;
        while (b) { i64 r = a % b; a = b; b = r; }
        printf("\n%s%s, q = %lld/%lld (CHSH 4q = %.9f)\n", F.control ? "CONTROL " : "form ", F.name.c_str(), (long long)F.p, (long long)F.d, 4.0 * F.p / F.d);
        printf("  spanned sets evaluated: %lld (must be %lld)\n", (long long)R.sets, (long long)EXPECTED);
        printf("  negative values: %lld ; zero values: %lld (the empty set gives one)\n", (long long)R.neg, (long long)R.zero);
        printf("  smallest K(1_S, 1_S) over the non-empty sets: %lld/%lld = %.6e, at %lld sets ; sizes |S|:", (long long)(num / a), (long long)(den / a), (double)num / den, (long long)R.at_min);
        for (auto& kv : R.sizes) printf(" %d (%lld)", kv.first, (long long)kv.second);
        printf("\n  one such set, blocks by the last wing: %016llx %016llx %016llx %016llx ; from the definition: %s\n", (unsigned long long)R.ex[0], (unsigned long long)R.ex[1], (unsigned long long)R.ex[2], (unsigned long long)R.ex[3], again == R.min && sp ? "same value, spanned" : "DISAGREES");
        printf("  sets recomputed from the definition: %lld, all equal\n", (long long)R.rechecked);
        bool ok = R.sets == EXPECTED && again == R.min && sp && R.rechecked >= (i64)tasks.size() && (F.control ? R.neg > 0 : R.neg == 0 && R.min > 0 && R.zero == 1);
        printf("  %s\n", ok ? (F.control ? "FAILS (iii') AS IT MUST" : "(iii') HOLDS ON EVERY SPANNED SET") : "NOT AS REQUIRED");
        all &= ok;
    }
    printf("\nALL AS REQUIRED: %s\n", all ? "True" : "False");
    return !all;
}
