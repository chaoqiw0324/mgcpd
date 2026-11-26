// Compiled draw loop of the spectral approximation (.mgcpd_spectral_maxima).
//
// Port (2026-11-11) of the reference implementation used for the paper's
// numerical results, spectral_fast4.cpp and
// spectral_fast3.cpp (called through v4lib.R::spec4_draws). The two reference
// loops differ only in the mixing step; here they are one function with the
// flag 'triangular'. The sequential-stopping option of the reference
// (Mobs, hstop) is not ported: every requested draw is made.
//
// One draw of the reference maximum max_t T_S(t) on the grid t = n0..n1 (Tn
// points), given the one-time set-up computed in R:
//   LG (q x q)  factor with LG LG' = Y'Y, Y = [Q, 2 dtil, H_1..H_S] (H_s only
//               when cross = TRUE, H_s = (I - QQ') zeta_s Q); lower triangular
//               when 'triangular' is TRUE (then only its lower triangle is read);
//   LB (S x S)  PSD square root of CB = <zeta_perp^s, zeta_perp^r>_F;
//   A (M x M x S), trA (S)  A_s = Q' zeta_s Q and its trace;
//   Bi, Di (S x S)          inverses of Bw and tW3.
// Per draw:
//   xi(t) = sqrt(n/(n-1)) (W(t) - (t/n) W(n)), W a q-variate standard Brownian
//           motion on the time scale t/n, lin(t) = LG xi(t);
//   a = lin[0..M), vd = lin[M..M+S), hx_s = lin[M+S+sM .. M+S+(s+1)M);
//   R(t) = g(t) B(f(t)/g(t)), B an S-variate standard Brownian motion,
//          f = t^2/{n(n-1)}, g = (n-t)^2/{n(n-1)};
//   vw_s = sqrt(2) (LB R)_s - c_n(t,t) trA_s + a' A_s a + 2 a' hx_s
//          (last term only when cross = TRUE);
//   T(t) = vw' Bi vw / g_w(t) + vd' Di vd / g_d(t).
// M = 0 is allowed (bulk term only).
//
// Random numbers: draw d (0-based) has its own xoshiro256++ generator, seeded
// by splitmix64 from (base, d), where the 64-bit 'base' is formed from two
// unif_rand() calls of R's generator at entry. Its deviates come from
// Boost.Random's normal_distribution (ziggurat, exact N(0, 1)) in this order:
// q (Tn + 1) increments of W, time-major (component index fastest), then S Tn
// increments of B, time-major. set.seed() therefore fixes the draws, which do
// not depend on the number of threads, and the first D draws do not depend on
// how many are requested. Draws are processed in blocks of BK = 8; blocks are
// shared among OpenMP threads when the package is compiled with OpenMP.
// [[Rcpp::depends(BH)]]
#include <Rcpp.h>
#include <boost/random/normal_distribution.hpp>
#include <vector>
#include <cmath>
#include <cstdint>
#include <limits>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

namespace {

inline uint64_t rotl64(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

inline uint64_t splitmix64(uint64_t &z) {
  uint64_t r = (z += 0x9E3779B97F4A7C15ULL);
  r = (r ^ (r >> 30)) * 0xBF58476D1CE4E5B9ULL;
  r = (r ^ (r >> 27)) * 0x94D049BB133111EBULL;
  return r ^ (r >> 31);
}

// 32 bits from R's uniform generator (exact for Mersenne-Twister, whose
// unif_rand() is k / 2^32).
inline uint64_t r_word32() {
  double u = std::floor(unif_rand() * 4294967296.0);
  if (u < 0) u = 0;
  if (u > 4294967295.0) u = 4294967295.0;
  return static_cast<uint64_t>(u);
}

struct Xoshiro256pp {                                    // UniformRandomBitGenerator for Boost.Random
  typedef uint64_t result_type;
  uint64_t s[4];
  static constexpr result_type min() { return 0; }
  static constexpr result_type max() { return ~static_cast<uint64_t>(0); }
  void seed(uint64_t base, uint64_t d) {
    uint64_t z = base ^ (0xD1B54A32D192ED03ULL * (d + 1));
    s[0] = splitmix64(z); s[1] = splitmix64(z); s[2] = splitmix64(z); s[3] = splitmix64(z);
    if ((s[0] | s[1] | s[2] | s[3]) == 0) s[0] = 0x9E3779B97F4A7C15ULL;
  }
  inline result_type operator()() {
    const uint64_t r = rotl64(s[0] + s[3], 23) + s[0];
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl64(s[3], 45);
    return r;
  }
};

}  // namespace

// [[Rcpp::export]]
NumericVector mgcpd_spectral_draws_cpp(int D, NumericMatrix LG, NumericMatrix LB, NumericVector A,
                                       NumericVector trA, NumericMatrix Bi, NumericMatrix Di, int M,
                                       bool cross, NumericVector sd_inc, NumericVector tn, double sc_br,
                                       NumericVector ct, NumericVector sd_b, NumericVector gg,
                                       NumericVector gw, NumericVector gd, bool triangular,
                                       int nthreads) {
  const int q = LG.nrow(), S = LB.nrow(), Tn = tn.size();
  if (D < 0 || M < 0 || S < 1 || Tn < 1) stop("Invalid dimensions.");
  if (LG.ncol() != q || LB.ncol() != S || q != M + S + (cross ? S * M : 0))
    stop("LG/LB do not match M, S and cross.");
  if (A.size() != static_cast<R_xlen_t>(M) * M * S || trA.size() != S)
    stop("A must be M x M x S and trA of length S.");
  if (Bi.nrow() != S || Bi.ncol() != S || Di.nrow() != S || Di.ncol() != S)
    stop("Bi and Di must be S x S.");
  if (sd_inc.size() != Tn + 1 || ct.size() != Tn || sd_b.size() != Tn || gg.size() != Tn ||
      gw.size() != Tn || gd.size() != Tn) stop("Grid vectors have inconsistent lengths.");
  if (nthreads < 1) nthreads = 1;
  const uint64_t base = (r_word32() << 32) | r_word32();
  // plain copies so that the parallel region does not touch R objects
  const std::vector<double> lg(LG.begin(), LG.end()), lb(LB.begin(), LB.end()), pa(A.begin(), A.end()),
      bi(Bi.begin(), Bi.end()), di(Di.begin(), Di.end()), trv(trA.begin(), trA.end()),
      sdi(sd_inc.begin(), sd_inc.end()), tnv(tn.begin(), tn.end()), ctv(ct.begin(), ct.end()),
      sdb(sd_b.begin(), sd_b.end()), ggv(gg.begin(), gg.end()), gwv(gw.begin(), gw.end()),
      gdv(gd.begin(), gd.end());
  std::vector<double> outv(D, std::numeric_limits<double>::quiet_NaN());
  const double sqrt2 = std::sqrt(2.0);
  constexpr int BK = 8;
  const int nblk = (D + BK - 1) / BK;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    const size_t qT = static_cast<size_t>(q) * Tn, sT = static_cast<size_t>(S) * Tn;
    std::vector<double> W(qT * BK, 0.0), Wend(static_cast<size_t>(q) * BK, 0.0), Z(sT * BK, 0.0), w(q);
    std::vector<double> Bt(static_cast<size_t>(q) * BK), lin(static_cast<size_t>(q) * BK),
        r(static_cast<size_t>(S) * BK), Rb(static_cast<size_t>(S) * BK), vw(static_cast<size_t>(S) * BK);
    double mx[BK], acc[BK], v[BK], quad[BK], tq[BK], cc[BK], t1[BK], t2[BK], tw[BK], td[BK];
    Xoshiro256pp eng;
    boost::random::normal_distribution<double> nd(0.0, 1.0);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
    for (int blk = 0; blk < nblk; ++blk) {
      const int d0 = blk * BK, nb = std::min(BK, D - d0);
      for (int b = 0; b < nb; ++b) {
        eng.seed(base, static_cast<uint64_t>(d0 + b)); nd.reset();
        std::fill(w.begin(), w.end(), 0.0);
        for (int j = 0; j <= Tn; ++j) {
          const double sj = sdi[j];
          for (int k = 0; k < q; ++k) {
            w[k] = w[k] + nd(eng) * sj;
            if (j < Tn) W[(static_cast<size_t>(j) * q + k) * BK + b] = w[k];
          }
        }
        for (int k = 0; k < q; ++k) Wend[static_cast<size_t>(k) * BK + b] = w[k];
        for (int j = 0; j < Tn; ++j)
          for (int s = 0; s < S; ++s) Z[(static_cast<size_t>(j) * S + s) * BK + b] = nd(eng) * sdb[j];
      }
      std::fill(r.begin(), r.end(), 0.0);
      for (int j = 0; j < Tn; ++j) {
        const double *Wj = &W[static_cast<size_t>(j) * q * BK], *Zj = &Z[static_cast<size_t>(j) * S * BK];
        const double tj = tnv[j], gj = ggv[j], cj = ctv[j];
        for (int k = 0; k < q; ++k)
          for (int b = 0; b < BK; ++b) Bt[k * BK + b] = sc_br * (Wj[k * BK + b] - Wend[k * BK + b] * tj);
        std::fill(lin.begin(), lin.end(), 0.0);
        for (int k = 0; k < q; ++k)
          for (int p = (triangular ? k : 0); p < q; ++p) {   // lower-triangular factor: rows p >= k only
            const double c = lg[p + static_cast<size_t>(q) * k];
            for (int b = 0; b < BK; ++b) lin[p * BK + b] += Bt[k * BK + b] * c;
          }
        for (int s = 0; s < S; ++s)
          for (int b = 0; b < BK; ++b) {
            r[s * BK + b] = r[s * BK + b] + Zj[s * BK + b];
            Rb[s * BK + b] = r[s * BK + b] * gj;
          }
        const double *a = lin.data(), *vd = lin.data() + static_cast<size_t>(M) * BK;
        for (int s = 0; s < S; ++s) {
          for (int b = 0; b < BK; ++b) acc[b] = 0.0;
          for (int u = 0; u < S; ++u) {
            const double c = lb[s + static_cast<size_t>(S) * u];
            for (int b = 0; b < BK; ++b) acc[b] += Rb[u * BK + b] * c;
          }
          for (int b = 0; b < BK; ++b) v[b] = sqrt2 * acc[b] - cj * trv[s];
          const double *As = pa.data() + static_cast<size_t>(M) * M * s;
          for (int b = 0; b < BK; ++b) quad[b] = 0.0;
          for (int nn = 0; nn < M; ++nn) {
            for (int b = 0; b < BK; ++b) tq[b] = 0.0;
            for (int mm = 0; mm < M; ++mm) {
              const double c = As[mm + static_cast<size_t>(M) * nn];
              for (int b = 0; b < BK; ++b) tq[b] += a[mm * BK + b] * c;
            }
            for (int b = 0; b < BK; ++b) quad[b] += tq[b] * a[nn * BK + b];
          }
          for (int b = 0; b < BK; ++b) v[b] += quad[b];
          if (cross) {
            const double *hx = lin.data() + (static_cast<size_t>(M) + S + static_cast<size_t>(s) * M) * BK;
            for (int b = 0; b < BK; ++b) cc[b] = 0.0;
            for (int jj = 0; jj < M; ++jj)
              for (int b = 0; b < BK; ++b) cc[b] += a[jj * BK + b] * hx[jj * BK + b];
            for (int b = 0; b < BK; ++b) v[b] += 2.0 * cc[b];
          }
          for (int b = 0; b < BK; ++b) vw[s * BK + b] = v[b];
        }
        for (int b = 0; b < BK; ++b) { tw[b] = 0.0; td[b] = 0.0; }
        for (int nn = 0; nn < S; ++nn) {
          for (int b = 0; b < BK; ++b) { t1[b] = 0.0; t2[b] = 0.0; }
          for (int s = 0; s < S; ++s) {
            const double c1 = bi[s + static_cast<size_t>(S) * nn], c2 = di[s + static_cast<size_t>(S) * nn];
            for (int b = 0; b < BK; ++b) { t1[b] += vw[s * BK + b] * c1; t2[b] += vd[s * BK + b] * c2; }
          }
          for (int b = 0; b < BK; ++b) { tw[b] += t1[b] * vw[nn * BK + b]; td[b] += t2[b] * vd[nn * BK + b]; }
        }
        const double gwj = gwv[j], gdj = gdv[j];
        for (int b = 0; b < BK; ++b) {
          const double T = tw[b] / gwj + td[b] / gdj;
          if (j == 0) mx[b] = T;
          else if (!std::isnan(mx[b]) && (std::isnan(T) || T > mx[b])) mx[b] = T;
        }
      }
      for (int b = 0; b < nb; ++b) outv[d0 + b] = mx[b];
    }
  }
  return NumericVector(outv.begin(), outv.end());
}

// The first 'count' normal deviates of draw 'draw' (0-based), from the same
// generator and seeding as mgcpd_spectral_draws_cpp (two unif_rand() calls at
// entry). Used by the tests to recompute a draw in R.
// [[Rcpp::export]]
NumericVector mgcpd_spectral_normals_cpp(int count, int draw) {
  if (count < 0 || draw < 0) stop("count and draw must be nonnegative.");
  const uint64_t base = (r_word32() << 32) | r_word32();
  Xoshiro256pp eng;
  eng.seed(base, static_cast<uint64_t>(draw));
  boost::random::normal_distribution<double> nd(0.0, 1.0);
  NumericVector out(count);
  for (int i = 0; i < count; ++i) out[i] = nd(eng);
  return out;
}

// 1 when the package was compiled with OpenMP, 0 otherwise.
// [[Rcpp::export]]
int mgcpd_openmp_cpp() {
#ifdef _OPENMP
  return 1;
#else
  return 0;
#endif
}
