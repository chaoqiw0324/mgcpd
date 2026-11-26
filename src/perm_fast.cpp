// Edge-accumulation permutation scan and sparse graph products for MGCPD.
//
// Port (2026-10-30) of a reference perm_fast.cpp, which was
// verified against the Python prototype and the frozen L3 permutation scan.
//
// For an observation order 'ord' (1-based permutation of 1..n), let
// pos[ord[k]] = k.  An edge (a, b, w) of graph s enters U_x(t) once
// t >= max(pos[a], pos[b]), so one pass over the edges gives the whole path:
//   r[t]   = sum of weights of edges whose later endpoint is at position t,
//   U_x(t) = 2 cumsum(r),
//   U_y(t) = W1 - 2 cumsum(deg[ord]) + U_x(t).
// On the grid t = n0..n1,
//   v_w = (n-t-1)/(n-2) (U_x - mu_x) + (t-1)/(n-2) (U_y - mu_y),
//   v_d = (U_x - U_y) - (mu_x - mu_y),
//   T_S(t) = v_w' Bw^{-1} v_w / g_w(t) + v_d' tW3^{-1} v_d / g_d(t),
// which is the L3 statistic T_S = v_S' Sigma_S^{-1} v_S (2S x 2S form) in its
// block-diagonalised form.  Bi and Di are the inverses of Bw and tW3.
#include <Rcpp.h>
#include <vector>
#include <algorithm>
using namespace Rcpp;

// The hot loops read and write through raw pointers (INTEGER()/REAL() of the
// Rcpp objects, and std::vector buffers allocated once); the floating-point
// operations and their order are those of the earlier element-wise version,
// so the results are bit-identical.  Edge indices are validated once, before
// the permutation loop.
// [[Rcpp::export]]
List mgcpd_perm_scan_cpp(List edge_i, List edge_j, List edge_w,
                         NumericMatrix deg, NumericVector W1,
                         NumericMatrix Bi, NumericMatrix Di,
                         int n0, int n1, IntegerMatrix orders, bool keep_paths) {
  const int n = deg.nrow(), S = deg.ncol(), B = orders.ncol(), Tn = n1 - n0 + 1;
  if (orders.nrow() != n) stop("orders must be an n x B integer matrix.");
  if (n0 < 1 || n1 > n || Tn < 1) stop("Invalid scan bounds.");
  if (edge_i.size() != S || edge_j.size() != S || edge_w.size() != S ||
      W1.size() != S || Bi.nrow() != S || Bi.ncol() != S ||
      Di.nrow() != S || Di.ncol() != S) {
    stop("Edge lists, degrees, W1, Bi and Di must describe the same S graphs.");
  }
  NumericVector maxima(B);
  NumericMatrix paths(keep_paths ? Tn : 0, keep_paths ? B : 0);
  std::vector<int> pos(n);
  std::vector<double> r(n), ux(n), uy(n), vw(S), vd(S);
  std::vector<double> gw(Tn), gd(Tn), cw(Tn), cy(Tn), mx(Tn), my(Tn);
  const double nn = n;
  for (int k = 0; k < Tn; ++k) {
    double t = n0 + k;
    gw[k] = 2.0 * t * (t - 1) * (nn - t) * (nn - t - 1) /
            (nn * (nn - 1) * (nn - 2) * (nn - 3));
    gd[k] = 4.0 * t * (nn - t) / (nn * (nn - 1));
    cw[k] = (nn - t - 1) / (nn - 2);
    cy[k] = (t - 1) / (nn - 2);
    mx[k] = t * (t - 1) / (nn * (nn - 1));
    my[k] = (nn - t) * (nn - t - 1) / (nn * (nn - 1));
  }
  // Keep the (possibly coerced) Rcpp vectors alive and take their data pointers.
  std::vector<IntegerVector> EI(S), EJ(S);
  std::vector<NumericVector> EW(S);
  std::vector<const int*> pi(S), pj(S);
  std::vector<const double*> pw(S);
  std::vector<int> ne(S);
  for (int s = 0; s < S; ++s) {
    EI[s] = edge_i[s]; EJ[s] = edge_j[s]; EW[s] = edge_w[s];
    if (EI[s].size() != EJ[s].size() || EI[s].size() != EW[s].size()) {
      stop("Edge list components must have equal length.");
    }
    pi[s] = INTEGER(EI[s]); pj[s] = INTEGER(EJ[s]); pw[s] = REAL(EW[s]);
    ne[s] = EI[s].size();
    for (int e = 0; e < ne[s]; ++e) {
      int a = pi[s][e] - 1, c = pj[s][e] - 1;
      if (a < 0 || a >= n || c < 0 || c >= n) stop("Edge indices must lie in 1..n.");
    }
  }
  const double* pdeg = REAL(deg);
  const int* pord = INTEGER(orders);
  double* pmax = REAL(maxima);
  double* ppath = keep_paths ? REAL(paths) : nullptr;
  std::vector<double> w1(W1.begin(), W1.end());
  std::vector<double> bi(Bi.begin(), Bi.end()), di(Di.begin(), Di.end());  // column-major S x S
  std::vector<double> Ux((size_t) S * Tn), Uy((size_t) S * Tn);           // [s * Tn + k]
  int* ppos = pos.data();
  double* pr = r.data();
  for (int b = 0; b < B; ++b) {
    const int* ob = pord + (size_t) b * n;
    for (int k = 0; k < n; ++k) {
      int o = ob[k] - 1;
      if (o < 0 || o >= n) stop("orders must contain the integers 1..n.");
      ppos[o] = k;
    }
    for (int s = 0; s < S; ++s) {
      std::fill(r.begin(), r.end(), 0.0);
      const int* ei = pi[s];
      const int* ej = pj[s];
      const double* ew = pw[s];
      const int m = ne[s];
      for (int e = 0; e < m; ++e) {
        int pa = ppos[ei[e] - 1], pb = ppos[ej[e] - 1];
        pr[pa > pb ? pa : pb] += ew[e];
      }
      const double* ds = pdeg + (size_t) s * n;
      const double w1s = w1[s];
      double cr = 0.0, cd = 0.0;
      for (int k = 0; k < n; ++k) {
        cr += pr[k];
        cd += ds[ob[k] - 1];
        ux[k] = 2.0 * cr;
        uy[k] = w1s - 2.0 * cd + ux[k];
      }
      double* uxs = Ux.data() + (size_t) s * Tn;
      double* uys = Uy.data() + (size_t) s * Tn;
      for (int k = 0; k < Tn; ++k) {
        uxs[k] = ux[n0 + k - 1];
        uys[k] = uy[n0 + k - 1];
      }
    }
    double best = R_NegInf;
    for (int k = 0; k < Tn; ++k) {
      for (int s = 0; s < S; ++s) {
        double ax = Ux[(size_t) s * Tn + k] - mx[k] * w1[s],
               ay = Uy[(size_t) s * Tn + k] - my[k] * w1[s];
        vw[s] = cw[k] * ax + cy[k] * ay;
        vd[s] = ax - ay;
      }
      double tw = 0.0, td = 0.0;
      for (int s = 0; s < S; ++s) {
        for (int u = 0; u < S; ++u) {
          tw += vw[s] * bi[s + (size_t) u * S] * vw[u];
          td += vd[s] * di[s + (size_t) u * S] * vd[u];
        }
      }
      double T = tw / gw[k] + td / gd[k];
      if (keep_paths) ppath[k + (size_t) b * Tn] = T;
      if (T > best) best = T;
    }
    pmax[b] = best;
  }
  return List::create(_["maxima"] = maxima, _["paths"] = paths);
}

// Product W %*% X of one symmetric weighted graph (upper-triangle edge list)
// with a dense n x m matrix.  Used for the matrix-free Lanczos iteration and
// for the spectral reference draws.  Raw-pointer loop; for each edge and
// column, out[a] is updated before out[b], as in the element-wise version.
// The index check stays inside the loop (a separate pass costs more).
// [[Rcpp::export]]
NumericMatrix mgcpd_edge_matvec_cpp(IntegerVector edge_i, IntegerVector edge_j,
                                    NumericVector edge_w, int n, NumericMatrix X) {
  const int m = X.ncol(), E = edge_i.size();
  if (X.nrow() != n) stop("X must have n rows.");
  if (edge_j.size() != E || edge_w.size() != E) stop("Edge list components must have equal length.");
  const int* ei = INTEGER(edge_i);
  const int* ej = INTEGER(edge_j);
  const double* ew = REAL(edge_w);
  NumericMatrix out(n, m);
  double* po = REAL(out);
  const double* px = REAL(X);
  if (m == 1) {
    for (int e = 0; e < E; ++e) {
      const int a = ei[e] - 1, b = ej[e] - 1;
      if (a < 0 || a >= n || b < 0 || b >= n) stop("Edge indices must lie in 1..n.");
      const double w = ew[e];
      po[a] += w * px[b];
      po[b] += w * px[a];
    }
  } else {
    for (int e = 0; e < E; ++e) {
      const int a = ei[e] - 1, b = ej[e] - 1;
      if (a < 0 || a >= n || b < 0 || b >= n) stop("Edge indices must lie in 1..n.");
      const double w = ew[e];
      for (int c = 0; c < m; ++c) {
        const size_t off = (size_t) c * n;
        po[a + off] += w * px[b + off];
        po[b + off] += w * px[a + off];
      }
    }
  }
  return out;
}
