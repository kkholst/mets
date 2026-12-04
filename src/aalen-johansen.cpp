// aalen-johansen.cpp
// Aalen-Johansen estimator for multistate models: estimate at all transition times,
// clustered influence functions of P(0,t) and of the expected time in state, and a (quadratic)
// reference implementation of the covariance at every transition time.
// Exported to R via Rcpp attributes (run Rcpp::compileAttributes()).
#include <Rcpp.h>
#include <algorithm>
#include <numeric>
#include <vector>
using namespace Rcpp;

// ---- shared preparation: event times, risk sets, increments, forward q ----
struct Prep {
  int n, S, SS, m;
  std::vector<double> ut, Y, N, dA, qarr;       // Y: m x S, N/dA: m x S x S (row-major), qarr: (m+1) x S
  std::vector<int> ks, ke, evk;
  std::vector<std::vector<int> > evrows;
};

static Prep build(const IntegerVector& from, const IntegerVector& to,
                  const NumericVector& tstart, const NumericVector& tstop,
                  const IntegerVector& status, int S, const NumericVector& q0) {
  Prep p; p.n = tstop.size(); p.S = S; p.SS = S * S;
  const int n = p.n, SS = p.SS;
  for (int i = 0; i < n; ++i)
    if (status[i] == 1 && from[i] != to[i]) p.ut.push_back(tstop[i]);
  std::sort(p.ut.begin(), p.ut.end());
  p.ut.erase(std::unique(p.ut.begin(), p.ut.end()), p.ut.end());
  p.m = p.ut.size();
  const int m = p.m;
  if (m == 0) stop("no transitions observed");
  p.ks.assign(n, 0); p.ke.assign(n, 0); p.evk.assign(n, -1);
  p.Y.assign((size_t)m * S, 0.0); p.N.assign((size_t)m * SS, 0.0);
  p.evrows.assign(m, std::vector<int>());
  for (int i = 0; i < n; ++i) {
    p.ks[i] = std::upper_bound(p.ut.begin(), p.ut.end(), tstart[i]) - p.ut.begin();
    p.ke[i] = (int)(std::upper_bound(p.ut.begin(), p.ut.end(), tstop[i]) - p.ut.begin()) - 1;
    if (p.ks[i] <= p.ke[i]) {                     // sign / difference-array counting
      p.Y[(size_t)p.ks[i] * S + from[i]] += 1;
      if (p.ke[i] + 1 < m) p.Y[(size_t)(p.ke[i] + 1) * S + from[i]] -= 1;
    }
    if (status[i] == 1 && from[i] != to[i]) {
      int k = std::lower_bound(p.ut.begin(), p.ut.end(), tstop[i]) - p.ut.begin();
      p.N[(size_t)k * SS + from[i] * S + to[i]] += 1;
      p.evrows[k].push_back(i);
      p.evk[i] = k;
    }
  }
  for (int k = 1; k < m; ++k)
    for (int a = 0; a < S; ++a) p.Y[(size_t)k * S + a] += p.Y[(size_t)(k - 1) * S + a];
  p.dA.assign((size_t)m * SS, 0.0);
  p.qarr.assign((size_t)(m + 1) * S, 0.0);
  for (int a = 0; a < S; ++a) p.qarr[a] = q0[a];
  for (int k = 0; k < m; ++k) {
    for (int a = 0; a < S; ++a) {
      double y = p.Y[(size_t)k * S + a];
      if (y > 0)
        for (int b = 0; b < S; ++b)
          if (b != a) {
            double v = p.N[(size_t)k * SS + a * S + b] / y;
            p.dA[(size_t)k * SS + a * S + b] = v;
            p.dA[(size_t)k * SS + a * S + a] -= v;
          }
    }
    for (int b = 0; b < S; ++b) {
      double s = p.qarr[(size_t)k * S + b];
      for (int a = 0; a < S; ++a) s += p.qarr[(size_t)k * S + a] * p.dA[(size_t)k * SS + a * S + b];
      p.qarr[(size_t)(k + 1) * S + b] = s;
    }
  }
  return p;
}

// ---- estimate at all transition times, linear in n (no covariance) ----
// [[Rcpp::export]]
List aj_est_cpp(IntegerVector from, IntegerVector to, NumericVector tstart, NumericVector tstop,
                IntegerVector status, int S, NumericVector q0) {
  Prep p = build(from, to, tstart, tstop, status, S, q0);
  const int m = p.m, SS = p.SS;
  NumericMatrix pstate(m, S), nrisk(m, S);
  NumericVector nev(SS * m);
  nev.attr("dim") = IntegerVector::create(S, S, m);
  for (int k = 0; k < m; ++k) {
    for (int a = 0; a < S; ++a) {
      pstate(k, a) = p.qarr[(size_t)(k + 1) * S + a];
      nrisk(k, a) = p.Y[(size_t)k * S + a];
      for (int b = 0; b < S; ++b) nev[(size_t)k * SS + b * S + a] = p.N[(size_t)k * SS + a * S + b];
    }
  }
  return List::create(_["time"] = wrap(p.ut), _["pstate"] = pstate, _["nrisk"] = nrisk,
                      _["nevent"] = nev);
}

// ---- reference: covariance of q(u) at EVERY transition time by forward propagation of
// cluster influences. Cost O(C * m * S^2): quadratic in n. Used as a check. ----
// [[Rcpp::export]]
NumericVector aj_cov_all_cpp(IntegerVector cl, IntegerVector from, IntegerVector to,
                             NumericVector tstart, NumericVector tstop, IntegerVector status,
                             int S, int C, NumericVector q0) {
  Prep p = build(from, to, tstart, tstop, status, S, q0);
  const int n = p.n, m = p.m, SS = p.SS;
  NumericVector Var(SS * m);
  Var.attr("dim") = IntegerVector::create(S, S, m);
  std::vector<int> ord(n); std::iota(ord.begin(), ord.end(), 0);
  std::sort(ord.begin(), ord.end(), [&](int x, int y) { return p.ks[x] < p.ks[y]; });
  std::vector<int> active; int ptr = 0;
  std::vector<double> eta((size_t)C * S, 0.0), tmp(S);
  for (int k = 0; k < m; ++k) {
    const double* dA = &p.dA[(size_t)k * SS];
    const double* qold = &p.qarr[(size_t)k * S];
    while (ptr < n && p.ks[ord[ptr]] <= k) { int r = ord[ptr++]; if (p.ks[r] <= p.ke[r]) active.push_back(r); }
    for (int c = 0; c < C; ++c) {
      double* e = &eta[(size_t)c * S];
      for (int b = 0; b < S; ++b) { double s = e[b]; for (int a = 0; a < S; ++a) s += e[a] * dA[a * S + b]; tmp[b] = s; }
      for (int b = 0; b < S; ++b) e[b] = tmp[b];
    }
    for (int r : active) {
      int a = from[r]; double y = p.Y[(size_t)k * S + a];
      if (y > 0) { double f = qold[a] / y; double* e = &eta[(size_t)cl[r] * S];
                   for (int b = 0; b < S; ++b) e[b] -= f * dA[a * S + b]; }
    }
    for (int r : p.evrows[k]) {
      int a = from[r], b = to[r]; double f = qold[a] / p.Y[(size_t)k * S + a];
      double* e = &eta[(size_t)cl[r] * S]; e[b] += f; e[a] -= f;
    }
    for (int c = 0; c < C; ++c) {
      const double* e = &eta[(size_t)c * S];
      for (int i = 0; i < S; ++i) for (int j = i; j < S; ++j) Var[(size_t)k * SS + j * S + i] += e[i] * e[j];
    }
    for (int i = 0; i < S; ++i) for (int j = i + 1; j < S; ++j)
      Var[(size_t)k * SS + i * S + j] = Var[(size_t)k * SS + j * S + i];
    active.erase(std::remove_if(active.begin(), active.end(), [&](int r) { return p.ke[r] == k; }), active.end());
  }
  return Var;
}

// ---- per-cluster influence functions of P(0,tau) and of the expected time in state
// theta(tau) = int_0^tau P(0,t) dt, for each tau in 'taus'. Backward recursion:
//   M_k = P(u_k,tau):  M_K = I,  M_k = (I + dA_{k+1}) M_{k+1}
//   L_k = L(u_k,tau):  L_K = (tau-u_K) I,  L_k = (u_{k+1}-u_k) I + (I + dA_{k+1}) L_{k+1}
// weight of an i->j residual at u_k:  q_i(u_k-) (W_k[j,l] - W_k[i,l]) / Y_i(u_k)
// A row contributes the weight at its own event and minus the cumulated weight*dA over its
// at-risk interval (prefix sums). Cost per tau: O(n S + m S^3), linear in n. ----
// [[Rcpp::export]]
List aj_ifl_cpp(IntegerVector cl, IntegerVector from, IntegerVector to,
                NumericVector tstart, NumericVector tstop, IntegerVector status,
                int S, int C, NumericVector q0, NumericVector taus) {
  Prep p = build(from, to, tstart, tstop, status, S, q0);
  const int n = p.n, m = p.m, SS = p.SS, T = taus.size();
  NumericMatrix pest(T, S), rest(T, S);
  NumericVector IP((size_t)C * S * T), IR((size_t)C * S * T);
  IP.attr("dim") = IntegerVector::create(C, S, T);
  IR.attr("dim") = IntegerVector::create(C, S, T);
  for (int t = 0; t < T; ++t) {
    const double tau = taus[t];
    const int K = std::upper_bound(p.ut.begin(), p.ut.end(), tau) - p.ut.begin();
    if (K == 0) {
      for (int l = 0; l < S; ++l) { pest(t, l) = q0[l]; rest(t, l) = q0[l] * tau; }
      continue;
    }
    for (int l = 0; l < S; ++l) pest(t, l) = p.qarr[(size_t)K * S + l];
    std::vector<double> th(S, 0.0); double prev = 0.0;
    for (int k = 0; k < K; ++k) {
      for (int l = 0; l < S; ++l) th[l] += p.qarr[(size_t)k * S + l] * (p.ut[k] - prev);
      prev = p.ut[k];
    }
    for (int l = 0; l < S; ++l) rest(t, l) = th[l] + p.qarr[(size_t)K * S + l] * (tau - prev);

    std::vector<double> Mp((size_t)K * SS, 0.0), Ml((size_t)K * SS, 0.0);
    for (int a = 0; a < S; ++a) { Mp[(size_t)(K - 1) * SS + a * S + a] = 1.0;
                                  Ml[(size_t)(K - 1) * SS + a * S + a] = tau - p.ut[K - 1]; }
    for (int k = K - 2; k >= 0; --k) {
      const double gap = p.ut[k + 1] - p.ut[k];
      const double* dn = &p.dA[(size_t)(k + 1) * SS];
      const double* Pn = &Mp[(size_t)(k + 1) * SS]; const double* Ln = &Ml[(size_t)(k + 1) * SS];
      double* Pk = &Mp[(size_t)k * SS]; double* Lk = &Ml[(size_t)k * SS];
      for (int i = 0; i < S; ++i)
        for (int j = 0; j < S; ++j) {
          double sp = Pn[i * S + j], sl = Ln[i * S + j];
          for (int a = 0; a < S; ++a) { sp += dn[i * S + a] * Pn[a * S + j]; sl += dn[i * S + a] * Ln[a * S + j]; }
          Pk[i * S + j] = sp; Lk[i * S + j] = sl + (i == j ? gap : 0.0);
        }
    }
    std::vector<double> CumP((size_t)(K + 1) * SS, 0.0), CumL((size_t)(K + 1) * SS, 0.0);
    for (int k = 0; k < K; ++k)
      for (int i = 0; i < S; ++i) {
        const double y = p.Y[(size_t)k * S + i];
        for (int l = 0; l < S; ++l) {
          double cP = 0.0, cL = 0.0;
          if (y > 0) {
            const double w = p.qarr[(size_t)k * S + i] / y;
            for (int j = 0; j < S; ++j) if (j != i) {
              const double d = p.dA[(size_t)k * SS + i * S + j];
              if (d != 0.0) {
                cP += w * (Mp[(size_t)k * SS + j * S + l] - Mp[(size_t)k * SS + i * S + l]) * d;
                cL += w * (Ml[(size_t)k * SS + j * S + l] - Ml[(size_t)k * SS + i * S + l]) * d;
              }
            }
          }
          CumP[(size_t)(k + 1) * SS + i * S + l] = CumP[(size_t)k * SS + i * S + l] + cP;
          CumL[(size_t)(k + 1) * SS + i * S + l] = CumL[(size_t)k * SS + i * S + l] + cL;
        }
      }
    for (int r = 0; r < n; ++r) {
      const int c = cl[r], i = from[r], kend = std::min(p.ke[r], K - 1);
      if (p.ks[r] <= kend)                                     // at-risk part
        for (int l = 0; l < S; ++l) {
          const size_t ix = (size_t)c + (size_t)C * (l + (size_t)S * t);
          IP[ix] -= CumP[(size_t)(kend + 1) * SS + i * S + l] - CumP[(size_t)p.ks[r] * SS + i * S + l];
          IR[ix] -= CumL[(size_t)(kend + 1) * SS + i * S + l] - CumL[(size_t)p.ks[r] * SS + i * S + l];
        }
      const int k = p.evk[r];
      if (k >= 0 && k < K) {                                   // event part
        const double w = p.qarr[(size_t)k * S + i] / p.Y[(size_t)k * S + i];
        const int j = to[r];
        for (int l = 0; l < S; ++l) {
          const size_t ix = (size_t)c + (size_t)C * (l + (size_t)S * t);
          IP[ix] += w * (Mp[(size_t)k * SS + j * S + l] - Mp[(size_t)k * SS + i * S + l]);
          IR[ix] += w * (Ml[(size_t)k * SS + j * S + l] - Ml[(size_t)k * SS + i * S + l]);
        }
      }
    }
  }
  return List::create(_["P"] = pest, _["T"] = rest, _["IP"] = IP, _["IR"] = IR);
}
