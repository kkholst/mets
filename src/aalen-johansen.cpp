// aalen-johansen.cpp
//
// Aalen-Johansen estimator for multistate models, with clustered (robust) influence functions.
//
// WHAT IS COMPUTED
//   * q(t)      = Q(0) * prod_{u <= t} (I + dA(u))      state occupation probabilities
//   * theta(t)  = int_0^t q(s) ds                        expected time spent in each state
//   * xi_c      = influence function of every cluster c on q(t) and on theta(t);
//                 the robust covariance is  sum_c  xi_c' xi_c.
//
// THE DATA (counting-process form, one row per subject interval)
//   A row says: "during (tstart, tstop] the subject was in state `from`; at tstop either a
//   transition from -> to happened (status = 1) or the subject was censored (status = 0)."
//
// CONVENTIONS
//   * States, clusters and times are 0-based indices (R converts before calling).
//   * S = number of states, m = number of distinct transition times, n = number of rows,
//     C = number of clusters, k = index of a transition time u_k.
//   * Stacks of S x S matrices are stored in flat vectors, row-major:
//         entry (i, j) of the k-th matrix  ->  v[k*S*S + i*S + j]       (see idx_mat)
//     Stacks of vectors of length S:
//         entry a of the k-th vector       ->  v[k*S + a]               (see idx_vec)
//   * dA_k is the Nelson-Aalen matrix at u_k: dA[a,b] = (#a->b at u_k) / (#at risk in a at u_k)
//     for a != b, and each diagonal entry is minus the sum of its row. So (I + dA_k) is a
//     transition matrix, and P(u_{k-1}, u_k) = I + dA_k.

#include <Rcpp.h>
#include <algorithm>
#include <numeric>
#include <vector>
using namespace Rcpp;


// ====================================================================================
// Index helpers
// ====================================================================================

// k-th S x S matrix in a stack, entry (i, j)
inline size_t idx_mat(int k, int i, int j, int S) { return (size_t)k * S * S + (size_t)i * S + j; }
// k-th vector (length S) in a stack, entry a
inline size_t idx_vec(int k, int a, int S) { return (size_t)k * S + a; }
// influence arrays have dimension C x S x T (cluster, state, target time)
inline size_t idx_infl(int cluster, int state, int t, int C, int S) {
  return (size_t)cluster + (size_t)C * (state + (size_t)S * t);
}


// ====================================================================================
// Everything the estimator needs, computed once from the data
// ====================================================================================

struct Multistate {
  int n_rows, n_states, n_times;

  std::vector<double> time;        // u_0 < u_1 < ... : the distinct transition times
  std::vector<double> at_risk;     // m x S    Y[k,a]  number at risk in state a just before u_k
  std::vector<double> n_events;    // m x S x S    number of a -> b transitions at u_k
  std::vector<double> increment;   // m x S x S    Nelson-Aalen matrix dA_k
  std::vector<double> state_prob;  // (m+1) x S    row k = q(u_k-), the distribution just before
                                   //              the k-th jump; row k+1 = q(u_k) right after it

  // for every data row:
  std::vector<int> first_time;     // first transition-time index after the row's entry (tstart)
  std::vector<int> last_time;      // last transition-time index inside the row's interval
                                   // (the row is at risk at times first_time .. last_time)
  std::vector<int> event_time;     // transition-time index of the row's own event, or -1
  std::vector<std::vector<int> > rows_with_event;   // rows_with_event[k] = rows with an event at u_k
};

// ---- step 1: the distinct times at which some transition is observed ----
static std::vector<double> distinct_transition_times(const IntegerVector& from, const IntegerVector& to,
                                                     const NumericVector& tstop, const IntegerVector& status) {
  std::vector<double> times;
  for (int r = 0; r < tstop.size(); ++r)
    if (status[r] == 1 && from[r] != to[r]) times.push_back(tstop[r]);
  std::sort(times.begin(), times.end());
  times.erase(std::unique(times.begin(), times.end()), times.end());
  return times;
}

// ---- step 2: risk-set sizes and event counts, in one pass over the rows ----
// "Sign trick": a row at risk at times first_time..last_time adds +1 to the count at first_time
// and -1 just after last_time; a running sum over k then gives the number at risk at every time.
static void count_risk_sets_and_events(Multistate& ms, const IntegerVector& from, const IntegerVector& to,
                                       const NumericVector& tstart, const NumericVector& tstop,
                                       const IntegerVector& status) {
  const int S = ms.n_states, m = ms.n_times;
  std::vector<double>& u = ms.time;
  ms.first_time.assign(ms.n_rows, 0);
  ms.last_time.assign(ms.n_rows, 0);
  ms.event_time.assign(ms.n_rows, -1);
  ms.at_risk.assign((size_t)m * S, 0.0);
  ms.n_events.assign((size_t)m * S * S, 0.0);
  ms.rows_with_event.assign(m, std::vector<int>());

  for (int r = 0; r < ms.n_rows; ++r) {
    ms.first_time[r] = std::upper_bound(u.begin(), u.end(), tstart[r]) - u.begin();          // first u > tstart
    ms.last_time[r]  = (int)(std::upper_bound(u.begin(), u.end(), tstop[r]) - u.begin()) - 1;  // last u <= tstop
    if (ms.first_time[r] <= ms.last_time[r]) {
      ms.at_risk[idx_vec(ms.first_time[r], from[r], S)] += 1;
      if (ms.last_time[r] + 1 < m) ms.at_risk[idx_vec(ms.last_time[r] + 1, from[r], S)] -= 1;
    }
    if (status[r] == 1 && from[r] != to[r]) {
      const int k = std::lower_bound(u.begin(), u.end(), tstop[r]) - u.begin();              // index of tstop
      ms.n_events[idx_mat(k, from[r], to[r], S)] += 1;
      ms.rows_with_event[k].push_back(r);
      ms.event_time[r] = k;
    }
  }
  for (int k = 1; k < m; ++k)                                                                // running sum
    for (int a = 0; a < S; ++a) ms.at_risk[idx_vec(k, a, S)] += ms.at_risk[idx_vec(k - 1, a, S)];
}

// ---- step 3: Nelson-Aalen increments dA_k ----
static void nelson_aalen_increments(Multistate& ms) {
  const int S = ms.n_states;
  ms.increment.assign((size_t)ms.n_times * S * S, 0.0);
  for (int k = 0; k < ms.n_times; ++k)
    for (int a = 0; a < S; ++a) {
      const double y = ms.at_risk[idx_vec(k, a, S)];
      if (y <= 0) continue;                                    // nobody in state a: no information
      for (int b = 0; b < S; ++b) {
        if (b == a) continue;
        const double rate = ms.n_events[idx_mat(k, a, b, S)] / y;
        ms.increment[idx_mat(k, a, b, S)] = rate;
        ms.increment[idx_mat(k, a, a, S)] -= rate;             // each row of dA sums to zero
      }
    }
}

// ---- step 4: forward recursion q(u_k) = q(u_k-) (I + dA_k) ----
static void forward_state_probabilities(Multistate& ms, const NumericVector& q0) {
  const int S = ms.n_states;
  ms.state_prob.assign((size_t)(ms.n_times + 1) * S, 0.0);
  for (int a = 0; a < S; ++a) ms.state_prob[idx_vec(0, a, S)] = q0[a];
  for (int k = 0; k < ms.n_times; ++k)
    for (int b = 0; b < S; ++b) {
      double q_b = ms.state_prob[idx_vec(k, b, S)];                       // stay-in-b part (the "I")
      for (int a = 0; a < S; ++a)
        q_b += ms.state_prob[idx_vec(k, a, S)] * ms.increment[idx_mat(k, a, b, S)];
      ms.state_prob[idx_vec(k + 1, b, S)] = q_b;
    }
}

static Multistate prepare(const IntegerVector& from, const IntegerVector& to,
                          const NumericVector& tstart, const NumericVector& tstop,
                          const IntegerVector& status, int S, const NumericVector& q0) {
  Multistate ms;
  ms.n_rows = tstop.size();
  ms.n_states = S;
  ms.time = distinct_transition_times(from, to, tstop, status);
  ms.n_times = ms.time.size();
  if (ms.n_times == 0) stop("no transitions observed");
  count_risk_sets_and_events(ms, from, to, tstart, tstop, status);
  nelson_aalen_increments(ms);
  forward_state_probabilities(ms, q0);
  return ms;
}


// ====================================================================================
// Exported function 1: the estimate at every transition time (linear in n)
// ====================================================================================

// Returns, for each transition time: P(0,u) for all states ("pstate"), the number at risk
// ("nrisk") and the number of transitions ("nevent", an S x S x m array, from x to x time).
// [[Rcpp::export]]
List aj_est_cpp(IntegerVector from, IntegerVector to, NumericVector tstart, NumericVector tstop,
                IntegerVector status, int S, NumericVector q0) {
  Multistate ms = prepare(from, to, tstart, tstop, status, S, q0);
  const int m = ms.n_times;

  NumericMatrix pstate(m, S), nrisk(m, S);
  NumericVector nevent((size_t)S * S * m);
  nevent.attr("dim") = IntegerVector::create(S, S, m);
  for (int k = 0; k < m; ++k)
    for (int a = 0; a < S; ++a) {
      pstate(k, a) = ms.state_prob[idx_vec(k + 1, a, S)];
      nrisk(k, a)  = ms.at_risk[idx_vec(k, a, S)];
      for (int b = 0; b < S; ++b)                          // R array element (a, b, k), column-major
        nevent[(size_t)k * S * S + (size_t)b * S + a] = ms.n_events[idx_mat(k, a, b, S)];
    }
  return List::create(_["time"] = wrap(ms.time), _["pstate"] = pstate, _["nrisk"] = nrisk,
                      _["nevent"] = nevent);
}


// ====================================================================================
// Exported function 2: reference covariance at EVERY transition time (quadratic in n)
// ====================================================================================
//
// Idea: keep, for every cluster c, the vector  eta_c(u) = influence of c on q(u), and move it
// forward through time:
//     eta_c(u) = eta_c(u-) (I + dA(u))           (the past is carried forward like q itself)
//              + [ q(u-) times the new residual of cluster c at u ]
// where the new residual comes from the cluster's rows:
//     a row at risk in state a:            - (q_a / Y_a) * dA[a, ]       (it "could have" jumped)
//     a row with an event a -> b at u:     + (q_a / Y_a) * (e_b - e_a)   (it did jump)
// The covariance of q(u) is the sum over clusters of eta_c' eta_c.
// Every cluster is touched at every transition time, so the cost is O(C * m * S^2).
// [[Rcpp::export]]
NumericVector aj_cov_all_cpp(IntegerVector cl, IntegerVector from, IntegerVector to,
                             NumericVector tstart, NumericVector tstop, IntegerVector status,
                             int S, int C, NumericVector q0) {
  Multistate ms = prepare(from, to, tstart, tstop, status, S, q0);
  const int m = ms.n_times;

  NumericVector covariance((size_t)S * S * m);
  covariance.attr("dim") = IntegerVector::create(S, S, m);

  // rows sorted by the time they enter the risk set, so we can activate them as time moves on
  std::vector<int> rows_by_entry(ms.n_rows);
  std::iota(rows_by_entry.begin(), rows_by_entry.end(), 0);
  std::sort(rows_by_entry.begin(), rows_by_entry.end(),
            [&](int x, int y) { return ms.first_time[x] < ms.first_time[y]; });
  std::vector<int> active_rows;           // rows currently at risk
  int next_entry = 0;

  std::vector<double> eta((size_t)C * S, 0.0);        // eta[c*S + b]: influence of cluster c on q_b
  std::vector<double> eta_new(S);

  for (int k = 0; k < m; ++k) {
    const double* dA = &ms.increment[idx_mat(k, 0, 0, S)];
    const double* q_before = &ms.state_prob[idx_vec(k, 0, S)];          // q(u_k-)

    // rows that enter the risk set at u_k
    while (next_entry < ms.n_rows && ms.first_time[rows_by_entry[next_entry]] <= k) {
      const int r = rows_by_entry[next_entry++];
      if (ms.first_time[r] <= ms.last_time[r]) active_rows.push_back(r);
    }

    // (1) carry every cluster's influence through the transition matrix:  eta <- eta (I + dA)
    for (int c = 0; c < C; ++c) {
      double* e = &eta[(size_t)c * S];
      for (int b = 0; b < S; ++b) {
        double v = e[b];
        for (int a = 0; a < S; ++a) v += e[a] * dA[a * S + b];
        eta_new[b] = v;
      }
      for (int b = 0; b < S; ++b) e[b] = eta_new[b];
    }

    // (2) at-risk part of the residual:  - (q_a / Y_a) * dA[a, ]
    for (int r : active_rows) {
      const int a = from[r];
      const double y = ms.at_risk[idx_vec(k, a, S)];
      if (y <= 0) continue;
      const double w = q_before[a] / y;
      double* e = &eta[(size_t)cl[r] * S];
      for (int b = 0; b < S; ++b) e[b] -= w * dA[a * S + b];
    }

    // (3) event part of the residual:  + (q_a / Y_a) * (e_b - e_a)
    for (int r : ms.rows_with_event[k]) {
      const int a = from[r], b = to[r];
      const double w = q_before[a] / ms.at_risk[idx_vec(k, a, S)];
      double* e = &eta[(size_t)cl[r] * S];
      e[b] += w;
      e[a] -= w;
    }

    // (4) covariance at u_k: sum over clusters of eta' eta (symmetric)
    for (int c = 0; c < C; ++c) {
      const double* e = &eta[(size_t)c * S];
      for (int i = 0; i < S; ++i)
        for (int j = i; j < S; ++j) covariance[(size_t)k * S * S + (size_t)j * S + i] += e[i] * e[j];
    }
    for (int i = 0; i < S; ++i)
      for (int j = i + 1; j < S; ++j)
        covariance[(size_t)k * S * S + (size_t)i * S + j] = covariance[(size_t)k * S * S + (size_t)j * S + i];

    // (5) rows whose last at-risk time is u_k leave the active list
    active_rows.erase(std::remove_if(active_rows.begin(), active_rows.end(),
                                     [&](int r) { return ms.last_time[r] == k; }),
                      active_rows.end());
  }
  return covariance;
}


// ====================================================================================
// Exported function 3: influence functions at chosen times (linear in n)
// ====================================================================================
//
// For a target time tau, the influence of cluster c on  q_l(tau)  (probability of state l) is
//
//     xi_c,l = sum over the cluster's rows of
//                [ w_{i->j}(u_event) ]                       if the row ends with an i -> j event
//              - sum over the transition times u_k at which the row is at risk in state i of
//                [ sum_{j != i} w_{i->j}(u_k) * dA_ij(u_k) ]
//
// with the weight of an i -> j residual at u_k
//
//     w_{i->j}(u_k) = q_i(u_k-) * ( W[j,l] - W[i,l] ) / Y_i(u_k)
//
// where W = P(u_k, tau) is the probability of ending in l at tau after being in j (or i) at u_k.
// For the expected time in state, W is replaced by L(u_k, tau) = int_{u_k}^{tau} P(u_k, t) dt.
//
// Both W-matrices are built BACKWARD from tau (the structs below). The "at risk" sum over a
// row's interval is a difference of two prefix sums (CumulatedRisk), so each row costs O(S).

// P(u_k, tau) and L(u_k, tau) for all transition times u_k <= tau
struct FutureMatrices {
  std::vector<double> P;   // K x S x S    probability of being in l at tau, starting in j just after u_k
  std::vector<double> L;   // K x S x S    expected time in l during (u_k, tau], starting in j after u_k
};

// Prefix sums of the at-risk term: Cum[k, i, l] = sum_{k' < k} sum_{j != i} w_{i->j}(u_k') dA_ij(u_k')
struct CumulatedRisk {
  std::vector<double> P;   // (K+1) x S x S    for the probabilities
  std::vector<double> L;   // (K+1) x S x S    for the expected time in state
};

// number of transition times u_k <= tau
static int times_up_to(const Multistate& ms, double tau) {
  return std::upper_bound(ms.time.begin(), ms.time.end(), tau) - ms.time.begin();
}

// expected time in each state up to tau = area under the step function q(.)
//   = sum_k q(u_k-) (u_k - u_{k-1})  +  q(u_{K-1}) (tau - u_{K-1})
static std::vector<double> expected_time_in_state(const Multistate& ms, int K, double tau) {
  const int S = ms.n_states;
  std::vector<double> stay(S, 0.0);
  double previous_time = 0.0;
  for (int k = 0; k < K; ++k) {
    for (int l = 0; l < S; ++l) stay[l] += ms.state_prob[idx_vec(k, l, S)] * (ms.time[k] - previous_time);
    previous_time = ms.time[k];
  }
  for (int l = 0; l < S; ++l) stay[l] += ms.state_prob[idx_vec(K, l, S)] * (tau - previous_time);
  return stay;
}

// Backward recursion, for the K transition times u_0 .. u_{K-1} <= tau:
//   P_{K-1} = I                      P_k = (I + dA_{k+1}) P_{k+1}
//   L_{K-1} = (tau - u_{K-1}) I      L_k = (u_{k+1} - u_k) I + (I + dA_{k+1}) L_{k+1}
// (nothing happens between the last transition and tau; between two transitions the process
//  stays put, which contributes the "gap" times the identity to L.)
static FutureMatrices backward_matrices(const Multistate& ms, int K, double tau) {
  const int S = ms.n_states;
  FutureMatrices fm;
  fm.P.assign((size_t)K * S * S, 0.0);
  fm.L.assign((size_t)K * S * S, 0.0);
  for (int a = 0; a < S; ++a) {
    fm.P[idx_mat(K - 1, a, a, S)] = 1.0;
    fm.L[idx_mat(K - 1, a, a, S)] = tau - ms.time[K - 1];
  }
  for (int k = K - 2; k >= 0; --k) {
    const double gap = ms.time[k + 1] - ms.time[k];
    for (int i = 0; i < S; ++i)
      for (int j = 0; j < S; ++j) {
        double p = fm.P[idx_mat(k + 1, i, j, S)];                    // the "I" in (I + dA)
        double l = fm.L[idx_mat(k + 1, i, j, S)];
        for (int a = 0; a < S; ++a) {                                // the "dA" part
          const double d = ms.increment[idx_mat(k + 1, i, a, S)];
          p += d * fm.P[idx_mat(k + 1, a, j, S)];
          l += d * fm.L[idx_mat(k + 1, a, j, S)];
        }
        fm.P[idx_mat(k, i, j, S)] = p;
        fm.L[idx_mat(k, i, j, S)] = l + (i == j ? gap : 0.0);
      }
  }
  return fm;
}

// weight of an i -> j residual at u_k for target state l, using the matrix W (= P or L) at u_k
static inline double residual_weight(const Multistate& ms, const std::vector<double>& W,
                                     int k, int i, int j, int l) {
  const int S = ms.n_states;
  return ms.state_prob[idx_vec(k, i, S)] * (W[idx_mat(k, j, l, S)] - W[idx_mat(k, i, l, S)])
         / ms.at_risk[idx_vec(k, i, S)];
}

// prefix sums over transition times of  sum_{j != i} weight * dA_ij  (the at-risk term of one subject)
static CumulatedRisk cumulate_at_risk_terms(const Multistate& ms, int K, const FutureMatrices& fm) {
  const int S = ms.n_states;
  CumulatedRisk cum;
  cum.P.assign((size_t)(K + 1) * S * S, 0.0);
  cum.L.assign((size_t)(K + 1) * S * S, 0.0);
  for (int k = 0; k < K; ++k)
    for (int i = 0; i < S; ++i) {
      const bool anyone_at_risk = ms.at_risk[idx_vec(k, i, S)] > 0;
      for (int l = 0; l < S; ++l) {
        double term_P = 0.0, term_L = 0.0;
        if (anyone_at_risk)
          for (int j = 0; j < S; ++j) {
            const double d = ms.increment[idx_mat(k, i, j, S)];
            if (j == i || d == 0.0) continue;
            term_P += residual_weight(ms, fm.P, k, i, j, l) * d;
            term_L += residual_weight(ms, fm.L, k, i, j, l) * d;
          }
        cum.P[idx_mat(k + 1, i, l, S)] = cum.P[idx_mat(k, i, l, S)] + term_P;
        cum.L[idx_mat(k + 1, i, l, S)] = cum.L[idx_mat(k, i, l, S)] + term_L;
      }
    }
  return cum;
}

// one pass over the rows: add each row's event term and at-risk term to its cluster's influence
static void add_row_contributions(const Multistate& ms, const IntegerVector& cl, const IntegerVector& from,
                                  const IntegerVector& to, int K, int t, int C,
                                  const FutureMatrices& fm, const CumulatedRisk& cum,
                                  NumericVector& influence_prob, NumericVector& influence_stay) {
  const int S = ms.n_states;
  for (int r = 0; r < ms.n_rows; ++r) {
    const int c = cl[r], i = from[r];
    const int last = std::min(ms.last_time[r], K - 1);       // only transition times <= tau count

    // at-risk part: minus the prefix-sum difference over the row's at-risk interval
    if (ms.first_time[r] <= last)
      for (int l = 0; l < S; ++l) {
        const size_t ix = idx_infl(c, l, t, C, S);
        influence_prob[ix] -= cum.P[idx_mat(last + 1, i, l, S)] - cum.P[idx_mat(ms.first_time[r], i, l, S)];
        influence_stay[ix] -= cum.L[idx_mat(last + 1, i, l, S)] - cum.L[idx_mat(ms.first_time[r], i, l, S)];
      }

    // event part: the weight at the row's own transition i -> j
    const int k = ms.event_time[r];
    if (k >= 0 && k < K)
      for (int l = 0; l < S; ++l) {
        const size_t ix = idx_infl(c, l, t, C, S);
        influence_prob[ix] += residual_weight(ms, fm.P, k, i, to[r], l);
        influence_stay[ix] += residual_weight(ms, fm.L, k, i, to[r], l);
      }
  }
}

// Returns for each target time in `taus`:
//   P   (T x S): estimated P(0,tau);         T  (T x S): estimated expected time in each state
//   IP, IR (C x S x T): influence functions of the probabilities and of the expected times.
// [[Rcpp::export]]
List aj_ifl_cpp(IntegerVector cl, IntegerVector from, IntegerVector to,
                NumericVector tstart, NumericVector tstop, IntegerVector status,
                int S, int C, NumericVector q0, NumericVector taus) {
  Multistate ms = prepare(from, to, tstart, tstop, status, S, q0);
  const int T = taus.size();

  NumericMatrix prob(T, S), stay(T, S);
  NumericVector influence_prob((size_t)C * S * T), influence_stay((size_t)C * S * T);
  influence_prob.attr("dim") = IntegerVector::create(C, S, T);
  influence_stay.attr("dim") = IntegerVector::create(C, S, T);

  for (int t = 0; t < T; ++t) {
    const double tau = taus[t];
    const int K = times_up_to(ms, tau);

    if (K == 0) {                                  // tau before the first transition: nothing has happened
      for (int l = 0; l < S; ++l) { prob(t, l) = q0[l]; stay(t, l) = q0[l] * tau; }
      continue;                                    // influence stays 0 (Q(0) is treated as known)
    }

    for (int l = 0; l < S; ++l) prob(t, l) = ms.state_prob[idx_vec(K, l, S)];
    const std::vector<double> time_in_state = expected_time_in_state(ms, K, tau);
    for (int l = 0; l < S; ++l) stay(t, l) = time_in_state[l];

    const FutureMatrices fm = backward_matrices(ms, K, tau);
    const CumulatedRisk cum = cumulate_at_risk_terms(ms, K, fm);
    add_row_contributions(ms, cl, from, to, K, t, C, fm, cum, influence_prob, influence_stay);
  }
  return List::create(_["P"] = prob, _["T"] = stay, _["IP"] = influence_prob, _["IR"] = influence_stay);
}


// ====================================================================================
// Exported function 4: covariance at EVERY transition time, linear in n + m
// ====================================================================================
//
// Let Phi_k = prod_{k' <= k} (I + dA_k'). Unrolling the recursion of aj_cov_all_cpp gives
//
//     eta_c(u_k) = Z_c(k) Phi_k,        Z_c(k) = sum_{k' <= k} residual_c(u_k') Phi_k'^{-1}
//
// so nothing has to be carried forward cluster by cluster. With the prefix sums (one row per state)
//
//     H[a, ](k) = sum_{k' <= k} (q_a / Y_a) dA[a, ] Phi_k'^{-1}
//
// we can write   Z_c(k) = B_c - sum_a n_ca(k) H[a, ](k),   where n_ca = number of rows of cluster c
// currently at risk in state a, and B_c only changes when a row of c enters, leaves or has an event.
// Hence
//
//     Cov(u_k) = Phi' ( sum_c B_c'B_c  -  G'H  -  H'G  +  H' N H ) Phi
//
// with  G[a, ] = sum_c n_ca B_c  and  N[a,b] = sum_c n_ca n_cb, all updated in O(S^2) per change.
// Total cost O((n + m) S^3), plus O(C S^2) for every restart.
//
// EXPECTED TIME IN STATE. The influence on theta(t) is  xi_c(t) = int_0^t eta_c(s) ds. With
// Psi(t) = int Phi(s) ds, summation by parts gives
//
//     xi_c(t) = Z_c(t) Psi(t) - W_c(t),     W_c(t) = sum_{u <= t} residual_c(u) Phi(u)^{-1} Psi(u)
//
// W_c has the same structure as Z_c, so we simply stack them, x_c = (Z_c, W_c), a row of length
// D = 2S, and run the same updates. Then  (eta_c, xi_c) = x_c T  with
//
//     T = [ Phi  Psi ]
//         [  0   -I  ]
//
// and T' (sum_c x_c'x_c) T holds Cov(q), Cov(theta) and Cov(q, theta) at once.
//
// RESTART: if (I + dA_k) is singular (a state empties), or Phi^{-1} becomes larger than
// `max_inverse` (loss of precision), we compute eta_c for all clusters once and start a new
// product at u_k, i.e. Phi is P(s, .) from the latest restart time s.

typedef std::vector<double> Mat;          // S x S, row-major

static Mat identity_matrix(int S) {
  Mat I((size_t)S * S, 0.0);
  for (int a = 0; a < S; ++a) I[a * S + a] = 1.0;
  return I;
}

static Mat multiply(const Mat& A, const Mat& B, int S) {
  Mat C((size_t)S * S, 0.0);
  for (int i = 0; i < S; ++i)
    for (int a = 0; a < S; ++a) {
      const double v = A[i * S + a];
      if (v == 0.0) continue;
      for (int j = 0; j < S; ++j) C[i * S + j] += v * B[a * S + j];
    }
  return C;
}

static Mat transpose(const Mat& A, int S) {
  Mat T((size_t)S * S);
  for (int i = 0; i < S; ++i)
    for (int j = 0; j < S; ++j) T[j * S + i] = A[i * S + j];
  return T;
}

// Gauss-Jordan with partial pivoting; returns false if A is (numerically) singular
static bool invert(Mat A, Mat& inverse, int S) {
  inverse = identity_matrix(S);
  for (int col = 0; col < S; ++col) {
    int pivot = col;
    for (int r = col + 1; r < S; ++r)
      if (std::fabs(A[r * S + col]) > std::fabs(A[pivot * S + col])) pivot = r;
    if (std::fabs(A[pivot * S + col]) < 1e-10) return false;
    for (int j = 0; j < S; ++j) {
      std::swap(A[col * S + j], A[pivot * S + j]);
      std::swap(inverse[col * S + j], inverse[pivot * S + j]);
    }
    const double d = A[col * S + col];
    for (int j = 0; j < S; ++j) { A[col * S + j] /= d; inverse[col * S + j] /= d; }
    for (int r = 0; r < S; ++r) {
      const double f = A[r * S + col];
      if (r == col || f == 0.0) continue;
      for (int j = 0; j < S; ++j) {
        A[r * S + j] -= f * A[col * S + j];
        inverse[r * S + j] -= f * inverse[col * S + j];
      }
    }
  }
  return true;
}

// The cluster quantities B_c (length D), n_ca (length S) and the three sums built from them
struct ClusterSums {
  int S, D, C;
  std::vector<double> B, n;   // C x D  and  C x S
  Mat BB, G, N;               // D x D: sum_c B_c'B_c;  S x D: G[a, ] = sum_c n_ca B_c;  S x S: sum_c n_ca n_cb

  ClusterSums(int S_, int D_, int C_)
    : S(S_), D(D_), C(C_), B((size_t)C_ * D_, 0.0), n((size_t)C_ * S_, 0.0),
      BB((size_t)D_ * D_, 0.0), G((size_t)S_ * D_, 0.0), N((size_t)S_ * S_, 0.0) {}

  void add_to_B(int c, const double* d) {                     // B_c <- B_c + d
    double* b = &B[(size_t)c * D];
    const double* nc = &n[(size_t)c * S];
    for (int i = 0; i < D; ++i)
      for (int j = 0; j < D; ++j) BB[i * D + j] += d[i] * b[j] + b[i] * d[j] + d[i] * d[j];
    for (int a = 0; a < S; ++a)
      if (nc[a] != 0.0)
        for (int j = 0; j < D; ++j) G[a * D + j] += nc[a] * d[j];
    for (int j = 0; j < D; ++j) b[j] += d[j];
  }

  void add_to_n(int c, int a, double s) {                     // n_ca <- n_ca + s
    const double* b = &B[(size_t)c * D];
    double* nc = &n[(size_t)c * S];
    for (int j = 0; j < D; ++j) G[a * D + j] += s * b[j];
    for (int j = 0; j < S; ++j) { N[a * S + j] += s * nc[j]; N[j * S + a] += s * nc[j]; }
    N[a * S + a] += s * s;
    nc[a] += s;
  }
};

// Returns at every transition time (m x S matrices): "stay" (expected time in each state up to u_k)
// and the variances "var_prob" (of q), "var_stay" (of the expected time) and "var_cross"
// (covariance between q_l and the expected time in l). With full = true it also returns the full
// S x S x m arrays "cov" (Cov q), "cov_stay" (Cov of the expected times), "cov_prob_stay"
// (rows: q, columns: stay); with full = false these are empty. Also "restarts".
// [[Rcpp::export]]
List aj_cov_lin_cpp(IntegerVector cl, IntegerVector from, IntegerVector to,
                    NumericVector tstart, NumericVector tstop, IntegerVector status,
                    int S, int C, NumericVector q0, double max_inverse = 100.0, bool full = true) {
  Multistate ms = prepare(from, to, tstart, tstop, status, S, q0);
  const int m = ms.n_times;
  const int D = 2 * S;                        // x_c = (Z_c, W_c)

  NumericVector cov_prob, cov_stay, cov_cross;               // only filled when full
  if (full) {
    cov_prob = NumericVector((size_t)S * S * m); cov_stay = NumericVector((size_t)S * S * m);
    cov_cross = NumericVector((size_t)S * S * m);
    cov_prob.attr("dim")  = IntegerVector::create(S, S, m);
    cov_stay.attr("dim")  = IntegerVector::create(S, S, m);
    cov_cross.attr("dim") = IntegerVector::create(S, S, m);
  }
  NumericMatrix stay(m, S), var_prob(m, S), var_stay(m, S), var_cross(m, S);

  std::vector<int> rows_by_entry;
  for (int r = 0; r < ms.n_rows; ++r)
    if (ms.first_time[r] <= ms.last_time[r]) rows_by_entry.push_back(r);
  std::sort(rows_by_entry.begin(), rows_by_entry.end(),
            [&](int x, int y) { return ms.first_time[x] < ms.first_time[y]; });
  std::vector<std::vector<int> > rows_leaving(m);
  for (int r : rows_by_entry) rows_leaving[ms.last_time[r]].push_back(r);

  ClusterSums cs(S, D, C);
  Mat Phi = identity_matrix(S), Phi_inv = identity_matrix(S);
  Mat Psi((size_t)S * S, 0.0);                // int Phi(s) ds since the latest restart
  Mat H((size_t)S * D, 0.0);                  // prefix sums of the at-risk term, for Z and W
  std::vector<double> d(D), v(S), theta(S);
  for (int l = 0; l < S; ++l) theta[l] = q0[l] * ms.time[0];
  size_t next_entry = 0;
  int restarts = 0;

  // d = w * (v, v Psi)  for a row vector v = residual * Phi^{-1}
  auto stack = [&](double w) {
    for (int j = 0; j < S; ++j) {
      double p = 0.0;
      for (int a = 0; a < S; ++a) p += v[a] * Psi[a * S + j];
      d[j] = w * v[j];
      d[S + j] = w * p;
    }
  };

  for (int k = 0; k < m; ++k) {
    const double* dA = &ms.increment[idx_mat(k, 0, 0, S)];
    const double* q_before = &ms.state_prob[idx_vec(k, 0, S)];

    // (0) integrate up to u_k: nothing changes on [u_{k-1}, u_k)
    if (k > 0) {
      const double gap = ms.time[k] - ms.time[k - 1];
      for (int i = 0; i < S * S; ++i) Psi[i] += gap * Phi[i];
      for (int l = 0; l < S; ++l) theta[l] += gap * q_before[l];
    }

    // (1) Phi_k = Phi_{k-1} (I + dA_k) and its inverse
    Mat step = identity_matrix(S);
    for (int i = 0; i < S * S; ++i) step[i] += dA[i];
    Mat step_inv, new_inv;
    bool ok = invert(step, step_inv, S);
    if (ok) {
      new_inv = multiply(step_inv, Phi_inv, S);
      for (double x : new_inv) if (std::fabs(x) > max_inverse) ok = false;
    }
    if (ok) {
      Phi = multiply(Phi, step, S);
      Phi_inv = new_inv;
    } else {                  // restart: Z_c <- eta_c(u_{k-1}) (I + dA_k),  W_c <- -xi_c(u_k)
      ++restarts;
      const Mat carry = multiply(Phi, step, S);
      std::fill(cs.BB.begin(), cs.BB.end(), 0.0);
      std::fill(cs.G.begin(), cs.G.end(), 0.0);
      std::vector<double> x(D);
      for (int c = 0; c < C; ++c) {
        double* b = &cs.B[(size_t)c * D];
        const double* nc = &cs.n[(size_t)c * S];
        for (int j = 0; j < D; ++j) x[j] = b[j];
        for (int a = 0; a < S; ++a)
          if (nc[a] != 0.0)
            for (int j = 0; j < D; ++j) x[j] -= nc[a] * H[a * D + j];
        for (int j = 0; j < S; ++j) {
          double z = 0.0, xi = -x[S + j];
          for (int a = 0; a < S; ++a) { z += x[a] * carry[a * S + j]; xi += x[a] * Psi[a * S + j]; }
          b[j] = z;
          b[S + j] = -xi;
        }
        for (int i = 0; i < D; ++i)
          for (int j = 0; j < D; ++j) cs.BB[i * D + j] += b[i] * b[j];
        for (int a = 0; a < S; ++a)
          if (nc[a] != 0.0)
            for (int j = 0; j < D; ++j) cs.G[a * D + j] += nc[a] * b[j];
      }
      std::fill(H.begin(), H.end(), 0.0);
      std::fill(Psi.begin(), Psi.end(), 0.0);
      Phi = identity_matrix(S);
      Phi_inv = identity_matrix(S);
    }

    // (2) rows entering at u_k: B_c <- B_c + H[a, ](k-1), so that x_c is unchanged
    while (next_entry < rows_by_entry.size() && ms.first_time[rows_by_entry[next_entry]] <= k) {
      const int r = rows_by_entry[next_entry++];
      cs.add_to_B(cl[r], &H[(size_t)from[r] * D]);
      cs.add_to_n(cl[r], from[r], 1.0);
    }

    // (3) at-risk part of the residual goes into the prefix sums H
    for (int a = 0; a < S; ++a) {
      const double y = ms.at_risk[idx_vec(k, a, S)];
      if (y <= 0) continue;
      for (int j = 0; j < S; ++j) {
        v[j] = 0.0;
        for (int b = 0; b < S; ++b) v[j] += dA[a * S + b] * Phi_inv[b * S + j];
      }
      stack(q_before[a] / y);
      for (int j = 0; j < D; ++j) H[a * D + j] += d[j];
    }

    // (4) event part of the residual:  + (q_a / Y_a) (e_b - e_a) Phi_k^{-1}
    for (int r : ms.rows_with_event[k]) {
      const int a = from[r], b = to[r];
      for (int j = 0; j < S; ++j) v[j] = Phi_inv[b * S + j] - Phi_inv[a * S + j];
      stack(q_before[a] / ms.at_risk[idx_vec(k, a, S)]);
      cs.add_to_B(cl[r], d.data());
    }

    // (5) covariances at u_k:  V = T' M T
    Mat GtH((size_t)D * D, 0.0), NH((size_t)S * D, 0.0), M = cs.BB;
    for (int a = 0; a < S; ++a)
      for (int b = 0; b < S; ++b)
        for (int j = 0; j < D; ++j) NH[a * D + j] += cs.N[a * S + b] * H[b * D + j];
    for (int a = 0; a < S; ++a)
      for (int i = 0; i < D; ++i)
        for (int j = 0; j < D; ++j) {
          GtH[i * D + j] += cs.G[a * D + i] * H[a * D + j];
          M[i * D + j] += H[a * D + i] * NH[a * D + j];
        }
    for (int i = 0; i < D; ++i)
      for (int j = 0; j < D; ++j) M[i * D + j] -= GtH[i * D + j] + GtH[j * D + i];
    Mat T((size_t)D * D, 0.0);
    for (int i = 0; i < S; ++i) {
      for (int j = 0; j < S; ++j) { T[i * D + j] = Phi[i * S + j]; T[i * D + S + j] = Psi[i * S + j]; }
      T[(S + i) * D + S + i] = -1.0;
    }
    const Mat V = multiply(transpose(T, D), multiply(M, T, D), D);
    for (int i = 0; i < S; ++i) {
      stay(k, i) = theta[i];
      var_prob(k, i)  = V[i * D + i];
      var_stay(k, i)  = V[(S + i) * D + S + i];
      var_cross(k, i) = V[i * D + S + i];
      if (full)
        for (int j = 0; j < S; ++j) {
          const size_t ix = (size_t)k * S * S + (size_t)j * S + i;          // R column-major
          cov_prob[ix]  = 0.5 * (V[i * D + j] + V[j * D + i]);
          cov_stay[ix]  = 0.5 * (V[(S + i) * D + S + j] + V[(S + j) * D + S + i]);
          cov_cross[ix] = V[i * D + S + j];
        }
    }

    // (6) rows leaving after u_k: B_c <- B_c - H[a, ](k)
    for (int r : rows_leaving[k]) {
      for (int j = 0; j < D; ++j) d[j] = -H[(size_t)from[r] * D + j];
      cs.add_to_B(cl[r], d.data());
      cs.add_to_n(cl[r], from[r], -1.0);
    }
  }
  return List::create(_["stay"] = stay, _["var_prob"] = var_prob, _["var_stay"] = var_stay,
                      _["var_cross"] = var_cross, _["cov"] = cov_prob, _["cov_stay"] = cov_stay,
                      _["cov_prob_stay"] = cov_cross, _["restarts"] = restarts);
}
