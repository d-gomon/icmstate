#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <vector>

using namespace Rcpp;

namespace {
void multiply(const double* a, const double* b, double* out, int h) {
    const double one = 1.0, zero = 0.0;
    F77_CALL(dgemm)("N", "N", &h, &h, &h, &one, a, &h, b, &h,
                    &zero, out, &h FCONE FCONE);
}

void products(const double* q, int h, int length,
              std::vector<double>& forward, std::vector<double>& backward) {
    const size_t stride = size_t(h) * h;
    forward.assign((length + 1) * stride, 0.0);
    backward.assign((length + 1) * stride, 0.0);
    for (int g = 0; g < h; ++g) {
        forward[g + size_t(g) * h] = 1.0;
        backward[length * stride + g + size_t(g) * h] = 1.0;
    }
    // Preserve the two different parenthesizations used by probtrans_C.
    for (int t = 0; t < length; ++t) {
        const size_t l = t * stride, r = (length - t - 1) * stride;
        multiply(&forward[l], q + l, &forward[l + stride], h);
        multiply(q + r, &backward[r + stride], &backward[r], h);
    }
}

SEXP expectation(const NumericVector& q, const IntegerMatrix& intervals, const IntegerVector& index,
                 const IntegerVector& from, const IntegerVector& to, int n, int h, int k) {
    const int m = from.size();
    const size_t stride = size_t(h) * h;
    const R_xlen_t plane = R_xlen_t(n) * k;
    NumericVector risk(Dimension(n, k, h)), counts(Dimension(n, k, m));
    NumericVector probability(index.size());
    std::vector<double> forward, backward;
    for (int z = 0; z < intervals.nrow(); ++z) {
        if (z % 1024 == 0) checkUserInterrupt();
        const int subject = intervals(z, 0), left = intervals(z, 1), right = intervals(z, 2);
        const int start = intervals(z, 3), end = intervals(z, 4);
        if (subject < 1 || subject > n || left < 0 || right <= left || right > k ||
            start < 1 || start > h || end < 1 || end > h ||
            index[z] < 1 || index[z] > index.size()) stop("Invalid observation interval");

        const bool same = z > 0 && left == intervals(z-1, 1) && right == intervals(z-1, 2);
        if (!same) products(q.begin() + left * stride, h, right - left, forward, backward);
        const int a = start - 1, b = end - 1;
        const double p = forward[(right - left) * stride + a + size_t(h) * b];
        // Let the original loop issue subject-specific diagnostics in visit order.
        if (!R_finite(p) || p <= 0) return R_NilValue;
        probability[index[z] - 1] = p;

        const bool copy = same && start == intervals(z-1, 3) && end == intervals(z-1, 4);
        for (int t = left; t < right; ++t) {
            const R_xlen_t pos = R_xlen_t(t) * n + subject - 1;
            if (copy) {
                const R_xlen_t prev = R_xlen_t(t) * n + intervals(z-1, 0) - 1;
                for (int g = 0; g < h; ++g) risk[pos + g * plane] = risk[prev + g * plane];
                for (int j = 0; j < m; ++j) counts[pos + j * plane] = counts[prev + j * plane];
                continue;
            }
            const double* f = &forward[(t - left) * stride + a];
            const double* back = &backward[(t - left) * stride + size_t(h) * b];
            for (int g = 0; g < h; ++g)
                risk[pos + g * plane] = f[size_t(g) * h] * back[g] / p;
            for (int j = 0; j < m; ++j) {
                const int g = from[j] - 1, dest = to[j] - 1;
                const double jump = q[t * stride + g + size_t(dest) * h];
                counts[pos + j * plane] = f[size_t(g) * h] * jump * back[stride + dest] / p;
            }
        }
    }
    return List::create(_["Y"] = risk, _["d"] = counts, _["prob"] = probability);
}

NumericVector intensity_grid(const NumericVector& hazard, const IntegerVector& from,
                             const IntegerVector& to, int h, int k) {
    NumericVector q(Dimension(h, h, k));
    const R_xlen_t stride = R_xlen_t(h) * h;
    for (int j = 0; j < from.size(); ++j) {
        if (from[j] < 1 || from[j] > h || to[j] < 1 || to[j] > h)
            stop("Invalid transition");
        const R_xlen_t cell = from[j] - 1 + R_xlen_t(to[j] - 1) * h;
        double previous = 0;
        for (int t = 0; t < k; ++t) {
            const double value = hazard[R_xlen_t(j) * k + t];
            q[t * stride + cell] = value - previous;
            previous = value;
        }
    }
    for (int t = 0; t < k; ++t) {
        for (int g = 0; g < h; ++g) {
            const R_xlen_t row = t * stride + g;
            long double total = 0;
            for (int b = 0; b < h; ++b) total += q[row + R_xlen_t(b) * h];
            // rowSums returns a double before R subtracts it from one.
            q[row + R_xlen_t(g) * h] = 1.0 - static_cast<double>(total);
        }
    }
    return q;
}

double threshold_sum(double* values, int n, double threshold) {
    long double total = 0;
    for (int i = 0; i < n; ++i) {
        if (values[i] < threshold) values[i] = 0;
        total += values[i];
    }
    return static_cast<double>(total);
}

bool constrained_update(List& step, const IntegerVector& from, int n, int h, int k,
                        double threshold, bool final_step) {
    NumericVector risk = step["Y"], counts = step["d"];
    NumericMatrix mu(h, k);
    int violations = 0;
    const R_xlen_t plane = R_xlen_t(n) * k;
    for (int g = 0; g < h; ++g) {
        bool violated = false;
        for (int t = 0; t < k; ++t) {
            const R_xlen_t offset = R_xlen_t(t) * n;
            long double outgoing = 0, at_risk = 0;
            // apply(..., 2, sum) traverses subjects within each outgoing transition.
            for (int j = 0; j < from.size(); ++j) {
                if (from[j] != g + 1) continue;
                const double* d = counts.begin() + j * plane + offset;
                for (int i = 0; i < n; ++i) outgoing += d[i];
            }
            const double* y = risk.begin() + g * plane + offset;
            for (int i = 0; i < n; ++i) at_risk += y[i];
            const double difference = static_cast<double>(outgoing) - static_cast<double>(at_risk);
            if (!R_finite(difference)) return false;
            if (difference > 0) {
                violated = true;
                mu(g, t) = difference;
            }
        }
        if (violated) ++violations;
    }
    step["mu"] = mu;
    step["violations"] = violations;
    if (final_step) return true;

    // Only the fresh E-step buffers are modified. The final gradient uses raw cells.
    NumericMatrix denominator(h, k);
    for (int g = 0; g < h; ++g) {
        for (int t = 0; t < k; ++t) {
            double* y = risk.begin() + g * plane + R_xlen_t(t) * n;
            denominator(g, t) = threshold_sum(y, n, threshold) + mu(g, t);
        }
    }
    NumericVector hazard(from.size() * k);
    for (int j = 0; j < from.size(); ++j) {
        long double cumulative = 0;
        for (int t = 0; t < k; ++t) {
            double* d = counts.begin() + j * plane + R_xlen_t(t) * n;
            const double numerator = threshold_sum(d, n, threshold);
            const double divisor = denominator(from[j] - 1, t);
            if (numerator != 0 || divisor != 0) cumulative += numerator / divisor;
            hazard[R_xlen_t(j) * k + t] = static_cast<double>(cumulative);
        }
    }
    step["hazard"] = hazard;
    return true;
}
}

// [[Rcpp::export(rng = false)]]
SEXP multinomial_iteration_cpp(NumericVector hazard, IntegerMatrix intervals, IntegerVector index,
                               IntegerVector from, IntegerVector to, int n, int h, int k,
                               double threshold, bool final_step) {
    if (h < 2 || k < 2 || n < 2 || intervals.ncol() != 5 ||
        intervals.nrow() != index.size() || from.size() != to.size() || from.size() * k != hazard.size())
        stop("Invalid multinomial dimensions");
    NumericVector q = intensity_grid(hazard, from, to, h, k);
    for (double value : q) if (!R_finite(value)) return R_NilValue;
    RObject result = expectation(q, intervals, index, from, to, n, h, k);
    if (result.isNULL()) return R_NilValue;
    List step(result);
    if (!constrained_update(step, from, n, h, k, threshold, final_step)) return R_NilValue;
    return step;
}
