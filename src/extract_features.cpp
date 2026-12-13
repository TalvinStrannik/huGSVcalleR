#include <Rcpp.h>
#include <RcppParallel.h>
#include <algorithm>
#include <functional>

// [[Rcpp::depends(RcppParallel)]]

using namespace Rcpp;
using namespace RcppParallel;

struct FeatureWorker : public Worker {
    const RVector<int> A;
    const RVector<int> C;
    const RVector<int> G;
    const RVector<int> T;
    const RVector<int> refIndex;
    RVector<double> altFraction;
    RVector<double> total;

    FeatureWorker(const IntegerVector& A, const IntegerVector& C,
                  const IntegerVector& G, const IntegerVector& T,
                  const IntegerVector& refIndex,
                  NumericVector& altFraction, NumericVector& total)
        : A(A), C(C), G(G), T(T), refIndex(refIndex),
          altFraction(altFraction), total(total) {}

    void operator()(std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            int counts[4] = {A[i], C[i], G[i], T[i]};
            long long tot = 0;
            for (int b = 0; b < 4; ++b) {
                tot += counts[b];
            }
            total[i] = static_cast<double>(tot);
            int ref = refIndex[i];
            if (tot == 0 || ref < 0 || ref > 3) {
                altFraction[i] = NA_REAL;
            } else {
                long long alt = tot - counts[ref];
                altFraction[i] = static_cast<double>(alt) /
                    static_cast<double>(tot);
            }
        }
    }
};

//' Coverage and the non-reference fraction
//'
//' Same calculation as SNPSimulatoR::extract_features_cpp. \code{total} is
//' the sum of A, C, G and T. \code{x_sum_norm} is the share of that sum
//' that does not match the reference base. A site with no reads, or a
//' reference index outside 0-3, gets \code{NA} for the fraction.
//'
//' @param A,C,G,countT Integer nucleotide counts
//' @param refIndex Reference base coded 0-3 for A, C, G, T
//' @param threads RcppParallel workers. Default value is 1
//' @return A data.frame with \code{x_sum_norm} and \code{total}
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
DataFrame extract_features(IntegerVector A, IntegerVector C,
                           IntegerVector G, IntegerVector countT,
                           IntegerVector refIndex, int threads = 1) {
    int n = A.size();
    NumericVector alt(n);
    NumericVector total(n);
    if (n > 0) {
        FeatureWorker worker(A, C, G, countT, refIndex, alt, total);
        parallelFor(0, n, worker, 1, threads);
    }
    return DataFrame::create(
        _["x_sum_norm"] = alt,
        _["total"] = total
    );
}
