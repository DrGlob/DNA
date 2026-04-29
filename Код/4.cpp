#include "dispersed.hpp"

#include <algorithm>
#include <cmath>

namespace dispersed {

std::vector<std::vector<double>> rebuild_pwm(const SearchResult& search,
                                             int l1,
                                             const std::vector<double>& p1,
                                             const Params& params) {
    std::vector<std::vector<double>> counts(kTriplets, std::vector<double>(l1, 0.0));
    for (const Alignment& al : search.alignments) {
        for (size_t i = 0; i < al.triplet_rows.size(); ++i) {
            int row = al.triplet_rows[i];
            if (row < 0 || row >= kTriplets) continue;
            int col = al.columns[i];
            if (col < 0 || col >= l1) continue;
            counts[row][col] += 1.0;
        }
    }

    double total = 0.0;
    std::vector<double> row_sum(kTriplets, 0.0), col_sum(l1, 0.0);
    for (int i = 0; i < kTriplets; ++i) {
        for (int j = 0; j < l1; ++j) {
            row_sum[i] += counts[i][j];
            col_sum[j] += counts[i][j];
            total += counts[i][j];
        }
    }

    std::vector<std::vector<double>> pwm(kTriplets, std::vector<double>(l1, 0.0));
    if (total < 1.0) return pwm;
    for (int i = 0; i < kTriplets; ++i) {
        for (int j = 0; j < l1; ++j) {
            double p = (row_sum[i] * col_sum[j]) / (total * total);
            p = std::clamp(p, 1e-9, 1.0 - 1e-9);
            double expected = total * p;
            pwm[i][j] = (counts[i][j] - expected) / std::sqrt(expected * (1.0 - p));
        }
    }
    normalize_pwm(pwm, p1, params);
    return pwm;
}

} // namespace dispersed
