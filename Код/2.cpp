#include "dispersed.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace dispersed {

std::vector<int> shuffled_dna(const std::vector<int>& sequence, std::mt19937& rng) {
    std::vector<int> shuffled;
    shuffled.reserve(sequence.size());
    for (int b : sequence) {
        if (b < kAlphabet) shuffled.push_back(b);
    }
    std::shuffle(shuffled.begin(), shuffled.end(), rng);
    return shuffled;
}

std::vector<double> best_end_scores(const std::vector<int>& sequence,
                                    const std::vector<std::vector<double>>& pwm,
                                    const Params& params) {
    const int n = static_cast<int>(sequence.size());
    const int l1 = static_cast<int>(pwm[0].size());
    std::vector<double> best(n, 0.0);
    std::vector<double> prev_f(l1 + 1, 0.0), cur_f(l1 + 1, 0.0);
    std::vector<double> prev_fx(l1 + 1, kNegInf), cur_fx(l1 + 1, kNegInf);
    std::vector<double> prev_fy(l1 + 1, kNegInf), cur_fy(l1 + 1, kNegInf);

    for (int i = 1; i <= n; ++i) {
        std::fill(cur_f.begin(), cur_f.end(), 0.0);
        std::fill(cur_fx.begin(), cur_fx.end(), kNegInf);
        std::fill(cur_fy.begin(), cur_fy.end(), kNegInf);
        double row_best = 0.0;
        int tri = triplet_index(sequence, i - 1);

        for (int j = 1; j <= l1; ++j) {
            cur_fx[j] = std::max(prev_f[j] - params.gap_open,
                                 prev_fx[j] - params.gap_extend);
            cur_fy[j] = std::max(cur_f[j - 1] - params.gap_open,
                                 cur_fy[j - 1] - params.gap_extend);

            double score = (tri >= 0) ? pwm[tri][j - 1] : params.k0;
            cur_f[j] = std::max({0.0,
                                 prev_f[j - 1] + score,
                                 prev_fx[j - 1] + score,
                                 prev_fy[j - 1] + score});
            row_best = std::max(row_best, cur_f[j]);
        }

        best[i - 1] = row_best;
        std::swap(prev_f, cur_f);
        std::swap(prev_fx, cur_fx);
        std::swap(prev_fy, cur_fy);
    }
    return best;
}

std::vector<double> window_maxima(const std::vector<double>& best_end,
                                  const Params& params) {
    const int window = params.repeat_length + params.window_extra;
    if (static_cast<int>(best_end.size()) < window) return {};
    std::vector<double> values;
    for (int t = 0; t + window <= static_cast<int>(best_end.size()); t += params.window_step) {
        values.push_back(*std::max_element(best_end.begin() + t, best_end.begin() + t + window));
    }
    return values;
}

BackgroundStats background_stats(const std::vector<int>& sequence,
                                 const std::vector<std::vector<double>>& pwm,
                                 const Params& params,
                                 std::mt19937& rng) {
    std::vector<int> shuffled = shuffled_dna(sequence, rng);
    std::vector<double> best = best_end_scores(shuffled, pwm, params);
    std::vector<double> values = window_maxima(best, params);

    BackgroundStats stats;
    if (values.empty()) return stats;
    stats.mean = std::accumulate(values.begin(), values.end(), 0.0) / values.size();
    double var = 0.0;
    for (double x : values) var += (x - stats.mean) * (x - stats.mean);
    stats.sigma = std::sqrt(var / std::max<size_t>(1, values.size() - 1));
    if (stats.sigma < 1e-9) stats.sigma = 1.0;
    return stats;
}

} // namespace dispersed
