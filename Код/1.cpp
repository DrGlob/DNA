#include "dispersed.hpp"

#include <algorithm>
#include <cmath>
#include <random>

namespace dispersed {

char to_char(int b) {
    static const char symbols[] = {'A', 'T', 'C', 'G', 'N'};
    return symbols[(b >= 0 && b <= 4) ? b : 4];
}

int complement(int b) {
    if (b == A) return T;
    if (b == T) return A;
    if (b == C) return G;
    if (b == G) return C;
    return N;
}

int triplet_index(const std::vector<int>& s, int pos) {
    if (pos < 2 || pos >= static_cast<int>(s.size())) return -1;
    int a = s[pos - 2], b = s[pos - 1], c = s[pos];
    if (a >= kAlphabet || b >= kAlphabet || c >= kAlphabet) return -1;
    return (a * kAlphabet + b) * kAlphabet + c;
}

std::vector<double> triplet_probabilities(const std::vector<int>& sequence) {
    std::vector<double> f(kAlphabet, 0.0);
    double total = 0.0;
    for (int b : sequence) {
        if (b < kAlphabet) {
            f[b] += 1.0;
            total += 1.0;
        }
    }

    if (total == 0.0) {
        std::fill(f.begin(), f.end(), 0.25);
    } else {
        for (double& x : f) x /= total;
    }

    std::vector<double> p(kTriplets, 0.0);
    for (int a = 0; a < kAlphabet; ++a) {
        for (int b = 0; b < kAlphabet; ++b) {
            for (int c = 0; c < kAlphabet; ++c) {
                p[(a * kAlphabet + b) * kAlphabet + c] = f[a] * f[b] * f[c];
            }
        }
    }
    return p;
}

void normalize_pwm(std::vector<std::vector<double>>& pwm,
                   const std::vector<double>& p1,
                   const Params& params) {
    const int l1 = static_cast<int>(pwm.empty() ? 0 : pwm[0].size());
    if (l1 == 0) return;

    const double p2 = 1.0 / static_cast<double>(l1);
    double weighted_mean = 0.0;
    for (int i = 0; i < kTriplets; ++i) {
        for (int j = 0; j < l1; ++j) {
            weighted_mean += pwm[i][j] * p1[i] * p2;
        }
    }

    double centered_sq = 0.0;
    double centered_sum = 0.0;
    for (int i = 0; i < kTriplets; ++i) {
        for (int j = 0; j < l1; ++j) {
            double y = pwm[i][j] - weighted_mean;
            centered_sq += y * y;
            centered_sum += y;
        }
    }

    const double target_r = params.r0_scale * static_cast<double>(l1);
    const double cell_count = static_cast<double>(kTriplets * l1);
    const double a2 = centered_sq;
    const double a1 = 2.0 * params.k0 * centered_sum;
    const double a0 = cell_count * params.k0 * params.k0 - target_r;
    double scale = 1.0;
    if (std::abs(a2) > 1e-12) {
        double disc = std::max(0.0, a1 * a1 - 4.0 * a2 * a0);
        double root1 = (-a1 + std::sqrt(disc)) / (2.0 * a2);
        double root2 = (-a1 - std::sqrt(disc)) / (2.0 * a2);
        if (root1 > 0.0 && root2 > 0.0) {
            scale = std::max(root1, root2);
        } else if (root1 > 0.0) {
            scale = root1;
        } else if (root2 > 0.0) {
            scale = root2;
        }
    }

    for (int i = 0; i < kTriplets; ++i) {
        for (int j = 0; j < l1; ++j) {
            pwm[i][j] = scale * (pwm[i][j] - weighted_mean) + params.k0;
        }
    }
}

std::vector<std::vector<double>> random_pwm(int l1,
                                            const std::vector<double>& p1,
                                            const Params& params,
                                            std::mt19937& rng) {
    std::normal_distribution<double> normal(0.0, 1.0);
    std::vector<std::vector<double>> pwm(kTriplets, std::vector<double>(l1));
    for (auto& row : pwm) {
        for (double& x : row) x = normal(rng);
    }
    normalize_pwm(pwm, p1, params);
    return pwm;
}

std::vector<std::vector<double>> frequent_kmer_pwm(const std::vector<int>& sequence,
                                                   const std::vector<double>& p1,
                                                   const Params& params,
                                                   int* occurrences) {
    const int k = params.seed_kmer_length;
    const int l1 = params.repeat_length;
    if (k <= 0 || k > 15 || k > l1 || static_cast<int>(sequence.size()) < l1) {
        std::vector<std::vector<double>> pwm(kTriplets, std::vector<double>(l1, 0.0));
        normalize_pwm(pwm, p1, params);
        if (occurrences) *occurrences = 0;
        return pwm;
    }

    const int table_size = 1 << (2 * k);
    const int mask = table_size - 1;
    std::vector<int> counts(table_size, 0);

    int code = 0;
    int valid = 0;
    for (int b : sequence) {
        if (b >= kAlphabet) {
            code = 0;
            valid = 0;
            continue;
        }
        code = ((code << 2) | b) & mask;
        ++valid;
        if (valid >= k) ++counts[code];
    }

    int best_code = static_cast<int>(std::max_element(counts.begin(), counts.end()) - counts.begin());
    if (occurrences) *occurrences = counts[best_code];

    std::vector<std::vector<double>> observed(kTriplets, std::vector<double>(l1, 0.0));
    if (counts[best_code] < 2) {
        normalize_pwm(observed, p1, params);
        return observed;
    }

    code = 0;
    valid = 0;
    double windows = 0.0;
    for (int pos = 0; pos < static_cast<int>(sequence.size()); ++pos) {
        int b = sequence[pos];
        if (b >= kAlphabet) {
            code = 0;
            valid = 0;
            continue;
        }
        code = ((code << 2) | b) & mask;
        ++valid;
        if (valid < k || code != best_code) continue;

        int kmer_begin = pos - k + 1;
        int window_begin = kmer_begin - (l1 - k) / 2;
        if (window_begin < 0 || window_begin + l1 > static_cast<int>(sequence.size())) continue;

        for (int col = 0; col < l1; ++col) {
            int row = triplet_index(sequence, window_begin + col);
            if (row >= 0) observed[row][col] += 1.0;
        }
        windows += 1.0;
    }

    if (windows < 2.0) {
        normalize_pwm(observed, p1, params);
        return observed;
    }

    std::vector<std::vector<double>> pwm(kTriplets, std::vector<double>(l1, 0.0));
    for (int row = 0; row < kTriplets; ++row) {
        double p = std::clamp(p1[row], 1e-9, 1.0 - 1e-9);
        double expected = windows * p;
        for (int col = 0; col < l1; ++col) {
            pwm[row][col] = (observed[row][col] - expected) / std::sqrt(expected * (1.0 - p));
        }
    }

    normalize_pwm(pwm, p1, params);
    return pwm;
}

} // namespace dispersed
