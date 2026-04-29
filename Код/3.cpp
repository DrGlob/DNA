#include "dispersed.hpp"

#include <algorithm>
#include <cmath>
#include <functional>

namespace dispersed {

Alignment align_window(const std::vector<int>& sequence,
                       const std::vector<std::vector<double>>& pwm,
                       int offset,
                       int length,
                       const Params& params) {
    const int n = std::min(length, static_cast<int>(sequence.size()) - offset);
    const int l1 = static_cast<int>(pwm[0].size());
    std::vector<double> f((n + 1) * (l1 + 1), 0.0);
    std::vector<double> fx((n + 1) * (l1 + 1), kNegInf);
    std::vector<double> fy((n + 1) * (l1 + 1), kNegInf);
    std::vector<unsigned char> prev_f((n + 1) * (l1 + 1), 0);
    std::vector<unsigned char> prev_fx((n + 1) * (l1 + 1), 0);
    std::vector<unsigned char> prev_fy((n + 1) * (l1 + 1), 0);

    auto at = [l1](int i, int j) { return i * (l1 + 1) + j; };
    double best = 0.0;
    int best_i = 0;
    int best_j = 0;

    for (int i = 1; i <= n; ++i) {
        int global_pos = offset + i - 1;
        int tri = triplet_index(sequence, global_pos);
        for (int j = 1; j <= l1; ++j) {
            double fx_from_f = f[at(i - 1, j)] - params.gap_open;
            double fx_from_fx = fx[at(i - 1, j)] - params.gap_extend;
            if (fx_from_f >= fx_from_fx) {
                fx[at(i, j)] = fx_from_f;
                prev_fx[at(i, j)] = 1;
            } else {
                fx[at(i, j)] = fx_from_fx;
                prev_fx[at(i, j)] = 2;
            }

            double fy_from_f = f[at(i, j - 1)] - params.gap_open;
            double fy_from_fy = fy[at(i, j - 1)] - params.gap_extend;
            if (fy_from_f >= fy_from_fy) {
                fy[at(i, j)] = fy_from_f;
                prev_fy[at(i, j)] = 1;
            } else {
                fy[at(i, j)] = fy_from_fy;
                prev_fy[at(i, j)] = 2;
            }

            double score = (tri >= 0) ? pwm[tri][j - 1] : params.k0;
            double candidates[] = {
                0.0,
                f[at(i - 1, j - 1)] + score,
                fx[at(i - 1, j - 1)] + score,
                fy[at(i - 1, j - 1)] + score
            };
            int choice = static_cast<int>(std::max_element(candidates, candidates + 4) - candidates);
            f[at(i, j)] = candidates[choice];
            prev_f[at(i, j)] = static_cast<unsigned char>(choice);

            if (f[at(i, j)] > best) {
                best = f[at(i, j)];
                best_i = i;
                best_j = j;
            }
        }
    }

    Alignment al;
    al.score = best;
    al.end = offset + best_i - 1;
    int i = best_i;
    int j = best_j;
    unsigned char state = 0;
    while (i > 0 && j > 0) {
        if (state == 0) {
            unsigned char choice = prev_f[at(i, j)];
            if (choice == 0 || f[at(i, j)] <= 0.0) break;
            int global_pos = offset + i - 1;
            al.bases.push_back(sequence[offset + i - 1]);
            al.columns.push_back(j - 1);
            al.triplet_rows.push_back(triplet_index(sequence, global_pos));
            --i;
            --j;
            state = static_cast<unsigned char>(choice - 1);
        } else if (state == 1) {
            unsigned char choice = prev_fx[at(i, j)];
            if (choice == 0) break;
            --i;
            state = (choice == 1) ? 0 : 1;
        } else {
            unsigned char choice = prev_fy[at(i, j)];
            if (choice == 0) break;
            --j;
            state = (choice == 1) ? 0 : 2;
        }
    }
    al.begin = offset + i;
    std::reverse(al.bases.begin(), al.bases.end());
    std::reverse(al.columns.begin(), al.columns.end());
    std::reverse(al.triplet_rows.begin(), al.triplet_rows.end());
    return al;
}

SearchResult search_similarities(const std::vector<int>& sequence,
                                 const std::vector<std::vector<double>>& pwm,
                                 const BackgroundStats& stats,
                                 double z_threshold,
                                 const Params& params) {
    std::vector<double> best = best_end_scores(sequence, pwm, params);
    std::vector<double> values = window_maxima(best, params);
    SearchResult result;
    const int window = params.repeat_length + params.window_extra;
    const int min_alignment_length = static_cast<int>(
        std::ceil(params.repeat_length * params.min_alignment_fraction));

    struct Candidate {
        double value = 0.0;
        int window_index = 0;
        int end_pos = 0;
    };

    std::vector<Candidate> candidates;
    for (int idx = 1; idx + 1 < static_cast<int>(values.size()); ++idx) {
        if (values[idx] < values[idx - 1] || values[idx] < values[idx + 1]) continue;
        double z = (values[idx] - stats.mean) / stats.sigma;
        if (z < z_threshold) continue;

        int t = idx * params.window_step;
        auto begin = best.begin() + t;
        auto end = best.begin() + std::min(t + window, static_cast<int>(best.size()));
        int end_pos = t + static_cast<int>(std::max_element(begin, end) - begin);
        candidates.push_back({values[idx], idx, end_pos});
    }

    std::sort(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) {
        if (a.value != b.value) return a.value > b.value;
        return a.end_pos < b.end_pos;
    });

    std::vector<int> selected_ends;
    for (const Candidate& candidate : candidates) {
        bool too_close = false;
        for (int used : selected_ends) {
            if (std::abs(candidate.end_pos - used) <= window) {
                too_close = true;
                break;
            }
        }
        if (too_close) continue;
        selected_ends.push_back(candidate.end_pos);

        int t = std::max(0, candidate.end_pos - window + 1);
        Alignment al = align_window(sequence, pwm, t, window, params);
        if (static_cast<int>(al.bases.size()) < min_alignment_length) continue;
        al.z = (values[candidate.window_index] - stats.mean) / stats.sigma;
        result.mean_z += al.z;
        result.alignments.push_back(std::move(al));
    }

    if (!result.alignments.empty()) {
        result.mean_z /= static_cast<double>(result.alignments.size());
    }
    return result;
}

} // namespace dispersed
