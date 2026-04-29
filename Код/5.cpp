#include "dispersed.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>

namespace dispersed {

double average_alignment_length(const SearchResult& search) {
    if (search.alignments.empty()) return 0.0;

    double total = 0.0;
    for (const Alignment& al : search.alignments) {
        total += static_cast<double>(al.bases.size());
    }
    return total / static_cast<double>(search.alignments.size());
}

double family_quality(const SearchResult& search, const Params& params) {
    if (search.alignments.empty()) return -std::numeric_limits<double>::infinity();

    const double hits = static_cast<double>(search.alignments.size());
    const double length_ratio = std::min(1.0, average_alignment_length(search) /
        static_cast<double>(params.repeat_length));
    const double length_penalty = length_ratio * length_ratio * length_ratio;
    return search.mean_z * std::sqrt(hits) * length_penalty;
}

RunResult find_family(const std::vector<int>& sequence,
                      const Params& params,
                      std::mt19937& rng) {
    const std::vector<double> p1 = triplet_probabilities(sequence);
    RunResult best;
    double best_quality = -std::numeric_limits<double>::infinity();

    for (int restart = 1; restart <= params.outer_restarts; ++restart) {
        int seed_occurrences = 0;
        auto pwm = (restart == 1 && params.use_kmer_seed)
            ? frequent_kmer_pwm(sequence, p1, params, &seed_occurrences)
            : random_pwm(params.repeat_length, p1, params, rng);

        if (restart == 1 && params.use_kmer_seed) {
            std::cout << "restart 1 seed: frequent " << params.seed_kmer_length
                      << "-mer, occurrences=" << seed_occurrences << '\n';
        }

        for (int iter = 1; iter <= params.inner_iterations; ++iter) {
            double denom = std::max(1, params.inner_iterations - 1);
            double z_threshold = params.z_min +
                (iter - 1) * (params.z_max - params.z_min) / static_cast<double>(denom);

            BackgroundStats bg = background_stats(sequence, pwm, params, rng);
            SearchResult search = search_similarities(sequence, pwm, bg, z_threshold, params);
            double quality = family_quality(search, params);

            std::cout << "restart " << restart
                      << ", iter " << iter
                      << ", Z0=" << std::fixed << std::setprecision(2) << z_threshold
                      << ", bg=(" << std::setprecision(2) << bg.mean << ", " << bg.sigma << ")"
                      << ", hits=" << search.alignments.size()
                      << ", meanZ=" << std::setprecision(2) << search.mean_z
                      << ", avgLen=" << std::setprecision(1) << average_alignment_length(search)
                      << ", q=" << std::setprecision(3) << quality << '\n';

            if (!search.alignments.empty() && quality > best_quality) {
                best_quality = quality;
                best.pwm = pwm;
                best.search = search;
                best.restart = restart;
                best.iteration = iter;
            }
            if (search.alignments.empty()) break;
            pwm = rebuild_pwm(search, params.repeat_length, p1, params);
        }
    }
    return best;
}

} // namespace dispersed
