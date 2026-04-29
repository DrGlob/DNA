#include "dispersed.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <random>
#include <tuple>

namespace dispersed {

std::vector<std::vector<double>> planted_pwm(const ArtificialDna& dna,
                                             const std::vector<double>& p1,
                                             const Params& params,
                                             int family_id) {
    std::vector<std::vector<double>> counts(kTriplets,
                                            std::vector<double>(params.repeat_length, 0.0));
    double windows = 0.0;
    for (const PlantedRepeat& repeat : dna.repeats) {
        if (family_id >= 0 && repeat.family_id != family_id) continue;
        for (int col = 0; col < params.repeat_length; ++col) {
            int row = triplet_index(dna.sequence, repeat.begin + col);
            if (row >= 0) counts[row][col] += 1.0;
        }
        windows += 1.0;
    }

    std::vector<std::vector<double>> pwm(kTriplets,
                                         std::vector<double>(params.repeat_length, 0.0));
    if (windows < 1.0) {
        normalize_pwm(pwm, p1, params);
        return pwm;
    }
    for (int row = 0; row < kTriplets; ++row) {
        for (int col = 0; col < params.repeat_length; ++col) {
            double expected = windows * p1[row];
            double p = std::clamp(p1[row], 1e-9, 1.0 - 1e-9);
            pwm[row][col] = (counts[row][col] - expected) / std::sqrt(expected * (1.0 - p));
        }
    }
    normalize_pwm(pwm, p1, params);
    return pwm;
}

ArtificialDna create_artificial_dna(const Params& params, std::mt19937& rng) {
    std::uniform_int_distribution<int> base_dist(0, 3);
    std::uniform_real_distribution<double> unit(0.0, 1.0);

    ArtificialDna dna;
    dna.sequence.resize(params.sequence_length);
    for (int& b : dna.sequence) b = base_dist(rng);

    dna.motifs.resize(params.planted_families, std::vector<int>(params.repeat_length));
    for (std::vector<int>& motif : dna.motifs) {
        for (int& b : motif) b = base_dist(rng);
    }

    const int min_gap = params.repeat_length + 30;
    std::vector<int> candidates;
    for (int p = 10; p + params.repeat_length + 10 < params.sequence_length; p += min_gap) {
        candidates.push_back(p);
    }
    std::shuffle(candidates.begin(), candidates.end(), rng);

    const int requested = params.planted_families * params.planted_repeats;
    const int count = std::min(requested, static_cast<int>(candidates.size()));
    int candidate_index = 0;
    for (int family_id = 0; family_id < params.planted_families; ++family_id) {
        for (int r = 0; r < params.planted_repeats && candidate_index < count; ++r) {
            std::vector<int> copy = dna.motifs[family_id];
            bool rc = false;
            if (rc) {
                std::reverse(copy.begin(), copy.end());
                for (int& b : copy) b = complement(b);
            }

            for (int& b : copy) {
                if (unit(rng) < params.mutation_rate) {
                    int nb = base_dist(rng);
                    while (nb == b) nb = base_dist(rng);
                    b = nb;
                }
            }

            int pos = candidates[candidate_index++];
            for (int i = 0; i < params.repeat_length; ++i) {
                dna.sequence[pos + i] = copy[i];
            }
            dna.repeats.push_back({pos, pos + params.repeat_length - 1, family_id, rc});
        }
    }

    std::sort(dna.repeats.begin(), dna.repeats.end(),
              [](const PlantedRepeat& a, const PlantedRepeat& b) { return a.begin < b.begin; });
    return dna;
}

int count_planted_overlaps(const SearchResult& found,
                           const std::vector<PlantedRepeat>& planted) {
    int overlaps = 0;
    for (const Alignment& al : found.alignments) {
        bool ok = false;
        for (const PlantedRepeat& pr : planted) {
            int left = std::max(al.begin, pr.begin);
            int right = std::min(al.end, pr.end);
            if (right >= left && right - left + 1 >= 30) {
                ok = true;
                break;
            }
        }
        overlaps += ok ? 1 : 0;
    }
    return overlaps;
}

std::vector<int> count_planted_overlaps_by_family(const SearchResult& found,
                                                  const std::vector<PlantedRepeat>& planted,
                                                  int family_count) {
    std::vector<int> overlaps(family_count, 0);
    for (const Alignment& al : found.alignments) {
        int best_family = -1;
        int best_overlap = 0;
        for (const PlantedRepeat& pr : planted) {
            int left = std::max(al.begin, pr.begin);
            int right = std::min(al.end, pr.end);
            int overlap = std::max(0, right - left + 1);
            if (overlap >= 30 && overlap > best_overlap) {
                best_overlap = overlap;
                best_family = pr.family_id;
            }
        }
        if (best_family >= 0 && best_family < family_count) {
            overlaps[best_family] += 1;
        }
    }
    return overlaps;
}

void mask_alignments(std::vector<int>& sequence, const SearchResult& found) {
    for (const Alignment& al : found.alignments) {
        int begin = std::max(0, al.begin);
        int end = std::min(static_cast<int>(sequence.size()) - 1, al.end);
        for (int pos = begin; pos <= end; ++pos) {
            sequence[pos] = N;
        }
    }
}

void print_alignment_summary(const SearchResult& search, size_t limit) {
    std::cout << "\nTop alignments:\n";
    std::vector<const Alignment*> sorted;
    for (const Alignment& al : search.alignments) sorted.push_back(&al);
    std::sort(sorted.begin(), sorted.end(), [](const Alignment* a, const Alignment* b) {
        return std::tie(b->z, b->score) < std::tie(a->z, a->score);
    });

    for (size_t i = 0; i < std::min(limit, sorted.size()); ++i) {
        const Alignment& al = *sorted[i];
        std::cout << std::setw(3) << i + 1
                  << ": [" << al.begin << ", " << al.end << "]"
                  << " len=" << al.bases.size()
                  << " score=" << std::fixed << std::setprecision(2) << al.score
                  << " Z=" << al.z
                  << " seq=";
        for (size_t k = 0; k < std::min<size_t>(40, al.bases.size()); ++k) {
            std::cout << to_char(al.bases[k]);
        }
        if (al.bases.size() > 40) std::cout << "...";
        std::cout << '\n';
    }
}

} // namespace dispersed
