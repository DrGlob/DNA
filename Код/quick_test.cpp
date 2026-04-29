#include "dispersed.hpp"

#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

void test() {
    dispersed::Params params;
    std::mt19937 rng(params.seed);

    std::cout << "Dispersed repeats PWM test\n"
              << "L=" << params.sequence_length
              << ", L1=" << params.repeat_length
              << ", planted_families=" << params.planted_families
              << ", repeats_per_family=" << params.planted_repeats
              << ", mutation_rate=" << params.mutation_rate
              << ", kmer_seed=" << (params.use_kmer_seed ? "on" : "off")
              << ", restarts=" << params.outer_restarts
              << ", iterations=" << params.inner_iterations << "\n\n";

    dispersed::ArtificialDna dna = dispersed::create_artificial_dna(params, rng);

    std::vector<double> p1 = dispersed::triplet_probabilities(dna.sequence);
    for (int family_id = 0; family_id < params.planted_families; ++family_id) {
        auto oracle_pwm = dispersed::planted_pwm(dna, p1, params, family_id);
        dispersed::BackgroundStats oracle_bg = dispersed::background_stats(dna.sequence,
                                                                            oracle_pwm,
                                                                            params,
                                                                            rng);
        dispersed::SearchResult oracle = dispersed::search_similarities(dna.sequence,
                                                                        oracle_pwm,
                                                                        oracle_bg,
                                                                        1.0,
                                                                        params);
        std::vector<int> oracle_by_family = dispersed::count_planted_overlaps_by_family(
            oracle, dna.repeats, params.planted_families);

        std::cout << "Oracle family " << family_id
                  << ": hits=" << oracle.alignments.size()
                  << ", overlaps=[";
        for (int i = 0; i < params.planted_families; ++i) {
            if (i) std::cout << ", ";
            std::cout << oracle_by_family[i];
        }
        std::cout << "], meanZ=" << std::fixed << std::setprecision(2) << oracle.mean_z
                  << ", avgLen=" << std::setprecision(1)
                  << dispersed::average_alignment_length(oracle) << '\n';
    }

    std::vector<int> working_sequence = dna.sequence;
    for (int family_number = 1; family_number <= params.families_to_find; ++family_number) {
        std::cout << "\n=== Search family " << family_number << " ===\n";
        dispersed::RunResult best = dispersed::find_family(working_sequence, params, rng);

        std::cout << "\nBest discovered family " << family_number << ":\n"
                  << "restart=" << best.restart
                  << ", iteration=" << best.iteration
                  << ", hits=" << best.search.alignments.size()
                  << ", meanZ=" << std::fixed << std::setprecision(2) << best.search.mean_z
                  << ", avgLen=" << std::setprecision(1)
                  << dispersed::average_alignment_length(best.search)
                  << ", quality=" << std::setprecision(3)
                  << dispersed::family_quality(best.search, params)
                  << '\n';

        std::vector<int> by_family = dispersed::count_planted_overlaps_by_family(
            best.search, dna.repeats, params.planted_families);
        std::cout << "overlaps by planted family=[";
        for (int i = 0; i < params.planted_families; ++i) {
            if (i) std::cout << ", ";
            std::cout << by_family[i] << " / " << params.planted_repeats;
        }
        std::cout << "]\n";

        dispersed::print_alignment_summary(best.search, 8);
        dispersed::mask_alignments(working_sequence, best.search);
    }
}
