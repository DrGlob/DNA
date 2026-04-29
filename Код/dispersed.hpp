#pragma once

#include <cstdint>
#include <random>
#include <vector>

namespace dispersed {

constexpr int kAlphabet = 4;
constexpr int kTriplets = 64;
constexpr double kNegInf = -1e100;

enum Base : int { A = 0, T = 1, C = 2, G = 3, N = 4 };

struct Params {
    int sequence_length = 200000;
    int repeat_length = 200;
    int planted_families = 2;
    int planted_repeats = 30;
    int families_to_find = 2;
    int outer_restarts = 6;
    int inner_iterations = 8;
    int window_extra = 50;
    int window_step = 10;
    int seed_kmer_length = 12;
    double min_alignment_fraction = 0.15;
    double mutation_rate = 0.15;
    bool use_kmer_seed = true;
    double z_min = 1.0;
    double z_max = 5.0;
    double gap_open = 35.0;
    double gap_extend = 3.5;
    double k0 = -1.0;
    double r0_scale = 300.0;
    uint32_t seed = 42;
};

struct PlantedRepeat {
    int begin = 0;
    int end = 0;
    int family_id = 0;
    bool reverse_complement = false;
};

struct ArtificialDna {
    std::vector<int> sequence;
    std::vector<std::vector<int>> motifs;
    std::vector<PlantedRepeat> repeats;
};

struct BackgroundStats {
    double mean = 0.0;
    double sigma = 1.0;
};

struct Alignment {
    int begin = 0;
    int end = 0;
    double score = 0.0;
    double z = 0.0;
    std::vector<int> bases;
    std::vector<int> columns;
    std::vector<int> triplet_rows;
};

struct SearchResult {
    std::vector<Alignment> alignments;
    double mean_z = 0.0;
};

struct RunResult {
    std::vector<std::vector<double>> pwm;
    SearchResult search;
    int restart = 0;
    int iteration = 0;
};

char to_char(int b);
int complement(int b);
int triplet_index(const std::vector<int>& s, int pos);

std::vector<double> triplet_probabilities(const std::vector<int>& sequence);
void normalize_pwm(std::vector<std::vector<double>>& pwm,
                   const std::vector<double>& p1,
                   const Params& params);
std::vector<std::vector<double>> random_pwm(int l1,
                                            const std::vector<double>& p1,
                                            const Params& params,
                                            std::mt19937& rng);
std::vector<std::vector<double>> frequent_kmer_pwm(const std::vector<int>& sequence,
                                                   const std::vector<double>& p1,
                                                   const Params& params,
                                                   int* occurrences = nullptr);

std::vector<int> shuffled_dna(const std::vector<int>& sequence, std::mt19937& rng);
std::vector<double> best_end_scores(const std::vector<int>& sequence,
                                    const std::vector<std::vector<double>>& pwm,
                                    const Params& params);
std::vector<double> window_maxima(const std::vector<double>& best_end,
                                  const Params& params);
BackgroundStats background_stats(const std::vector<int>& sequence,
                                 const std::vector<std::vector<double>>& pwm,
                                 const Params& params,
                                 std::mt19937& rng);

Alignment align_window(const std::vector<int>& sequence,
                       const std::vector<std::vector<double>>& pwm,
                       int offset,
                       int length,
                       const Params& params);
SearchResult search_similarities(const std::vector<int>& sequence,
                                 const std::vector<std::vector<double>>& pwm,
                                 const BackgroundStats& stats,
                                 double z_threshold,
                                 const Params& params);

std::vector<std::vector<double>> rebuild_pwm(const SearchResult& search,
                                             int l1,
                                             const std::vector<double>& p1,
                                             const Params& params);

RunResult find_family(const std::vector<int>& sequence,
                      const Params& params,
                      std::mt19937& rng);
double average_alignment_length(const SearchResult& search);
double family_quality(const SearchResult& search, const Params& params);
std::vector<std::vector<double>> planted_pwm(const ArtificialDna& dna,
                                             const std::vector<double>& p1,
                                             const Params& params,
                                             int family_id = -1);

ArtificialDna create_artificial_dna(const Params& params, std::mt19937& rng);
int count_planted_overlaps(const SearchResult& found,
                           const std::vector<PlantedRepeat>& planted);
std::vector<int> count_planted_overlaps_by_family(const SearchResult& found,
                                                  const std::vector<PlantedRepeat>& planted,
                                                  int family_count);
void mask_alignments(std::vector<int>& sequence, const SearchResult& found);
void print_alignment_summary(const SearchResult& search, size_t limit);

} // namespace dispersed
