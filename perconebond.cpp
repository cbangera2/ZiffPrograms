#include <algorithm>
#include <atomic>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <thread>
#include <vector>

#include "FourTapGen.h"
#include "BinomialTail.h"
#include "GenerationSet.h"

#ifndef RUNSMAX
#define RUNSMAX 2000000000ULL
#endif
#ifndef PRINTFREQ
#define PRINTFREQ 1048575ULL
#endif
#ifndef OUTFILE
#define OUTFILE "perconebondNP30"
#endif
#ifndef PROB
#define PROB 0.023011935
#endif
#ifndef R2
#define R2 18
#endif
#ifndef MAX
#define MAX 131072ULL
#endif
#ifndef SEED
#define SEED 301
#endif

struct Offset {
    std::int32_t x;
    std::int32_t y;
};

struct Coordinate {
    std::int32_t x;
    std::int32_t y;
};

struct RunStats {
    explicit RunStats(std::size_t neighbor_count)
        : size_bins(64, 0),
          degree_counts(neighbor_count + 1, 0) {}

    std::uint64_t completed_runs = 0;
    std::uint64_t exact_runs = 0;
    std::uint64_t capped_runs = 0;
    std::uint64_t invalid_coordinate_runs = 0;
    std::uint64_t interrupted_sites = 0;
    std::uint64_t growth_sites = 0;
    std::int64_t maximum_absolute_x = 0;
    std::int64_t maximum_absolute_y = 0;
    std::vector<std::uint64_t> size_bins;
    std::vector<std::uint64_t> degree_counts;
};

static std::uint64_t pack_coordinate(std::int32_t x, std::int32_t y) {
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(x)) << 32)
         | static_cast<std::uint32_t>(y);
}

static unsigned int size_bin(std::size_t size) {
    unsigned int bin = 0;
    while (size > 1) {
        size >>= 1;
        ++bin;
    }
    return bin;
}

static double uniform(FourTap &rng) {
    return static_cast<double>(rng())
         / static_cast<double>(FourTap::max());
}

static bool parse_u64(const char *text, std::uint64_t &value) {
    char *end = nullptr;
    errno = 0;
    const unsigned long long parsed = std::strtoull(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0') {
        return false;
    }
    value = static_cast<std::uint64_t>(parsed);
    return true;
}

static bool parse_double(const char *text, double &value) {
    char *end = nullptr;
    errno = 0;
    const double parsed = std::strtod(text, &end);
    if (errno != 0 || end == text || *end != '\0') {
        return false;
    }
    value = parsed;
    return true;
}

static void usage(const char *program) {
    std::fprintf(
        stderr,
        "Usage: %s [--runs N] [--prob P] [--seed N] [--r2 N] "
        "[--max-cluster N] [--threads N] [--print-every N] "
        "[--outfile PATH]\n",
        program);
}

static std::uint32_t stream_seed(std::uint32_t base_seed,
                                 std::uint64_t worker) {
    if (worker == 0) {
        return base_seed;
    }
    std::uint64_t value = static_cast<std::uint64_t>(base_seed)
        + worker * UINT64_C(0x9e3779b97f4a7c15);
    value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);
    value ^= value >> 31;
    // The historical seeding recurrence expects a positive value below 2^31.
    return static_cast<std::uint32_t>(value % UINT64_C(2147483646)) + 1U;
}

static void merge_stats(RunStats &total, const RunStats &part) {
    total.completed_runs += part.completed_runs;
    total.exact_runs += part.exact_runs;
    total.capped_runs += part.capped_runs;
    total.invalid_coordinate_runs += part.invalid_coordinate_runs;
    total.interrupted_sites += part.interrupted_sites;
    total.growth_sites += part.growth_sites;
    total.maximum_absolute_x = std::max(total.maximum_absolute_x,
                                        part.maximum_absolute_x);
    total.maximum_absolute_y = std::max(total.maximum_absolute_y,
                                        part.maximum_absolute_y);
    for (std::size_t i = 0; i < total.size_bins.size(); ++i) {
        total.size_bins[i] += part.size_bins[i];
    }
    for (std::size_t i = 0; i < total.degree_counts.size(); ++i) {
        total.degree_counts[i] += part.degree_counts[i];
    }
}

static RunStats run_trials(
    std::uint64_t run_count,
    std::size_t max_cluster,
    std::uint32_t seed,
    const std::vector<Offset> &base_neighbors,
    const std::vector<long double> &tail,
    std::atomic<std::uint64_t> *global_progress,
    std::uint64_t print_every) {
    const std::size_t z = base_neighbors.size();
    RunStats stats(z);
    // The old randinit() printed state words without consuming them. Keep
    // that stream position while avoiding the legacy I/O.
    FourTap rng(seed, 100001, false, false);
    GenerationSet visit(max_cluster);
    std::vector<Offset> neighbors = base_neighbors;
    std::vector<Coordinate> frontier;
    frontier.reserve(max_cluster);

    for (std::uint64_t run = 0; run < run_count; ++run) {
        visit.clear();
        frontier.clear();
        frontier.push_back(Coordinate{0, 0});
        visit.insert_if_absent(pack_coordinate(0, 0));

        std::size_t cursor = 0;
        bool capped = false;
        bool invalid_coordinate = false;

        while (cursor < frontier.size()) {
            const Coordinate site = frontier[cursor++];
            ++stats.growth_sites;

            // Invert the cumulative binomial tail with one uniform variate.
            // Re-drawing here would sample a different sequential process and
            // makes the growth subcritical relative to the historical model.
            const std::size_t selected_count = sample_binomial_tail(
                uniform(rng), tail);
            std::size_t open_count = 0;
            while (open_count < selected_count) {
                const std::size_t remaining = z - open_count;
                const std::size_t selected = open_count
                    + static_cast<std::size_t>(remaining * uniform(rng));
                const Offset offset = neighbors[open_count];
                neighbors[open_count] = neighbors[selected];
                neighbors[selected] = offset;

                const std::int64_t candidate_x =
                    static_cast<std::int64_t>(site.x) + neighbors[open_count].x;
                const std::int64_t candidate_y =
                    static_cast<std::int64_t>(site.y) + neighbors[open_count].y;
                if (candidate_x < std::numeric_limits<std::int32_t>::min()
                    || candidate_x > std::numeric_limits<std::int32_t>::max()
                    || candidate_y < std::numeric_limits<std::int32_t>::min()
                    || candidate_y > std::numeric_limits<std::int32_t>::max()) {
                    invalid_coordinate = true;
                    break;
                }

                const std::int32_t x = static_cast<std::int32_t>(candidate_x);
                const std::int32_t y = static_cast<std::int32_t>(candidate_y);
                const std::uint64_t key = pack_coordinate(x, y);
                if (!visit.contains(key)) {
                    if (frontier.size() >= max_cluster) {
                        capped = true;
                        break;
                    }
                    visit.insert_if_absent(key);
                    frontier.push_back(Coordinate{x, y});
                    const std::int64_t abs_x = x < 0
                        ? -static_cast<std::int64_t>(x)
                        : static_cast<std::int64_t>(x);
                    const std::int64_t abs_y = y < 0
                        ? -static_cast<std::int64_t>(y)
                        : static_cast<std::int64_t>(y);
                    stats.maximum_absolute_x = std::max(
                        stats.maximum_absolute_x, abs_x);
                    stats.maximum_absolute_y = std::max(
                        stats.maximum_absolute_y, abs_y);
                }
                ++open_count;
            }

            if (capped || invalid_coordinate) {
                ++stats.interrupted_sites;
                break;
            }
            ++stats.degree_counts[open_count];
        }

        ++stats.completed_runs;
        if (invalid_coordinate) {
            ++stats.invalid_coordinate_runs;
        } else if (capped) {
            ++stats.capped_runs;
        } else {
            ++stats.exact_runs;
        }
        ++stats.size_bins[size_bin(frontier.size())];

        if (global_progress != nullptr) {
            const std::uint64_t completed =
                global_progress->fetch_add(1) + 1;
            if (print_every != 0 && completed % print_every == 0) {
                std::fprintf(stderr, "completed_runs %llu\n",
                    static_cast<unsigned long long>(completed));
            }
        }
    }
    return stats;
}

int main(int argc, char **argv) {
    std::uint64_t run_limit = static_cast<std::uint64_t>(RUNSMAX);
    std::uint64_t max_cluster_value = static_cast<std::uint64_t>(MAX);
    std::uint64_t print_every = static_cast<std::uint64_t>(PRINTFREQ);
    std::uint64_t seed_value = static_cast<std::uint64_t>(SEED);
    std::uint64_t radius_squared = static_cast<std::uint64_t>(R2);
    std::uint64_t thread_count_value = 1;
    double probability = PROB;
    std::string output_path = OUTFILE;

    for (int arg = 1; arg < argc; ++arg) {
        const char *option = argv[arg];
        if (std::strcmp(option, "--help") == 0) {
            usage(argv[0]);
            return 0;
        }
        if (arg + 1 >= argc) {
            std::fprintf(stderr, "Missing value for %s\n", option);
            usage(argv[0]);
            return 2;
        }

        const char *value = argv[++arg];
        std::uint64_t parsed_integer = 0;
        if (std::strcmp(option, "--runs") == 0) {
            if (!parse_u64(value, parsed_integer)) {
                std::fprintf(stderr, "Invalid --runs value: %s\n", value);
                return 2;
            }
            run_limit = parsed_integer;
        } else if (std::strcmp(option, "--prob") == 0) {
            if (!parse_double(value, probability)) {
                std::fprintf(stderr, "Invalid --prob value: %s\n", value);
                return 2;
            }
        } else if (std::strcmp(option, "--seed") == 0) {
            if (!parse_u64(value, parsed_integer)
                || parsed_integer == 0
                || parsed_integer >= UINT64_C(2147483648)) {
                std::fprintf(stderr, "Invalid --seed value: %s\n", value);
                return 2;
            }
            seed_value = parsed_integer;
        } else if (std::strcmp(option, "--r2") == 0) {
            if (!parse_u64(value, parsed_integer)) {
                std::fprintf(stderr, "Invalid --r2 value: %s\n", value);
                return 2;
            }
            radius_squared = parsed_integer;
        } else if (std::strcmp(option, "--max-cluster") == 0) {
            if (!parse_u64(value, parsed_integer) || parsed_integer == 0) {
                std::fprintf(stderr, "Invalid --max-cluster value: %s\n", value);
                return 2;
            }
            max_cluster_value = parsed_integer;
        } else if (std::strcmp(option, "--threads") == 0) {
            if (!parse_u64(value, parsed_integer) || parsed_integer == 0) {
                std::fprintf(stderr, "Invalid --threads value: %s\n", value);
                return 2;
            }
            thread_count_value = parsed_integer;
        } else if (std::strcmp(option, "--print-every") == 0) {
            if (!parse_u64(value, parsed_integer)) {
                std::fprintf(stderr, "Invalid --print-every value: %s\n", value);
                return 2;
            }
            print_every = parsed_integer;
        } else if (std::strcmp(option, "--outfile") == 0) {
            output_path = value;
        } else {
            std::fprintf(stderr, "Unknown option: %s\n", option);
            usage(argv[0]);
            return 2;
        }
    }

    if (probability < 0.0 || probability > 1.0) {
        std::fprintf(stderr, "--prob must be in [0, 1]\n");
        return 2;
    }
    if (max_cluster_value == 0
        || max_cluster_value > std::numeric_limits<std::size_t>::max()) {
        std::fprintf(stderr, "--max-cluster is invalid for this platform\n");
        return 2;
    }
    if (thread_count_value > std::numeric_limits<std::size_t>::max()) {
        std::fprintf(stderr, "--threads is too large for this platform\n");
        return 2;
    }
    if (radius_squared > static_cast<std::uint64_t>(
            std::numeric_limits<std::int32_t>::max())) {
        std::fprintf(stderr, "--r2 is too large\n");
        return 2;
    }

    const int max_radius = static_cast<int>(std::sqrt(
        static_cast<double>(radius_squared))) + 1;
    std::vector<Offset> neighbors;
    for (int x = -max_radius; x <= max_radius; ++x) {
        for (int y = -max_radius; y <= max_radius; ++y) {
            const int distance_squared = x * x + y * y;
            if (distance_squared != 0
                && distance_squared <= static_cast<int>(radius_squared)) {
                neighbors.push_back(Offset{
                    static_cast<std::int32_t>(x),
                    static_cast<std::int32_t>(y)});
            }
        }
    }

    const std::size_t z = neighbors.size();
    std::vector<long double> tail(z + 1, 0.0L);
    if (probability == 1.0) {
        for (std::size_t i = 0; i < z; ++i) {
            tail[i] = 1.0L;
        }
    } else if (probability > 0.0 && z > 0) {
        const long double p = probability;
        const long double q = 1.0L - p;
        long double probability_mass = std::pow(q, static_cast<int>(z));
        long double cumulative = probability_mass;
        tail[0] = std::max(0.0L, 1.0L - cumulative);
        for (std::size_t i = 1; i <= z; ++i) {
            probability_mass *= p / q
                * static_cast<long double>(z - i + 1)
                / static_cast<long double>(i);
            cumulative += probability_mass;
            tail[i] = i == z
                ? 0.0L
                : std::max(0.0L, 1.0L - cumulative);
        }
    }

    const std::uint32_t seed = static_cast<std::uint32_t>(seed_value);
    const std::size_t requested_threads = static_cast<std::size_t>(
        thread_count_value);
    const std::size_t worker_count = run_limit == 0
        ? 1
        : std::min<std::size_t>(requested_threads,
            static_cast<std::size_t>(run_limit));
    std::atomic<std::uint64_t> global_progress(0);
    std::vector<RunStats> partial;
    partial.reserve(worker_count);
    for (std::size_t worker = 0; worker < worker_count; ++worker) {
        partial.push_back(RunStats(z));
    }

    std::vector<std::thread> workers;
    workers.reserve(worker_count);
    for (std::size_t worker = 0; worker < worker_count; ++worker) {
        const std::uint64_t begin = run_limit * worker / worker_count;
        const std::uint64_t end = run_limit * (worker + 1) / worker_count;
        const std::uint64_t count = end - begin;
        workers.emplace_back([&, worker, count]() {
            partial[worker] = run_trials(
                count,
                static_cast<std::size_t>(max_cluster_value),
                stream_seed(seed, worker),
                neighbors,
                tail,
                &global_progress,
                print_every);
        });
    }
    for (std::thread &worker : workers) {
        worker.join();
    }

    RunStats total(z);
    for (const RunStats &part : partial) {
        merge_stats(total, part);
    }

    auto write_report = [&](FILE *output) {
        std::fprintf(output,
            "# perconebond infinite-lattice growth\n"
            "probability %.17g\n"
            "runs %llu\n"
            "seed %u\n"
            "threads %zu\n"
            "model infinite_lattice\n"
            "stream_policy worker0_base_seed_workerN_splitmix64_seeded\n"
            "implementation_version cpu-v2-20260731\n"
            "r2 %llu\n"
            "z %llu\n"
            "max_cluster %llu\n"
            "exact_runs %llu\n"
            "capped_runs %llu\n"
            "invalid_coordinate_runs %llu\n"
            "interrupted_sites %llu\n"
            "growth_sites %llu\n"
            "max_abs_x %lld\n"
            "max_abs_y %lld\n",
            probability,
            static_cast<unsigned long long>(total.completed_runs),
            seed,
            worker_count,
            static_cast<unsigned long long>(radius_squared),
            static_cast<unsigned long long>(z),
            static_cast<unsigned long long>(max_cluster_value),
            static_cast<unsigned long long>(total.exact_runs),
            static_cast<unsigned long long>(total.capped_runs),
            static_cast<unsigned long long>(total.invalid_coordinate_runs),
            static_cast<unsigned long long>(total.interrupted_sites),
            static_cast<unsigned long long>(total.growth_sites),
            static_cast<long long>(total.maximum_absolute_x),
            static_cast<long long>(total.maximum_absolute_y));
        std::fprintf(output, "# size_bin count\n");
        for (std::size_t i = 0; i < total.size_bins.size(); ++i) {
            if (total.size_bins[i] != 0) {
                std::fprintf(output, "%zu %llu\n", i,
                    static_cast<unsigned long long>(total.size_bins[i]));
            }
        }
        std::fprintf(output, "# open_neighbor_count count\n");
        for (std::size_t i = 0; i < total.degree_counts.size(); ++i) {
            if (total.degree_counts[i] != 0) {
                std::fprintf(output, "%zu %llu\n", i,
                    static_cast<unsigned long long>(total.degree_counts[i]));
            }
        }
    };

    write_report(stdout);
    if (!output_path.empty()) {
        FILE *output = std::fopen(output_path.c_str(), "w");
        if (output == nullptr) {
            std::fprintf(stderr, "Unable to open output file %s\n",
                output_path.c_str());
            return 1;
        }
        write_report(output);
        std::fclose(output);
    }
    return 0;
}
