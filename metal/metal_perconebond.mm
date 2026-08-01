#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

namespace {

constexpr std::uint32_t kMaxNeighbors = 128;
constexpr double kDefaultProbability = 0.023011935;

struct KernelParams {
    std::uint32_t trial_count;
    std::uint32_t max_cluster;
    std::uint32_t hash_capacity;
    std::uint32_t neighbor_count;
    float probability;
    std::uint32_t seed;
    std::uint32_t batch_seed;
    std::uint32_t reserved;
};

struct TrialResult {
    std::uint32_t final_size;
    std::uint32_t growth_sites;
    std::uint32_t exact;
    std::uint32_t capped;
    std::uint32_t invalid;
    std::uint32_t max_abs_x;
    std::uint32_t max_abs_y;
    std::uint32_t reserved;
};

static_assert(sizeof(KernelParams) == 32, "Metal parameter layout changed");
static_assert(sizeof(TrialResult) == 32, "Metal result layout changed");

struct Offset {
    std::int32_t x;
    std::int32_t y;
};

static_assert(sizeof(Offset) == 8, "Metal offset layout changed");

struct Options {
    std::uint64_t runs = 4096;
    std::uint64_t batch_size = 1024;
    double probability = kDefaultProbability;
    std::uint32_t seed = 301;
    std::uint32_t r2 = 18;
    std::uint32_t max_cluster = 2048;
    std::uint32_t requested_threads = 1;
    std::uint32_t threadgroup_size = 0;
    std::string library = "metal/build-metal/percolation.metallib";
    std::string outfile;
    bool show_help = false;
};

void usage(const char *program) {
    std::fprintf(
        stderr,
        "Usage: %s [--runs N] [--batch-size N] [--prob P] [--seed N] "
        "[--r2 N] [--max-cluster N] [--threads N] [--library PATH] "
        "[--threadgroup-size N] [--print-every N] [--outfile PATH]\n"
        "\n"
        "One GPU thread owns one independent bounded cluster trial. "
        "--threads is accepted for CPU CLI compatibility and is ignored.\n",
        program);
}

bool parse_u64(const char *text, std::uint64_t &value) {
    char *end = nullptr;
    const unsigned long long parsed = std::strtoull(text, &end, 10);
    if (end == text || *end != '\0') {
        return false;
    }
    value = static_cast<std::uint64_t>(parsed);
    return true;
}

bool parse_double(const char *text, double &value) {
    char *end = nullptr;
    const double parsed = std::strtod(text, &end);
    if (end == text || *end != '\0' || !std::isfinite(parsed)) {
        return false;
    }
    value = parsed;
    return true;
}

bool parse_options(int argc, char **argv, Options &options) {
    for (int index = 1; index < argc; ++index) {
        const char *argument = argv[index];
        if (std::strcmp(argument, "--help") == 0) {
            options.show_help = true;
            return true;
        }
        if (index + 1 >= argc) {
            std::fprintf(stderr, "Missing value for %s\n", argument);
            return false;
        }
        const char *value = argv[++index];
        std::uint64_t integer = 0;
        if (std::strcmp(argument, "--runs") == 0) {
            if (!parse_u64(value, options.runs)) {
                std::fprintf(stderr, "Invalid --runs value: %s\n", value);
                return false;
            }
        } else if (std::strcmp(argument, "--batch-size") == 0) {
            if (!parse_u64(value, options.batch_size)) {
                std::fprintf(stderr, "Invalid --batch-size value: %s\n", value);
                return false;
            }
        } else if (std::strcmp(argument, "--prob") == 0) {
            if (!parse_double(value, options.probability)) {
                std::fprintf(stderr, "Invalid --prob value: %s\n", value);
                return false;
            }
        } else if (std::strcmp(argument, "--seed") == 0) {
            if (!parse_u64(value, integer) || integer == 0
                || integer > std::numeric_limits<std::uint32_t>::max()) {
                std::fprintf(stderr, "Invalid --seed value: %s\n", value);
                return false;
            }
            options.seed = static_cast<std::uint32_t>(integer);
        } else if (std::strcmp(argument, "--r2") == 0) {
            if (!parse_u64(value, integer)
                || integer > std::numeric_limits<std::uint32_t>::max()) {
                std::fprintf(stderr, "Invalid --r2 value: %s\n", value);
                return false;
            }
            options.r2 = static_cast<std::uint32_t>(integer);
        } else if (std::strcmp(argument, "--max-cluster") == 0) {
            if (!parse_u64(value, integer) || integer == 0
                || integer > std::numeric_limits<std::uint32_t>::max()) {
                std::fprintf(stderr, "Invalid --max-cluster value: %s\n", value);
                return false;
            }
            options.max_cluster = static_cast<std::uint32_t>(integer);
        } else if (std::strcmp(argument, "--threads") == 0) {
            if (!parse_u64(value, integer) || integer == 0
                || integer > std::numeric_limits<std::uint32_t>::max()) {
                std::fprintf(stderr, "Invalid --threads value: %s\n", value);
                return false;
            }
            options.requested_threads = static_cast<std::uint32_t>(integer);
        } else if (std::strcmp(argument, "--threadgroup-size") == 0) {
            if (!parse_u64(value, integer) || integer == 0
                || integer > std::numeric_limits<std::uint32_t>::max()) {
                std::fprintf(stderr, "Invalid --threadgroup-size value: %s\n", value);
                return false;
            }
            options.threadgroup_size = static_cast<std::uint32_t>(integer);
        } else if (std::strcmp(argument, "--library") == 0) {
            options.library = value;
        } else if (std::strcmp(argument, "--outfile") == 0) {
            options.outfile = value;
        } else if (std::strcmp(argument, "--print-every") == 0) {
            // Accepted so the Metal executable can be used with the CPU
            // experiment harness. Progress printing is intentionally omitted
            // because one command buffer represents one bounded batch.
            if (!parse_u64(value, integer)) {
                std::fprintf(stderr, "Invalid --print-every value: %s\n", value);
                return false;
            }
        } else {
            std::fprintf(stderr, "Unknown option: %s\n", argument);
            usage(argv[0]);
            return false;
        }
    }
    if (options.runs == 0 || options.batch_size == 0
        || options.probability < 0.0 || options.probability > 1.0) {
        std::fprintf(stderr, "runs/batch-size must be positive and prob in [0,1]\n");
        return false;
    }
    return true;
}

std::uint32_t next_power_of_two(std::uint32_t value) {
    if (value == 0) {
        return 0;
    }
    std::uint32_t result = 1;
    while (result < value) {
        if (result > std::numeric_limits<std::uint32_t>::max() / 2) {
            return 0;
        }
        result <<= 1;
    }
    return result;
}

std::uint32_t mix_uint(std::uint32_t value) {
    value ^= value >> 16;
    value *= 0x7feb352du;
    value ^= value >> 15;
    value *= 0x846ca68bu;
    value ^= value >> 16;
    return value;
}

std::vector<Offset> make_neighbors(std::uint32_t radius_squared) {
    const int max_radius = static_cast<int>(std::sqrt(
        static_cast<double>(radius_squared))) + 1;
    std::vector<Offset> neighbors;
    for (int x = -max_radius; x <= max_radius; ++x) {
        for (int y = -max_radius; y <= max_radius; ++y) {
            const std::int64_t signed_x = x;
            const std::int64_t signed_y = y;
            const std::uint64_t distance_squared = static_cast<std::uint64_t>(
                signed_x * signed_x + signed_y * signed_y);
            if (distance_squared != 0 && distance_squared <= radius_squared) {
                neighbors.push_back(Offset{
                    static_cast<std::int32_t>(x),
                    static_cast<std::int32_t>(y)});
            }
        }
    }
    return neighbors;
}

std::vector<float> make_tail(std::size_t neighbor_count, double probability) {
    std::vector<float> tail(neighbor_count + 1, 0.0f);
    if (probability == 1.0) {
        for (std::size_t index = 0; index < neighbor_count; ++index) {
            tail[index] = 1.0f;
        }
        return tail;
    }
    if (probability == 0.0 || neighbor_count == 0) {
        return tail;
    }
    const long double p = probability;
    const long double q = 1.0L - p;
    long double mass = std::pow(q, static_cast<int>(neighbor_count));
    long double cumulative = mass;
    tail[0] = static_cast<float>(std::max(0.0L, 1.0L - cumulative));
    for (std::size_t index = 1; index <= neighbor_count; ++index) {
        mass *= p / q
            * static_cast<long double>(neighbor_count - index + 1)
            / static_cast<long double>(index);
        cumulative += mass;
        tail[index] = index == neighbor_count
            ? 0.0f
            : static_cast<float>(std::max(0.0L, 1.0L - cumulative));
    }
    return tail;
}

std::size_t checked_product(std::size_t left, std::size_t right,
                            const char *label) {
    if (left != 0 && right > std::numeric_limits<std::size_t>::max() / left) {
        std::fprintf(stderr, "Buffer size overflow for %s\n", label);
        std::exit(2);
    }
    return left * right;
}

id<MTLBuffer> make_buffer(id<MTLDevice> device, std::size_t length,
                          const char *label) {
    id<MTLBuffer> buffer = [device newBufferWithLength:length
        options:MTLResourceStorageModeShared];
    if (buffer == nil) {
        std::fprintf(stderr, "Metal could not allocate %s (%zu bytes)\n",
                     label, length);
    }
    return buffer;
}

const char *status_name(MTLCommandBufferStatus status) {
    switch (status) {
        case MTLCommandBufferStatusCompleted: return "completed";
        case MTLCommandBufferStatusError: return "error";
        case MTLCommandBufferStatusScheduled: return "scheduled";
        case MTLCommandBufferStatusCommitted: return "committed";
        case MTLCommandBufferStatusNotEnqueued: return "not_enqueued";
        case MTLCommandBufferStatusEnqueued: return "enqueued";
    }
    return "unknown";
}

unsigned int size_bin(std::uint32_t size) {
    unsigned int bin = 0;
    while (size > 1) {
        size >>= 1;
        ++bin;
    }
    return bin;
}

int run(const Options &options) {
    id<MTLDevice> device = MTLCreateSystemDefaultDevice();
    if (device == nil) {
        std::fprintf(stderr, "No Metal device is available.\n");
        return 2;
    }

    NSError *error = nil;
    NSString *library_path = [NSString stringWithUTF8String:options.library.c_str()];
    id<MTLLibrary> library = [device newLibraryWithURL:
        [NSURL fileURLWithPath:library_path] error:&error];
    if (library == nil) {
        std::fprintf(stderr, "Could not load Metal library %s: %s\n",
                     options.library.c_str(),
                     error.localizedDescription.UTF8String);
        return 2;
    }
    id<MTLFunction> function = [library newFunctionWithName:@"percolation_kernel"];
    if (function == nil) {
        std::fprintf(stderr, "Metal library has no percolation_kernel function.\n");
        return 2;
    }
    id<MTLComputePipelineState> pipeline =
        [device newComputePipelineStateWithFunction:function error:&error];
    if (pipeline == nil) {
        std::fprintf(stderr, "Could not create Metal pipeline: %s\n",
                     error.localizedDescription.UTF8String);
        return 2;
    }
    const NSUInteger threadgroup_width = options.threadgroup_size == 0
        ? std::min<NSUInteger>(pipeline.threadExecutionWidth * 4,
                               pipeline.maxTotalThreadsPerThreadgroup)
        : static_cast<NSUInteger>(options.threadgroup_size);
    if (threadgroup_width == 0
        || threadgroup_width > pipeline.maxTotalThreadsPerThreadgroup) {
        std::fprintf(stderr,
            "Threadgroup size %zu exceeds Metal limit %zu.\n",
            threadgroup_width, pipeline.maxTotalThreadsPerThreadgroup);
        return 2;
    }

    const std::vector<Offset> neighbors = make_neighbors(options.r2);
    if (neighbors.empty() || neighbors.size() > kMaxNeighbors) {
        std::fprintf(stderr, "Neighbor count %zu is outside the Metal limit 1..%u.\n",
                     neighbors.size(), kMaxNeighbors);
        return 2;
    }
    const std::vector<float> tail = make_tail(neighbors.size(), options.probability);
    const std::uint32_t hash_capacity = next_power_of_two(
        options.max_cluster > std::numeric_limits<std::uint32_t>::max() / 2
            ? 0
            : options.max_cluster * 2);
    if (hash_capacity == 0) {
        std::fprintf(stderr, "Could not choose a hash capacity.\n");
        return 2;
    }

    const std::uint64_t batch_limit = std::min<std::uint64_t>(
        options.batch_size, std::numeric_limits<std::uint32_t>::max());
    if (batch_limit == 0) {
        std::fprintf(stderr, "batch-size is too large or zero.\n");
        return 2;
    }
    const std::size_t batch_count = static_cast<std::size_t>(batch_limit);
    if (batch_count > std::numeric_limits<std::uint32_t>::max()
        / options.max_cluster
        || batch_count > std::numeric_limits<std::uint32_t>::max()
            / hash_capacity) {
        std::fprintf(stderr,
            "batch-size times cluster/hash capacity exceeds Metal index range.\n");
        return 2;
    }
    const std::size_t frontier_bytes = checked_product(
        checked_product(batch_count, options.max_cluster, "frontier"),
        sizeof(std::uint32_t) * 2, "frontier");
    const std::size_t visited_count = checked_product(
        batch_count, hash_capacity, "visited");
    const std::size_t visited_key_bytes = checked_product(
        visited_count, sizeof(std::uint32_t) * 2, "visited keys");
    const std::size_t visited_word_count = (hash_capacity + 31u) >> 5;
    const std::size_t visited_used_count = checked_product(
        batch_count, visited_word_count, "visited occupancy");
    const std::size_t visited_used_bytes = checked_product(
        visited_used_count, sizeof(std::uint32_t), "visited occupancy");
    const std::size_t result_bytes = checked_product(
        batch_count, sizeof(TrialResult), "results");
    std::fprintf(stderr,
        "Metal device: %s; batch buffers: %.1f MiB\n",
        device.name.UTF8String,
        static_cast<double>(frontier_bytes + visited_key_bytes
            + visited_used_bytes + result_bytes) / (1024.0 * 1024.0));

    id<MTLBuffer> neighbor_buffer = [device newBufferWithBytes:neighbors.data()
        length:neighbors.size() * sizeof(Offset)
        options:MTLResourceStorageModeShared];
    id<MTLBuffer> tail_buffer = [device newBufferWithBytes:tail.data()
        length:tail.size() * sizeof(float)
        options:MTLResourceStorageModeShared];
    id<MTLCommandQueue> queue = [device newCommandQueue];
    if (neighbor_buffer == nil || tail_buffer == nil || queue == nil) {
        std::fprintf(stderr, "Could not allocate Metal inputs or command queue.\n");
        return 2;
    }

    std::vector<std::uint64_t> size_bins(64, 0);
    std::uint64_t completed_runs = 0;
    std::uint64_t exact_runs = 0;
    std::uint64_t capped_runs = 0;
    std::uint64_t invalid_runs = 0;
    std::uint64_t growth_sites = 0;
    std::uint32_t maximum_absolute_x = 0;
    std::uint32_t maximum_absolute_y = 0;
    double gpu_seconds = 0.0;
    const auto host_start = std::chrono::steady_clock::now();

    // Reuse the batch allocations for the whole run. Recreating five Metal
    // buffers for every batch makes short batches disproportionately
    // expensive and prevents the allocator from becoming part of the
    // benchmarked GPU path.
    id<MTLBuffer> params_buffer = make_buffer(
        device, sizeof(KernelParams), "parameters");
    id<MTLBuffer> frontier_buffer = make_buffer(
        device, frontier_bytes, "frontier");
    id<MTLBuffer> visited_key_buffer = make_buffer(
        device, visited_key_bytes, "visited keys");
    id<MTLBuffer> visited_used_buffer = make_buffer(
        device, visited_used_bytes, "visited occupancy");
    id<MTLBuffer> result_buffer = make_buffer(
        device, result_bytes, "results");
    if (params_buffer == nil || frontier_buffer == nil
        || visited_key_buffer == nil || visited_used_buffer == nil
        || result_buffer == nil) {
        return 2;
    }

    std::uint64_t remaining_runs = options.runs;
    std::uint64_t batch_index = 0;
    while (remaining_runs != 0) {
        const std::uint32_t this_batch = static_cast<std::uint32_t>(
            std::min<std::uint64_t>(remaining_runs, batch_limit));

        std::memset(visited_used_buffer.contents, 0, visited_used_bytes);
        KernelParams params{};
        params.trial_count = this_batch;
        params.max_cluster = options.max_cluster;
        params.hash_capacity = hash_capacity;
        params.neighbor_count = static_cast<std::uint32_t>(neighbors.size());
        params.probability = static_cast<float>(options.probability);
        params.seed = options.seed;
        params.batch_seed = mix_uint(
            options.seed ^ static_cast<std::uint32_t>(batch_index));
        *static_cast<KernelParams *>(params_buffer.contents) = params;

        id<MTLCommandBuffer> command_buffer = [queue commandBuffer];
        id<MTLComputeCommandEncoder> encoder = [command_buffer computeCommandEncoder];
        if (command_buffer == nil || encoder == nil) {
            std::fprintf(stderr, "Could not create Metal command encoder.\n");
            return 2;
        }
        [encoder setComputePipelineState:pipeline];
        [encoder setBuffer:params_buffer offset:0 atIndex:0];
        [encoder setBuffer:neighbor_buffer offset:0 atIndex:1];
        [encoder setBuffer:tail_buffer offset:0 atIndex:2];
        [encoder setBuffer:frontier_buffer offset:0 atIndex:3];
        [encoder setBuffer:visited_key_buffer offset:0 atIndex:4];
        [encoder setBuffer:visited_used_buffer offset:0 atIndex:5];
        [encoder setBuffer:result_buffer offset:0 atIndex:6];
        [encoder dispatchThreads:MTLSizeMake(this_batch, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(threadgroup_width, 1, 1)];
        [encoder endEncoding];
        [command_buffer commit];
        [command_buffer waitUntilCompleted];
        if (command_buffer.status != MTLCommandBufferStatusCompleted) {
            std::fprintf(stderr, "Metal command buffer status: %s\n",
                         status_name(command_buffer.status));
            if (command_buffer.error != nil) {
                std::fprintf(stderr, "%s\n",
                    command_buffer.error.localizedDescription.UTF8String);
            }
            return 2;
        }
        if (command_buffer.GPUStartTime > 0.0
            && command_buffer.GPUEndTime >= command_buffer.GPUStartTime) {
            gpu_seconds += command_buffer.GPUEndTime - command_buffer.GPUStartTime;
        }

        const TrialResult *trial_results =
            static_cast<const TrialResult *>(result_buffer.contents);
        for (std::uint32_t trial = 0; trial < this_batch; ++trial) {
            const TrialResult &result = trial_results[trial];
            ++completed_runs;
            exact_runs += result.exact;
            capped_runs += result.capped;
            invalid_runs += result.invalid;
            growth_sites += result.growth_sites;
            maximum_absolute_x = std::max(maximum_absolute_x, result.max_abs_x);
            maximum_absolute_y = std::max(maximum_absolute_y, result.max_abs_y);
            const unsigned int bin = size_bin(result.final_size);
            if (bin >= size_bins.size()) {
                size_bins.resize(bin + 1, 0);
            }
            ++size_bins[bin];
        }
        remaining_runs -= this_batch;
        ++batch_index;
    }

    const double elapsed = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - host_start).count();
    FILE *output = stdout;
    if (!options.outfile.empty()) {
        output = std::fopen(options.outfile.c_str(), "w");
        if (output == nullptr) {
            std::perror(options.outfile.c_str());
            return 2;
        }
    }
    std::fprintf(output,
        "# perconebond Metal batched growth\n"
        "backend metal\n"
        "device %s\n"
        "probability %.17g\n"
        "runs %llu\n"
        "seed %u\n"
        "threads %u\n"
        "gpu_threads_per_trial 1\n"
        "model infinite_lattice\n"
        "rng_policy counter_based_splitmix32_per_trial\n"
        "implementation_version metal-v3-20260801\n"
        "r2 %u\n"
        "z %zu\n"
        "max_cluster %u\n"
        "hash_capacity %u\n"
        "batch_size %llu\n"
        "threadgroup_size %zu\n"
        "thread_execution_width %zu\n"
        "exact_runs %llu\n"
        "capped_runs %llu\n"
        "invalid_coordinate_runs %llu\n"
        "interrupted_sites %llu\n"
        "growth_sites %llu\n"
        "max_abs_x %u\n"
        "max_abs_y %u\n"
        "elapsed_sec %.9f\n"
        "gpu_seconds %.9f\n"
        "trials_per_sec %.3f\n",
        device.name.UTF8String,
        options.probability,
        static_cast<unsigned long long>(completed_runs),
        options.seed,
        options.requested_threads,
        options.r2,
        neighbors.size(),
        options.max_cluster,
        hash_capacity,
        static_cast<unsigned long long>(batch_limit),
        threadgroup_width,
        pipeline.threadExecutionWidth,
        static_cast<unsigned long long>(exact_runs),
        static_cast<unsigned long long>(capped_runs),
        static_cast<unsigned long long>(invalid_runs),
        static_cast<unsigned long long>(capped_runs + invalid_runs),
        static_cast<unsigned long long>(growth_sites),
        maximum_absolute_x,
        maximum_absolute_y,
        elapsed,
        gpu_seconds,
        elapsed > 0.0 ? static_cast<double>(completed_runs) / elapsed : 0.0);
    std::fprintf(output, "# size_bin count\n");
    for (std::size_t index = 0; index < size_bins.size(); ++index) {
        if (size_bins[index] != 0) {
            std::fprintf(output, "%zu %llu\n", index,
                static_cast<unsigned long long>(size_bins[index]));
        }
    }
    if (output != stdout) {
        std::fclose(output);
    }
    return 0;
}

} // namespace

int main(int argc, char **argv) {
    @autoreleasepool {
        Options options;
        if (!parse_options(argc, argv, options)) {
            usage(argv[0]);
            return 2;
        }
        if (options.show_help) {
            usage(argv[0]);
            return 0;
        }
        return run(options);
    }
}
