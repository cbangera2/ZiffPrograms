#include <metal_stdlib>

using namespace metal;

constant uint kMaxNeighbors = 128;

struct KernelParams {
    uint trial_count;
    uint max_cluster;
    uint hash_capacity;
    uint neighbor_count;
    float probability;
    uint seed;
    uint batch_seed;
    uint reserved;
};

struct TrialResult {
    uint final_size;
    uint growth_sites;
    uint exact;
    uint capped;
    uint invalid;
    uint max_abs_x;
    uint max_abs_y;
    uint reserved;
};

inline uint mix_uint(uint value) {
    value ^= value >> 16;
    value *= 0x7feb352du;
    value ^= value >> 15;
    value *= 0x846ca68bu;
    value ^= value >> 16;
    return value;
}

// This is a per-trial counter stream, not Ziff's FourTap stream. The stream
// distinction is intentional: the GPU path is validated distributionally
// against the CPU FourTap reference before it can be used for science.
inline uint next_random(thread uint &state) {
    state += 0x9e3779b9u;
    return mix_uint(state);
}

inline float next_uniform(thread uint &state) {
    // Keep the value strictly below one even after conversion to float, so a
    // Fisher-Yates index can never equal the remaining-list length.
    return float(next_random(state) >> 8) * (1.0f / 16777216.0f);
}

inline uint sample_binomial_tail(
    float random_value,
    device const float *tail,
    uint neighbor_count) {
    uint count = 0;
    while (count < neighbor_count && random_value < tail[count]) {
        ++count;
    }
    return count;
}

inline uint hash_coordinate(int2 coordinate) {
    uint x = uint(coordinate.x);
    uint y = uint(coordinate.y);
    uint value = x * 0x9e3779b1u ^ y * 0x85ebca6bu;
    value ^= value >> 16;
    value *= 0x7feb352du;
    value ^= value >> 15;
    return value;
}

// Return 0 when the coordinate was already present, 1 when it was inserted,
// and 2 when the fixed-capacity table is full.
inline uint visit_or_insert(
    device uint2 *keys,
    device uchar *used,
    uint base,
    uint capacity,
    int2 coordinate) {
    const uint mask = capacity - 1;
    const uint encoded_x = uint(coordinate.x);
    const uint encoded_y = uint(coordinate.y);
    uint slot = hash_coordinate(coordinate) & mask;
    for (uint probe = 0; probe < capacity; ++probe) {
        const uint index = base + slot;
        if (used[index] == 0) {
            keys[index] = uint2(encoded_x, encoded_y);
            used[index] = 1;
            return 1;
        }
        if (keys[index].x == encoded_x && keys[index].y == encoded_y) {
            return 0;
        }
        slot = (slot + 1) & mask;
    }
    return 2;
}

inline uint size_bin(uint size) {
    uint bin = 0;
    while (size > 1) {
        size >>= 1;
        ++bin;
    }
    return bin;
}

inline bool coordinate_add_overflow(int left, int right) {
    if (right > 0) {
        return left > 2147483647 - right;
    }
    if (right < 0) {
        return left < (-2147483647 - 1) - right;
    }
    return false;
}

inline uint absolute_coordinate(int value) {
    // Avoid negating INT_MIN directly.
    return value < 0 ? uint(-(value + 1)) + 1u : uint(value);
}

kernel void percolation_kernel(
    constant KernelParams &params [[buffer(0)]],
    device const int2 *base_neighbors [[buffer(1)]],
    device const float *tail [[buffer(2)]],
    device int2 *frontier [[buffer(3)]],
    device uint2 *visited_keys [[buffer(4)]],
    device uchar *visited_used [[buffer(5)]],
    device TrialResult *results [[buffer(6)]],
    uint trial [[thread_position_in_grid]]) {
    if (trial >= params.trial_count
        || params.neighbor_count > kMaxNeighbors
        || params.max_cluster == 0
        || params.hash_capacity == 0) {
        return;
    }

    int2 local_neighbors[kMaxNeighbors];
    for (uint index = 0; index < params.neighbor_count; ++index) {
        local_neighbors[index] = base_neighbors[index];
    }

    TrialResult result = {};
    const uint frontier_base = trial * params.max_cluster;
    const uint visited_base = trial * params.hash_capacity;
    uint state = mix_uint(
        params.seed ^ (trial + 1u) * 0x9e3779b9u ^ params.batch_seed);

    uint frontier_size = 1;
    uint cursor = 0;
    frontier[frontier_base] = int2(0, 0);
    const uint root_status = visit_or_insert(
        visited_keys, visited_used, visited_base, params.hash_capacity,
        int2(0, 0));
    if (root_status == 2) {
        result.invalid = 1;
        result.final_size = 1;
        results[trial] = result;
        return;
    }

    bool capped = false;
    bool invalid = false;
    while (cursor < frontier_size) {
        const int2 site = frontier[frontier_base + cursor];
        ++cursor;
        ++result.growth_sites;

        // Match CPU v2: one site-level uniform is reused for every tail
        // comparison. Redrawing inside this loop changes the model.
        const uint selected_count = sample_binomial_tail(
            next_uniform(state), tail, params.neighbor_count);
        uint open_count = 0;
        while (open_count < selected_count) {
            const uint remaining = params.neighbor_count - open_count;
            const uint selected = open_count + uint(
                next_uniform(state) * float(remaining));
            const int2 old_offset = local_neighbors[open_count];
            local_neighbors[open_count] = local_neighbors[selected];
            local_neighbors[selected] = old_offset;

            const int2 candidate_offset = local_neighbors[open_count];
            if (coordinate_add_overflow(site.x, candidate_offset.x)
                || coordinate_add_overflow(site.y, candidate_offset.y)) {
                invalid = true;
                break;
            }
            const int2 candidate = site + candidate_offset;
            const uint visit_status = visit_or_insert(
                visited_keys, visited_used, visited_base, params.hash_capacity,
                candidate);
            if (visit_status == 2) {
                invalid = true;
                break;
            }
            if (visit_status == 1) {
                if (frontier_size >= params.max_cluster) {
                    capped = true;
                    break;
                }
                frontier[frontier_base + frontier_size] = candidate;
                ++frontier_size;
                const uint abs_x = absolute_coordinate(candidate.x);
                const uint abs_y = absolute_coordinate(candidate.y);
                result.max_abs_x = max(result.max_abs_x, abs_x);
                result.max_abs_y = max(result.max_abs_y, abs_y);
            }
            ++open_count;
        }

        if (capped || invalid) {
            break;
        }
    }

    result.final_size = frontier_size;
    result.capped = capped ? 1 : 0;
    result.invalid = invalid ? 1 : 0;
    result.exact = (!capped && !invalid) ? 1 : 0;
    results[trial] = result;
}
