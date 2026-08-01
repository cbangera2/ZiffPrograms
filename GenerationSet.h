#ifndef ZIFFPROGRAMS_GENERATION_SET_H
#define ZIFFPROGRAMS_GENERATION_SET_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

// A fixed-capacity open-addressing set whose clear operation is O(1).
//
// Growth trials repeatedly create a small visited set. Clearing a large hash
// table for every trial is needlessly expensive; generation tags let a new
// trial reuse the same storage without touching every slot. The capacity is
// chosen at construction time for the declared per-trial maximum and the set
// is kept below a 50% load factor.
class GenerationSet {
public:
    explicit GenerationSet(std::size_t expected_entries)
        : keys_(capacity_for(expected_entries), 0),
          tags_(keys_.size(), 0),
          mask_(keys_.size() - 1),
          generation_(1),
          size_(0) {}

    void clear() {
        ++generation_;
        size_ = 0;
        if (generation_ == 0) {
            std::fill(tags_.begin(), tags_.end(), 0);
            generation_ = 1;
        }
    }

    bool contains(std::uint64_t key) const {
        std::size_t slot = hash_key(key) & mask_;
        while (tags_[slot] == generation_) {
            if (keys_[slot] == key) {
                return true;
            }
            slot = (slot + 1) & mask_;
        }
        return false;
    }

    bool insert_if_absent(std::uint64_t key) {
        std::size_t slot = hash_key(key) & mask_;
        for (std::size_t probes = 0; probes < keys_.size(); ++probes) {
            if (tags_[slot] != generation_) {
                tags_[slot] = generation_;
                keys_[slot] = key;
                ++size_;
                return true;
            }
            if (keys_[slot] == key) {
                return false;
            }
            slot = (slot + 1) & mask_;
        }
        throw std::overflow_error("GenerationSet capacity exhausted");
    }

    std::size_t size() const { return size_; }

private:
    static std::size_t capacity_for(std::size_t expected_entries) {
        if (expected_entries > (std::numeric_limits<std::size_t>::max() - 1) / 2) {
            throw std::length_error("GenerationSet size is too large");
        }

        const std::size_t required = expected_entries * 2 + 1;
        std::size_t capacity = 1;
        while (capacity < required) {
            if (capacity > std::numeric_limits<std::size_t>::max() / 2) {
                throw std::length_error("GenerationSet capacity is too large");
            }
            capacity <<= 1;
        }
        return capacity;
    }

    static std::uint64_t hash_key(std::uint64_t value) {
        // SplitMix64's finalizer gives good dispersion for packed coordinates.
        value += UINT64_C(0x9e3779b97f4a7c15);
        value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);
        return value ^ (value >> 31);
    }

    std::vector<std::uint64_t> keys_;
    std::vector<std::uint32_t> tags_;
    std::size_t mask_;
    std::uint32_t generation_;
    std::size_t size_;
};

#endif
