#ifndef ZIFFPROGRAMS_BINOMIAL_TAIL_H
#define ZIFFPROGRAMS_BINOMIAL_TAIL_H

#include <cstddef>
#include <cstdint>
#include <vector>

// Convert one uniform variate into a binomial count using a cumulative tail.
// The same variate must be reused for every comparison. Drawing a fresh
// variate at each step changes the distribution and produces a different,
// subcritical growth process.
inline std::size_t sample_binomial_tail(
    double random_value, const std::vector<long double> &tail) {
    if (tail.empty()) {
        return 0;
    }
    if (random_value == 0.0) {
        random_value = 1.0 / static_cast<double>(UINT64_C(2147483648));
    }
    const std::size_t maximum = tail.size() - 1;
    std::size_t count = 0;
    while (count < maximum
        && random_value < static_cast<double>(tail[count])) {
        ++count;
    }
    return count;
}

#endif
