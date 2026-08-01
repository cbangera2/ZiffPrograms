#ifndef ZIFFPROGRAMS_FOUR_TAP_GEN_H
#define ZIFFPROGRAMS_FOUR_TAP_GEN_H

#include <cstdint>
#include <cstdio>

class FourTap {
public:
    // The default warm-up and ten compatibility draws match the historical
    // generator in this repository. Printing is opt-in so simulations do not
    // perform I/O during construction. A caller that needs the old
    // randinit()-style position can disable those compatibility draws. The
    // state remains explicitly 32-bit even on LP64 Apple Silicon, where
    // `long` is 64-bit.
    explicit FourTap(std::uint32_t seed,
                     std::uint32_t warmup = 100001,
                     bool print_samples = false,
                     bool consume_compatibility_draws = true) {
        double a;
        const double ee = -1 + 1 / 2147483648.0;

        a = seed / 2147483648.0;
        for (nd = 0; nd <= M; ++nd) {
            a *= 16807;
            a += ee * static_cast<long>(a);
            if (a >= 1) {
                a += ee;
            }
            ra[nd] = static_cast<std::uint32_t>(2147483648.0 * a);
        }
        nd = M;
        for (std::uint32_t i = 0; i < warmup; ++i) {
            operator()();
        }
        if (print_samples || consume_compatibility_draws) {
            for (std::uint32_t i = 0; i < 10; ++i) {
                const std::uint32_t value = operator()();
                if (print_samples) {
                    std::printf("%10u%15u\n", i, value);
                }
            }
        }
    }

    std::uint32_t operator()() {
        ++nd;
        ra[nd & M] = ra[(nd - 471) & M]
                   ^ ra[(nd - 1586) & M]
                   ^ ra[(nd - 6988) & M]
                   ^ ra[(nd - 9689) & M];
        return ra[nd & M];
    }

    constexpr static std::uint32_t min() {
        return 0;
    }

    constexpr static std::uint64_t max() {
        return UINT64_C(2147483648);
    }

private:
    enum : std::uint64_t { M = 16383 };
    std::uint64_t nd = 0;
    std::uint32_t ra[M + 1];
};

#endif
