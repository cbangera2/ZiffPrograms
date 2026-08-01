#include <cassert>
#include <cstdint>

#include "../CustomQueue.h"
#include "../BinomialTail.h"
#include "../FourTapGen.h"
#include "../GenerationSet.h"

static void test_queue_grows_without_overwrite() {
    CustomQueue queue(2);
    for (long i = 0; i < 100000; ++i) {
        queue.push(i, -i);
    }
    assert(queue.size() == 100000);
    for (long i = 0; i < 100000; ++i) {
        long x = 0;
        long y = 0;
        queue.pop(x, y);
        assert(x == i);
        assert(y == -i);
    }
    assert(queue.empty());
    queue.clear();
    assert(queue.empty());
}

static void test_generation_set_reuses_storage() {
    GenerationSet set(1024);
    assert(set.insert_if_absent(0));
    assert(!set.insert_if_absent(0));
    for (std::uint64_t i = 1; i < 1024; ++i) {
        assert(set.insert_if_absent(i * UINT64_C(0x100000001)));
    }
    assert(set.size() == 1024);
    assert(set.contains(0));
    set.clear();
    assert(!set.contains(0));
    assert(set.insert_if_absent(UINT64_C(0xffffffffffffffff)));
    assert(set.contains(UINT64_C(0xffffffffffffffff)));
}

static void test_four_tap_reference_stream() {
    const std::uint32_t expected[] = {
        338656393U, 1367143605U, 834181386U, 742465558U,
        407063817U, 1094086918U, 925125670U, 1531640426U
    };
    FourTap generator(146);
    FourTap second_generator(146);
    for (std::uint32_t value : expected) {
        assert(generator() == value);
        assert(second_generator() == value);
    }
    assert(FourTap::min() == 0);
    assert(FourTap::max() == UINT64_C(2147483648));
}

static void test_binomial_tail_reuses_one_uniform() {
    const std::vector<long double> tail = {
        0.75L, 0.40L, 0.16L, 0.0L
    };
    assert(sample_binomial_tail(0.70, tail) == 1);
    assert(sample_binomial_tail(0.10, tail) == 3);
    assert(sample_binomial_tail(0.0, tail) == 3);
    assert(sample_binomial_tail(0.80, tail) == 0);
}

int main() {
    test_queue_grows_without_overwrite();
    test_generation_set_reuses_storage();
    test_four_tap_reference_stream();
    test_binomial_tail_reuses_one_uniform();
    return 0;
}
