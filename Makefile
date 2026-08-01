CXX ?= c++
CC ?= cc
CXXFLAGS ?= -std=c++11 -O3 -Wall -Wextra -Wpedantic
CFLAGS ?= -O3 -Wall -Wextra -Wpedantic
THREAD_FLAGS ?= -pthread
BUILD_DIR ?= build

.PHONY: all test sanitizer legacy-c clean

all: $(BUILD_DIR)/multidperc $(BUILD_DIR)/perconebond $(BUILD_DIR)/core_tests

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/multidperc: multidperc.cpp CustomQueue.h FourTapGen.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

$(BUILD_DIR)/perconebond: perconebond.cpp BinomialTail.h FourTapGen.h GenerationSet.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(THREAD_FLAGS) $< -o $@

$(BUILD_DIR)/core_tests: tests/test_core.cpp BinomialTail.h CustomQueue.h FourTapGen.h GenerationSet.h | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

test: $(BUILD_DIR)/core_tests
	$(BUILD_DIR)/core_tests

sanitizer: BinomialTail.h CustomQueue.h FourTapGen.h GenerationSet.h perconebond.cpp multidperc.cpp | $(BUILD_DIR)
	$(CXX) -std=c++11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer tests/test_core.cpp -o $(BUILD_DIR)/core_tests_san
	ASAN_OPTIONS=detect_leaks=0 $(BUILD_DIR)/core_tests_san
	$(CXX) -std=c++11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer $(THREAD_FLAGS) perconebond.cpp -o $(BUILD_DIR)/perconebond_san
	ASAN_OPTIONS=detect_leaks=0 $(BUILD_DIR)/perconebond_san --runs 2000 --threads 2 --max-cluster 1000 --print-every 0 --outfile '' >/dev/null
	$(CXX) -std=c++11 -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -DHEIGHT=64 -DWIDTH=8 -DRUNSMAX=5 -DPRINTFREQ=5 -DOUTFILE='"$(BUILD_DIR)/multidperc_san.out"' multidperc.cpp -o $(BUILD_DIR)/multidperc_san
	ASAN_OPTIONS=detect_leaks=0 $(BUILD_DIR)/multidperc_san >/dev/null

legacy-c: perconebondNP22longF.c | $(BUILD_DIR)
	$(CC) $(CFLAGS) $< -lm -o $(BUILD_DIR)/perconebondNP22longF

clean:
	rm -rf $(BUILD_DIR)
