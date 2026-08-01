METAL ?= xcrun -sdk macosx metal
METALLIB ?= xcrun -sdk macosx metallib
CXX ?= xcrun -sdk macosx clang++
MAKEFILE_DIR := $(dir $(abspath $(lastword $(MAKEFILE_LIST))))
BUILD_DIR ?= $(MAKEFILE_DIR)build-metal

SHADER_AIR := $(BUILD_DIR)/percolation.air
SHADER_LIB := $(BUILD_DIR)/percolation.metallib
HOST_BIN := $(BUILD_DIR)/metal_perconebond

.PHONY: all clean

all: $(SHADER_LIB) $(HOST_BIN)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(SHADER_AIR): $(MAKEFILE_DIR)PercolationMetal.metal | $(BUILD_DIR)
	$(METAL) -c $< -o $@

$(SHADER_LIB): $(SHADER_AIR)
	$(METALLIB) $< -o $@

$(HOST_BIN): $(MAKEFILE_DIR)metal_perconebond.mm | $(BUILD_DIR)
	$(CXX) -std=c++17 -O3 -fobjc-arc $< \
		-framework Foundation -framework Metal -o $@

clean:
	rm -rf $(BUILD_DIR)
