CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -march=native -pthread -Wall -Wextra
BUILD ?= $(HOME)/sparsim-data/hemosim-build
BIN ?= hemosim-resampler

$(BUILD)/$(BIN): src/main.cpp src/sim.hpp src/fit.hpp src/util.hpp
	mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) -o $@ src/main.cpp
