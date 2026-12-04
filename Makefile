CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -march=native -pthread -Wall -Wextra
BUILD ?= $(HOME)/sparsim-data/hemosim-build
# The latent-state x loadings product uses BLAS: Accelerate on macOS; elsewhere add e.g. BLAS="-DHEMOSIM_CBLAS -lopenblas",
# or nothing for the plain loop.
ifeq ($(shell uname),Darwin)
BLAS ?= -framework Accelerate
endif
SRC = src/main.cpp src/fit.hpp src/sim.hpp src/model.hpp src/linalg.hpp src/util.hpp

$(BUILD)/hemosim: $(SRC)
	mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) -o $@ src/main.cpp $(BLAS)

test: $(BUILD)/hemosim tests/test_noise.cpp
	$(CXX) -O2 -std=c++17 -pthread -o $(BUILD)/test_noise tests/test_noise.cpp $(BLAS)
	$(BUILD)/test_noise | tail -1
