CXX      ?= g++
# SIMD kernels need AVX2 + FMA (x86 CPUs from about 2013 on). For an older
# CPU or another architecture build with: make SIMD=
SIMD     ?= -mavx2 -mfma
ifeq ($(OS),Windows_NT)
# GCC on Windows doesn't 32-byte-align the stack, so aligned AVX moves of
# spilled values can crash: have the assembler emit unaligned moves instead
SIMD     += -Wa,-muse-unaligned-vector-move
endif
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Iinclude -fopenmp $(SIMD)

SRC      := $(wildcard src/*.cpp)
OBJ      := $(SRC:src/%.cpp=build/obj/%.o)
OBJ32    := $(SRC:src/%.cpp=build/obj32/%.o)   # single precision, for build/bin/*_f32
EXAMPLES := $(patsubst examples/%.cpp,build/bin/%,$(wildcard examples/*.cpp))
TESTS    := $(patsubst tests/%.cpp,build/bin/test_%,$(wildcard tests/*.cpp))

# Example that `make run` runs; override with: make run EX=ghz
EX ?= bell

# Emscripten compiler for the browser build
EMXX ?= em++
WASMFLAGS := -std=c++17 -O2 -Iinclude -fexceptions -sMODULARIZE -sEXPORT_NAME=createQubug \
             -sSINGLE_FILE -sEXPORTED_RUNTIME_METHODS=cwrap

# Python for qiskit-check: the repo's .venv if there is one
PYTHON ?= $(firstword $(wildcard .venv/Scripts/python.exe .venv/bin/python) python)

.PHONY: all run test qiskit-check bench wasm clean

all: $(EXAMPLES) $(TESTS)

run: build/bin/$(EX)
	./build/bin/$(EX)

test: $(TESTS)
	@for t in $(TESTS); do echo "== $$t"; ./$$t || exit 1; done

# Compare against Qiskit on random circuits (needs: pip install -r requirements.txt)
# Pass options with ARGS, e.g. make qiskit-check ARGS="--circuits 5000 --max-qubits 10"
qiskit-check: build/bin/run_circuit
	$(PYTHON) tests/qiskit_check.py $(ARGS)

# Time Qubug against Qiskit Aer (needs: pip install -r requirements.txt)
# e.g. make bench ARGS="--max-qubits 26 --repeats 5"
bench: build/bin/bench build/bin/bench_f32
	$(PYTHON) tests/bench.py $(ARGS)

# Browser debugger: build the simulator to WebAssembly (GitHub Pages runs this)
wasm: web/dist/qubug.js

web/dist/qubug.js: web/qubug_wasm.cpp $(SRC) $(wildcard include/qubug/*.hpp)
	@mkdir -p $(@D)
	$(EMXX) $(WASMFLAGS) web/qubug_wasm.cpp $(SRC) -o $@

build/obj/%.o: src/%.cpp $(wildcard include/qubug/*.hpp)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -c $< -o $@

build/bin/%: examples/%.cpp $(OBJ)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $^ -o $@

build/obj32/%.o: src/%.cpp $(wildcard include/qubug/*.hpp)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -DQUBUG_FLOAT -c $< -o $@

build/bin/%_f32: examples/%.cpp $(OBJ32)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -DQUBUG_FLOAT $^ -o $@

build/bin/test_%: tests/%.cpp $(OBJ)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $^ -o $@

clean:
	rm -rf build web/dist
