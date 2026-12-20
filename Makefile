CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Iinclude

SRC      := $(wildcard src/*.cpp)
OBJ      := $(SRC:src/%.cpp=build/obj/%.o)
EXAMPLES := $(patsubst examples/%.cpp,build/bin/%,$(wildcard examples/*.cpp))
TESTS    := $(patsubst tests/%.cpp,build/bin/test_%,$(wildcard tests/*.cpp))

# Example that `make run` runs; override with: make run EX=ghz
EX ?= bell

# Python for qiskit-check: the repo's .venv if there is one
PYTHON ?= $(firstword $(wildcard .venv/Scripts/python.exe .venv/bin/python) python)

.PHONY: all run test qiskit-check clean

all: $(EXAMPLES) $(TESTS)

run: build/bin/$(EX)
	./build/bin/$(EX)

test: $(TESTS)
	@for t in $(TESTS); do echo "== $$t"; ./$$t || exit 1; done

# Compare against Qiskit on random circuits (needs: pip install -r requirements.txt)
# Pass options with ARGS, e.g. make qiskit-check ARGS="--circuits 5000 --max-qubits 10"
qiskit-check: build/bin/run_circuit
	$(PYTHON) tests/qiskit_check.py $(ARGS)

build/obj/%.o: src/%.cpp $(wildcard include/qubug/*.hpp)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -c $< -o $@

build/bin/%: examples/%.cpp $(OBJ)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $^ -o $@

build/bin/test_%: tests/%.cpp $(OBJ)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $^ -o $@

clean:
	rm -rf build
