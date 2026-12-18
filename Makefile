CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Iinclude

SRC      := $(wildcard src/*.cpp)
OBJ      := $(SRC:src/%.cpp=build/obj/%.o)
EXAMPLES := $(patsubst examples/%.cpp,build/bin/%,$(wildcard examples/*.cpp))
TESTS    := $(patsubst tests/%.cpp,build/bin/test_%,$(wildcard tests/*.cpp))

# Example that `make run` runs; override with: make run EX=ghz
EX ?= bell

.PHONY: all run test clean

all: $(EXAMPLES) $(TESTS)

run: build/bin/$(EX)
	./build/bin/$(EX)

test: $(TESTS)
	@for t in $(TESTS); do echo "== $$t"; ./$$t || exit 1; done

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
