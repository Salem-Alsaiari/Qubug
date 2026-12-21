# Qubug
Step-through debugger and C++ state-vector simulator for quantum circuits.

Try the debugger in your browser: https://salem-alsaiari.github.io/Qubug/

- C++17 simulator: H, X, Y, Z, S, T, RX, RY, RZ, CX, CZ, measurement, Pauli expectations
- Step forward and back one gate or one layer at a time
- Terminal and browser debuggers
- Checked against Qiskit on random circuits

## Build
Needs g++ and make (C++17). Uses AVX2 and OpenMP; on a CPU without AVX2 build with `make SIMD=`.

```sh
make            # examples and tests
make test       # run the tests
```

## Use
```cpp
#include "qubug/circuit.hpp"
using namespace qubug;

Circuit c(2);
c << H(0) << CX(0, 1);
State s = c.run();   // Bell state
```

| Command | What it does |
|---|---|
| `make run EX=bell` | Run an example from `examples/` |
| `make run EX=debug` | Terminal debugger (edit `build_circuit()` in `examples/debug.cpp`) |
| `make qiskit-check` | Compare against Qiskit (`pip install -r requirements.txt` first) |
| `make bench` | Time Qubug against Qiskit Aer and qsim (`ARGS="--depth 20"` for Google-style circuits; see `tests/bench.py` for options) |

Qubit 0 is the lowest bit of the basis index, same as Qiskit.

## License
See [LICENSE](LICENSE).
