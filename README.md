# Qubug
Step-through debugger and C++ state-vector simulator for quantum circuits.

Try the debugger in your browser: https://salem-alsaiari.github.io/Qubug/

New to qubits? Start with [lesson 1](https://salem-alsaiari.github.io/Qubug/lessons/qubits.html), then [lesson 2](https://salem-alsaiari.github.io/Qubug/lessons/gates.html) on gates.

![Stepping through a 3-qubit circuit in the web debugger](docs/debugger.gif)

- C++17 simulator: H, X, Y, Z, S, T, RX, RY, RZ, CX, CZ, measurement, shots, gate noise, Pauli expectations
- Step forward and back one gate or one layer at a time
- Terminal and browser debuggers; the browser one includes Grover's search
- Checked against Qiskit on random circuits, and against Aer with gate noise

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

std::mt19937_64 rng(1);
s.sample(1000, rng);  // counts, e.g. {"00": 507, "11": 493}
c.sample(1000, 0.01, rng);  // same, with a 1% chance of an error after each gate
```

| Command | What it does |
|---|---|
| `make run EX=bell` | Run an example from `examples/` |
| `make run EX=vqe_h2` | Find the ground-state energy of H₂ with VQE and compare it with the exact answer, then again with shot noise and gate errors, and correct for them |
| `make run EX=debug` | Terminal debugger (edit `build_circuit()` in `examples/debug.cpp`) |
| `make qiskit-check` | Compare against Qiskit (`pip install -r requirements.txt` first) |
| `make bench` | Time Qubug against Qiskit Aer and qsim (`ARGS="--depth 20"` for Google-style circuits; see `tests/bench.py` for options) |

## H₂ ground-state energy with noisy gates
Energy in hartree at the best angle; the exact answer is −1.1373. Zero-noise extrapolation measures at 1x, 3x and 5x the gate errors and follows the trend back to zero.

| Gate error | As read | Extrapolated (line) | Extrapolated (parabola) |
|---|---|---|---|
| 0.1% | −1.1353 | −1.1372 | −1.1371 |
| 1% | −1.1172 | −1.1366 | −1.1374 |
| 5% | −1.0394 | −1.1199 | −1.1342 |

Averages of 200 tries, 10,000 shots per reading. Extrapolating also amplifies shot noise: at 1% a single try is typically off by 0.005 with the line, down from 0.020, but at 0.1% it does slightly worse than no correction. Rerun with `make run EX=vqe_h2`.

## Speed
Milliseconds, best of 5, on depth-20 random circuits (Google qsim's benchmark style: a random one-qubit gate on every qubit, then CX/CZ on random pairs, repeated).

| Qubits | Qubug | Aer | Qubug f32 | qsim | Qubug f32, 1 thread | qsim, 1 thread |
|---|---|---|---|---|---|---|
| 16 | **1.4** | 7.6 | **0.88** | 1.2 | **2.5** | 3.4 |
| 18 | **6.1** | 18 | 3.0 | 4.0 | **9.9** | 15 |
| 20 | **23** | 78 | 11 | **9.6** | **55** | 64 |
| 22 | **174** | 396 | 82 | 86 | **288** | 295 |
| 24 | **749** | 1,746 | **348** | 565 | **1,203** | 1,388 |

- Qubug is 2–5x faster than Aer on all cores and 4–6.5x on one thread (both double precision).
- qsim only has single precision, so it's compared with Qubug's float build. Qubug f32 is faster on one thread at every size, and on all cores at 16 and 24 qubits. At 18–22 qubits on all cores the two are about even (each won a run at 18). One-thread times repeat within about 20%; all-cores times can vary by up to 50% between runs, so treat small gaps as ties.
- Each simulator is timed by its own clock, which covers allocating the state, fusing gates and simulating, without Python. Qubug times itself inside `build/bin/bench`, Aer reports `time_taken`, and qsim prints its init, fuse and simu times.
- Settings: Aer statevector with default fusion; qsim with `max_fused_gate_size=3`; all cores = 16 threads.
- Setup: Ryzen 7 5825U (8 cores, 16 threads), Windows 11, g++ 16.2 (MSYS2), Qiskit 2.6.3, Aer 0.18.4, qsimcirq 0.22.1, Cirq 1.8.0.

To reproduce (seed 2026 is the default):
```sh
pip install -r requirements.txt
make bench ARGS="--depth 20 --min-qubits 16 --max-qubits 24 --step 2 --repeats 5"
```

Qubit 0 is the lowest bit of the basis index, same as Qiskit.

## License
See [LICENSE](LICENSE).
