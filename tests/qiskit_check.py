"""Cross-check Qubug against Qiskit on random circuits.

Generates random circuits using every gate Qubug supports, runs each through
Qubug (build/bin/run_circuit) and Qiskit's Statevector, and checks that every
amplitude matches. Both use qubit 0 = lowest bit and the same gate matrices,
so the states must agree exactly (up to floating-point rounding).

Run with: make qiskit-check     (needs: pip install -r requirements.txt)
"""

import argparse
import math
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector

ROOT = Path(__file__).resolve().parent.parent
ONE_QUBIT = ["h", "x", "y", "z", "s", "t"]
ROTATIONS = ["rx", "ry", "rz"]
TWO_QUBIT = ["cx", "cz"]


def random_circuit(rng, n, num_gates):
    """Return (text for run_circuit, matching Qiskit circuit) on n qubits."""
    qc = QuantumCircuit(n)
    lines = [f"qubits {n}"]
    kinds = ONE_QUBIT + ROTATIONS + (TWO_QUBIT if n >= 2 else [])
    for _ in range(num_gates):
        op = rng.choice(kinds)
        if op in TWO_QUBIT:
            a, b = rng.sample(range(n), 2)
            getattr(qc, op)(a, b)
            lines.append(f"{op} {a} {b}")
        elif op in ROTATIONS:
            q, theta = rng.randrange(n), rng.uniform(-2 * math.pi, 2 * math.pi)
            getattr(qc, op)(theta, q)
            lines.append(f"{op} {q} {theta!r}")  # repr keeps every digit
        else:
            q = rng.randrange(n)
            getattr(qc, op)(q)
            lines.append(f"{op} {q}")
    lines.append("end")
    return "\n".join(lines), qc


def run_qubug(exe, texts):
    """Run all circuits through Qubug in one process; return a list of state vectors."""
    out = subprocess.run([str(exe)], input="\n".join(texts) + "\n",
                         capture_output=True, text=True, check=True).stdout
    states, current = [], []
    for line in out.splitlines():
        if line == "end":
            states.append(np.array(current))
            current = []
        else:
            re, im = line.split()
            current.append(complex(float(re), float(im)))
    return states


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--circuits", type=int, default=1000)
    p.add_argument("--max-qubits", type=int, default=6)
    p.add_argument("--max-gates", type=int, default=40)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--tol", type=float, default=1e-9)
    p.add_argument("--exe", type=Path, default=ROOT / "build" / "bin" / "run_circuit")
    args = p.parse_args()

    exe = args.exe if args.exe.exists() else args.exe.with_suffix(".exe")
    if not exe.exists():
        sys.exit(f"{args.exe} not found: build it first with `make`")

    rng = random.Random(args.seed)
    circuits = [random_circuit(rng, rng.randint(1, args.max_qubits), rng.randint(1, args.max_gates))
                for _ in range(args.circuits)]
    qubug_states = run_qubug(exe, [text for text, _ in circuits])
    if len(qubug_states) != len(circuits):
        sys.exit(f"expected {len(circuits)} states from Qubug, got {len(qubug_states)}")

    failures, worst, gates = 0, 0.0, 0
    for (text, qc), ours in zip(circuits, qubug_states):
        theirs = Statevector(qc).data
        diff = np.max(np.abs(ours - theirs)) if ours.shape == theirs.shape else math.inf
        worst = max(worst, diff)
        gates += len(qc.data)
        if diff > args.tol:
            failures += 1
            if failures <= 3:
                print(f"MISMATCH (max diff {diff:.3g}):\n{text}\n")

    print(f"{len(circuits)} random circuits, {gates} gates, 1-{args.max_qubits} qubits, seed {args.seed}")
    print(f"largest amplitude difference: {worst:.3g}")
    if failures:
        print(f"FAILED: {failures} circuits differ from Qiskit")
        sys.exit(1)
    print("ALL MATCH Qiskit")


if __name__ == "__main__":
    main()
