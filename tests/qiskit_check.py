"""Cross-check Qubug against Qiskit on random circuits.

Generates random circuits using every gate Qubug supports, runs each through
Qubug (build/bin/run_circuit) and Qiskit's Statevector, and checks that every
amplitude matches. Both use qubit 0 = lowest bit and the same gate matrices,
so the states must agree exactly (up to floating-point rounding).

With --noise P it checks gate noise instead: each circuit runs --shots times in
Qubug with random errors, and a chi-square test compares the counts with the
exact noisy probabilities from Aer's density-matrix simulator.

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


def check_noise(exe, circuits, p, shots):
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, depolarizing_error

    # Aer's parameter also counts "no error" as one of the random Paulis, so it's
    # a bit larger than p, the chance of an actual error
    model = NoiseModel()
    model.add_all_qubit_quantum_error(depolarizing_error(p * 4 / 3, 1), ONE_QUBIT + ROTATIONS)
    model.add_all_qubit_quantum_error(depolarizing_error(p * 16 / 15, 2), TWO_QUBIT)
    aer = AerSimulator(method="density_matrix", noise_model=model)

    out = subprocess.run([str(exe), str(shots), repr(p)], input="\n".join(t for t, _ in circuits) + "\n",
                         capture_output=True, text=True, check=True).stdout
    results = [dict(line.split() for line in block.splitlines()) for block in out.split("end\n")[:-1]]
    if len(results) != len(circuits):
        sys.exit(f"expected {len(circuits)} results from Qubug, got {len(results)}")

    chi2 = dof = 0
    for (_, qc), counts in zip(circuits, results):
        n = qc.num_qubits
        qc.save_probabilities()
        expected = shots * np.asarray(aer.run(qc).result().data()["probabilities"])
        seen = np.array([int(counts.get(f"{i:0{n}b}", 0)) for i in range(2**n)])
        assert seen.sum() == shots
        common = expected >= 10  # chi-square needs a few counts each: pool the rare outcomes
        e = np.append(expected[common], expected[~common].sum())
        s = np.append(seen[common], seen[~common].sum())
        if e[-1] < 10:  # too rare even together: add them to the most likely outcome
            top = e[:-1].argmax()
            e[top] += e[-1]
            s[top] += s[-1]
            e, s = e[:-1], s[:-1]
        chi2 += ((s - e) ** 2 / e).sum()
        dof += len(e) - 1
    sigmas = (chi2 - dof) / math.sqrt(2 * dof)
    print(f"{len(circuits)} noisy circuits, {shots} shots each, gate error {p}")
    print(f"chi-square {chi2:.0f}, expected about {dof} ({sigmas:+.1f} standard deviations)")
    if sigmas > 5:
        print("FAILED: counts differ from Aer")
        sys.exit(1)
    print("ALL MATCH Aer")


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--circuits", type=int, default=1000)
    p.add_argument("--min-qubits", type=int, default=1)
    p.add_argument("--max-qubits", type=int, default=6)
    p.add_argument("--max-gates", type=int, default=40)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--tol", type=float, default=1e-9)
    p.add_argument("--exe", type=Path, default=ROOT / "build" / "bin" / "run_circuit")
    p.add_argument("--noise", type=float, help="gate error probability: check noisy counts against Aer")
    p.add_argument("--shots", type=int, default=20000, help="shots per circuit with --noise")
    args = p.parse_args()

    exe = args.exe if args.exe.exists() else args.exe.with_suffix(".exe")
    if not exe.exists():
        sys.exit(f"{args.exe} not found: build it first with `make`")

    rng = random.Random(args.seed)
    circuits = [random_circuit(rng, rng.randint(args.min_qubits, args.max_qubits), rng.randint(1, args.max_gates))
                for _ in range(args.circuits)]
    if args.noise is not None:
        return check_noise(exe, circuits, args.noise, args.shots)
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

    print(f"{len(circuits)} random circuits, {gates} gates, {args.min_qubits}-{args.max_qubits} qubits, seed {args.seed}")
    print(f"largest amplitude difference: {worst:.3g}")
    if failures:
        print(f"FAILED: {failures} circuits differ from Qiskit")
        sys.exit(1)
    print("ALL MATCH Qiskit")


if __name__ == "__main__":
    main()
