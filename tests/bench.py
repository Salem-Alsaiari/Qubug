"""Benchmark Qubug against Qiskit Aer and Google's qsim on the same random circuits.

For each qubit count, builds one random circuit and times it, best of
--repeats runs:
  naive       Qubug's first simulator: gate by gate, no fusion, SIMD or threads
  Qubug       Circuit::run() inside build/bin/bench (1 thr: OMP_NUM_THREADS=1)
  Qubug f32   the same in single precision (build/bin/bench_f32)
  Aer         AerSimulator statevector, gate fusion on (1 thr: max_parallel_threads=1)
  qsim        qsimcirq, fusion up to 3 qubits (1 thr: cpu_threads=1)

Circuits (all simulators get the same gates):
  default     --gates-per-qubit gates per qubit, each on random qubits
  --depth D   D moments, like Google's qsim benchmarks: even moments put a
              random one-qubit gate on every qubit, odd moments put CX or CZ
              on random disjoint pairs

How each is timed:
  Each simulator's own timer: allocating the state, fusing gates and
  simulating, without Python or circuit conversion. Qubug: timed inside
  build/bin/bench. Aer: its time_taken. qsim: the init + fuse + simu times it
  prints with verbosity=2 (simulate()'s wall time would add Cirq conversion
  and copying the state back to numpy, which Aer and Qubug don't pay).
  qsim only works in single precision (complex64), so 'x qsim' compares it
  with Qubug f32; 'x Aer' compares double with double.

Each row is printed as soon as it is measured. Runs happen one at a time,
never in parallel, so printing between rows doesn't change the numbers.

Run with: make bench ARGS="..."     (needs: pip install -r requirements.txt)
  --depth 20            Google-style circuits
  --only-qubug          skip Aer and qsim
  --no-single-thread    skip the 1-thread columns
  --naive-max-qubits N  naive only up to N qubits (0: never)
"""

import argparse
import ctypes
import os
import platform
import random
import re
import subprocess
import sys
import tempfile
import time

from qiskit_check import ONE_QUBIT, ROOT, ROTATIONS, TWO_QUBIT, random_circuit


def layered_circuit(rng, n, depth):
    """Text for a circuit of `depth` moments, alternating one- and two-qubit moments."""
    lines = [f"qubits {n}"]
    for moment in range(depth):
        if moment % 2 == 0:
            for q in range(n):
                op = rng.choice(ONE_QUBIT + ROTATIONS)
                lines.append(f"{op} {q} {rng.uniform(-6.28, 6.28)!r}" if op in ROTATIONS else f"{op} {q}")
        else:
            qs = list(range(n))
            rng.shuffle(qs)
            for a, b in zip(qs[0::2], qs[1::2]):
                lines.append(f"{rng.choice(TWO_QUBIT)} {a} {b}")
    lines.append("end")
    return "\n".join(lines)


def parse(text):
    """(num_qubits, [(op, [args])]) from circuit text."""
    lines = [l.split() for l in text.splitlines() if l.strip() and l.strip() != "end"]
    return int(lines[0][1]), [(l[0], l[1:]) for l in lines[1:]]


def to_qiskit(n, ops):
    from qiskit import QuantumCircuit
    qc = QuantumCircuit(n)
    for op, a in ops:
        if op in ROTATIONS:
            getattr(qc, op)(float(a[1]), int(a[0]))
        else:
            getattr(qc, op)(*map(int, a))
    return qc


def to_cirq(n, ops):
    import cirq
    q = cirq.LineQubit.range(n)
    one = {"h": cirq.H, "x": cirq.X, "y": cirq.Y, "z": cirq.Z, "s": cirq.S, "t": cirq.T}
    rot = {"rx": cirq.rx, "ry": cirq.ry, "rz": cirq.rz}
    two = {"cx": cirq.CNOT, "cz": cirq.CZ}
    c = cirq.Circuit()
    for op, a in ops:
        if op in one:
            c.append(one[op](q[int(a[0])]))
        elif op in rot:
            c.append(rot[op](float(a[1]))(q[int(a[0])]))
        else:
            c.append(two[op](q[int(a[0])], q[int(a[1])]))
    return c


def time_aer(sim, qc, repeats):
    qc = qc.copy()
    qc.save_statevector()
    return min(sim.run(qc, shots=1).result().results[0].time_taken for _ in range(repeats))


def time_qsim(sim, circuit, repeats):
    """qsim's own init + fuse + simu times, read from what its C++ code prints."""
    libc = ctypes.CDLL("ucrtbase" if os.name == "nt" else None)
    best = float("inf")
    for _ in range(repeats):
        with tempfile.TemporaryFile() as f:
            sys.stdout.flush()
            saved = os.dup(1)
            os.dup2(f.fileno(), 1)  # qsim prints to the stdout file descriptor, through C's buffer
            try:
                sim.simulate(circuit)
            finally:
                libc.fflush(None)
                os.dup2(saved, 1)
                os.close(saved)
            f.seek(0)
            times = re.findall(r"(init|fuse|simu) time is ([0-9.e+-]+) seconds", f.read().decode())
        if len(times) != 3:
            raise RuntimeError(f"couldn't read qsim's timings: {times}")
        best = min(best, sum(float(t) for _, t in times))
    return best


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--min-qubits", type=int, default=4)
    p.add_argument("--max-qubits", type=int, default=22)
    p.add_argument("--step", type=int, default=2)
    p.add_argument("--gates-per-qubit", type=int, default=20)
    p.add_argument("--depth", type=int, help="Google-style circuits with this many moments")
    p.add_argument("--repeats", type=int, default=3)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--naive-max-qubits", type=int, default=16)
    p.add_argument("--only-qubug", action="store_true", help="skip Aer and qsim")
    p.add_argument("--no-single-thread", action="store_true", help="skip the 1-thread columns")
    args = p.parse_args()

    def find(name):
        exe = ROOT / "build" / "bin" / name
        exe = exe if exe.exists() else exe.with_suffix(".exe")
        if not exe.exists():
            sys.exit(f"{exe} not found: build it first with `make {name}`")
        return exe

    exe, exe32 = find("bench"), find("bench_f32")

    rng = random.Random(args.seed)
    sizes = range(args.min_qubits, args.max_qubits + 1, args.step)
    if args.depth:
        texts = [layered_circuit(rng, n, args.depth) for n in sizes]
    else:
        texts = [random_circuit(rng, n, n * args.gates_per_qubit)[0] for n in sizes]

    def time_qubug(text, naive, env=None, exe=exe):
        out = subprocess.run([str(exe), str(args.repeats), *(["--naive"] if naive else [])], input=text + "\n",
                             env=dict(os.environ, **(env or {})), capture_output=True, text=True, check=True).stdout
        t = [float(x) for x in out.split()]
        return (t[0], t[1]) if naive else (None, t[0])

    single, others = not args.no_single_thread, not args.only_qubug
    threads = os.cpu_count()
    if others:
        import qsimcirq
        from qiskit_aer import AerSimulator
        aer = {1: AerSimulator(method="statevector", max_parallel_threads=1), threads: AerSimulator(method="statevector")}
        qsim = {t: qsimcirq.QSimSimulator(qsimcirq.QSimOptions(max_fused_gate_size=3, cpu_threads=t, verbosity=2))
                for t in (1, threads)}

    # columns: (key, header, width); each row is a dict keyed the same way
    cols = [("qubits", "qubits", 6), ("gates", "gates", 6)]
    show_naive = args.naive_max_qubits >= args.min_qubits
    if show_naive:
        cols += [("naive", "naive", 9)]
    for sfx, on in ((" 1 thr", single), ("", True)):
        if on:
            cols += [(f"Qubug{sfx}", f"Qubug{sfx}", 11)]
            if others:
                cols += [(f"Aer{sfx}", f"Aer{sfx}", 10), (f"x Aer{sfx}", "x Aer", 6)]
            cols += [(f"f32{sfx}", f"Qubug f32{sfx}", 15 if sfx else 9)]
            if others:
                cols += [(f"qsim{sfx}", f"qsim{sfx}", 10), (f"x qsim{sfx}", "x qsim", 6)]
    if show_naive:
        cols += [("x naive", "x naive", 8)]

    print(f"CPU: {platform.processor() or platform.machine()}, {threads} threads. "
          f"Circuits: {f'depth {args.depth}' if args.depth else f'{args.gates_per_qubit} gates per qubit'}.")
    print("Times in ms. 'x Aer' = how many times faster Qubug is than Aer (both double precision);")
    print("'x qsim' = how many times faster Qubug f32 is than qsim (both single). Below 1: slower.")
    print(" ".join(f"{h:>{w}}" for _, h, w in cols), flush=True)
    for n, text in zip(sizes, texts):
        nq, ops = parse(text)
        with_naive = show_naive and n <= args.naive_max_qubits
        row = {"qubits": f"{n}", "gates": f"{len(ops)}"}
        naive = None
        circuits = (to_qiskit(nq, ops), to_cirq(nq, ops)) if others else None
        for sfx, on, t in ((" 1 thr", single, 1), ("", True, threads)):
            if not on:
                continue
            got_naive, tq = time_qubug(text, with_naive and naive is None,
                                       env={"OMP_NUM_THREADS": "1"} if t == 1 else None)
            naive = naive or got_naive
            _, t32 = time_qubug(text, False, env={"OMP_NUM_THREADS": "1"} if t == 1 else None, exe=exe32)
            row[f"Qubug{sfx}"], row[f"f32{sfx}"] = f"{tq * 1e3:.3f}", f"{t32 * 1e3:.3f}"
            if others:
                ta = time_aer(aer[t], circuits[0], args.repeats)
                ts = time_qsim(qsim[t], circuits[1], args.repeats)
                row[f"Aer{sfx}"], row[f"qsim{sfx}"] = f"{ta * 1e3:.3f}", f"{ts * 1e3:.3f}"
                row[f"x Aer{sfx}"], row[f"x qsim{sfx}"] = f"{ta / tq:.1f}x", f"{ts / t32:.1f}x"
            if t == threads:
                row["naive"] = f"{naive * 1e3:.3f}" if naive else "-"
                row["x naive"] = f"{naive / tq:.0f}x" if naive else "-"
        print(" ".join(f"{row.get(k, '-'):>{w}}" for k, _, w in cols), flush=True)

if __name__ == "__main__":
    main()
