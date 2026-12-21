// Times Circuit::run() for circuits read on stdin (same text format as
// run_circuit). Prints the best of `repeats` runs per circuit, in seconds.
// With --naive, also times the naive simulator below and prints it first.
// Used by tests/bench.py:  bench [repeats] [--naive] < circuits.txt
// bench_f32 is the same built in single precision (-DQUBUG_FLOAT).
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <vector>

#include "qubug/text.hpp"

using namespace qubug;

// Qubug's first simulator (src/state.cpp before the speed work), kept as a
// baseline: one gate at a time, every gate loops over all 2^n amplitudes and
// skips the ones it doesn't touch, std::complex multiply, one thread, no fusion.
// The gate methods pass constant matrices so the compiler can inline them,
// exactly as the original did.
namespace naive {

// Same structure as the original State (one method per gate calling apply1),
// so the compiler optimizes it the same way; the code is the original's.
const double PI = 3.14159265358979323846;
const double INV_SQRT2 = 1.0 / std::sqrt(2.0);
const cplx I(0.0, 1.0);

class Sim {
public:
    explicit Sim(int n) : amp_(std::size_t(1) << n) { amp_[0] = 1; }
    void apply1(int q, cplx a, cplx b, cplx c, cplx d);
    void h(int q) { apply1(q, INV_SQRT2, INV_SQRT2, INV_SQRT2, -INV_SQRT2); }
    void x(int q) { apply1(q, 0, 1, 1, 0); }
    void y(int q) { apply1(q, 0, -I, I, 0); }
    void z(int q) { apply1(q, 1, 0, 0, -1); }
    void s(int q) { apply1(q, 1, 0, 0, I); }
    void t(int q) { apply1(q, 1, 0, 0, cplx(std::polar(1.0, PI / 4))); }
    void rx(int q, double th) {
        const double c = std::cos(th / 2), s = std::sin(th / 2);
        apply1(q, c, cplx(0, -s), cplx(0, -s), c);
    }
    void ry(int q, double th) {
        const double c = std::cos(th / 2), s = std::sin(th / 2);
        apply1(q, c, -s, s, c);
    }
    void rz(int q, double th) { apply1(q, cplx(std::polar(1.0, -th / 2)), 0, 0, cplx(std::polar(1.0, th / 2))); }
    void cx(int control, int target);
    void cz(int control, int target);
    std::vector<cplx> amp_;
};

void Sim::apply1(int q, cplx a, cplx b, cplx c, cplx d) {
    const std::size_t bit = std::size_t(1) << q;
    for (std::size_t i = 0; i < amp_.size(); ++i) {
        if (i & bit) continue;
        const cplx a0 = amp_[i], a1 = amp_[i | bit];
        amp_[i] = a * a0 + b * a1;
        amp_[i | bit] = c * a0 + d * a1;
    }
}

void Sim::cx(int control, int target) {
    const std::size_t cb = std::size_t(1) << control, tb = std::size_t(1) << target;
    for (std::size_t i = 0; i < amp_.size(); ++i)
        if ((i & cb) && !(i & tb)) std::swap(amp_[i], amp_[i | tb]);
}

void Sim::cz(int control, int target) {
    const std::size_t mask = (std::size_t(1) << control) | (std::size_t(1) << target);
    for (std::size_t i = 0; i < amp_.size(); ++i)
        if ((i & mask) == mask) amp_[i] = -amp_[i];
}

std::vector<cplx> run(const Circuit& c) {
    Sim s(c.num_qubits());
    for (const Gate& g : c.gates()) {
        switch (g.kind) {
            case Gate::Kind::H: s.h(g.q0); break;
            case Gate::Kind::X: s.x(g.q0); break;
            case Gate::Kind::Y: s.y(g.q0); break;
            case Gate::Kind::Z: s.z(g.q0); break;
            case Gate::Kind::S: s.s(g.q0); break;
            case Gate::Kind::T: s.t(g.q0); break;
            case Gate::Kind::RX: s.rx(g.q0, g.theta); break;
            case Gate::Kind::RY: s.ry(g.q0, g.theta); break;
            case Gate::Kind::RZ: s.rz(g.q0, g.theta); break;
            case Gate::Kind::CX: s.cx(g.q0, g.q1); break;
            case Gate::Kind::CZ: s.cz(g.q0, g.q1); break;
        }
    }
    return s.amp_;
}

}  // namespace naive

// Best of `repeats` runs of f(), in seconds
template <class F>
static double best_time(int repeats, F f) {
    double best = 1e300;
    for (int r = 0; r < repeats; ++r) {
        const auto t0 = std::chrono::steady_clock::now();
        const std::size_t size = f();
        const std::chrono::duration<double> dt = std::chrono::steady_clock::now() - t0;
        if (size == 0) std::exit(1);  // uses the result so the run isn't optimized away
        if (dt.count() < best) best = dt.count();
    }
    return best;
}

int main(int argc, char** argv) {
    const int repeats = argc > 1 ? std::atoi(argv[1]) : 3;
    const bool naive = argc > 2 && std::strcmp(argv[2], "--naive") == 0;
    try {
        while (std::cin >> std::ws, !std::cin.eof()) {
            const Circuit c = read_circuit(std::cin);
            if (naive) {
                // the baseline must give the same state, or the comparison means nothing
                const std::vector<cplx> want = naive::run(c);
                const State got = c.run();
                for (std::size_t i = 0; i < want.size(); ++i)
                    if (std::abs(want[i] - got.amplitudes()[i]) > (sizeof(real) == 4 ? 1e-4 : 1e-9)) throw std::runtime_error("naive and fast results differ");
                std::printf("%.9f ", best_time(repeats, [&] { return naive::run(c).size(); }));
            }
            std::printf("%.9f\n", best_time(repeats, [&] { return c.run().amplitudes().size(); }));
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "bench: %s\n", e.what());
        return 1;
    }
}
