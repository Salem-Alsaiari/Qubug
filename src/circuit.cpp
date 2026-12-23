#include "qubug/circuit.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace qubug {

std::string name(const Gate& g) {
    static const char* names[] = {"H", "X", "Y", "Z", "S", "T", "RX", "RY", "RZ", "CX", "CZ"};
    char buf[48];
    const char* nm = names[int(g.kind)];
    if (g.kind == Gate::Kind::CX || g.kind == Gate::Kind::CZ)
        std::snprintf(buf, sizeof buf, "%s(%d, %d)", nm, g.q0, g.q1);
    else if (g.kind == Gate::Kind::RX || g.kind == Gate::Kind::RY || g.kind == Gate::Kind::RZ)
        std::snprintf(buf, sizeof buf, "%s(%d, %.2f)", nm, g.q0, g.theta);
    else
        std::snprintf(buf, sizeof buf, "%s(%d)", nm, g.q0);
    return buf;
}

State& operator<<(State& s, const Gate& g) {
    using K = Gate::Kind;
    switch (g.kind) {
        case K::H: s.h(g.q0); break;
        case K::X: s.x(g.q0); break;
        case K::Y: s.y(g.q0); break;
        case K::Z: s.z(g.q0); break;
        case K::S: s.s(g.q0); break;
        case K::T: s.t(g.q0); break;
        case K::RX: s.rx(g.q0, g.theta); break;
        case K::RY: s.ry(g.q0, g.theta); break;
        case K::RZ: s.rz(g.q0, g.theta); break;
        case K::CX: s.cx(g.q0, g.q1); break;
        case K::CZ: s.cz(g.q0, g.q1); break;
    }
    return s;
}

Circuit::Circuit(int num_qubits) : n_(num_qubits), next_free_(num_qubits, 0) {
    if (num_qubits < 1 || num_qubits > 30)
        throw std::invalid_argument("num_qubits must be 1..30");
}

Circuit& Circuit::operator<<(const Gate& g) {
    const bool two = g.kind == Gate::Kind::CX || g.kind == Gate::Kind::CZ;
    auto valid = [&](int q) { return q >= 0 && q < n_; };
    if (!valid(g.q0) || (two && !valid(g.q1)))
        throw std::out_of_range("gate qubit index out of range");
    if (two && g.q0 == g.q1) throw std::invalid_argument("control == target");

    int layer = next_free_[g.q0];
    if (two) layer = std::max(layer, next_free_[g.q1]);
    next_free_[g.q0] = layer + 1;
    if (two) next_free_[g.q1] = layer + 1;

    gates_.push_back(g);
    layer_of_.push_back(layer);
    depth_ = std::max(depth_, layer + 1);
    return *this;
}

Circuit& Circuit::barrier() {
    std::fill(next_free_.begin(), next_free_.end(), depth_);
    return *this;
}

std::vector<std::vector<std::size_t>> Circuit::layers() const {
    std::vector<std::vector<std::size_t>> out(depth_);
    for (std::size_t i = 0; i < gates_.size(); ++i) out[layer_of_[i]].push_back(i);
    return out;
}

namespace {

using C = std::complex<double>;  // fusion math stays in double whatever `cplx` is
using Mat2 = std::array<C, 4>;   // [[m0, m1], [m2, m3]]

// Same matrices as State's gate methods (and Qiskit)
Mat2 matrix(const Gate& g) {
    using K = Gate::Kind;
    const C I(0, 1);
    const double r = 1 / std::sqrt(2.0), c = std::cos(g.theta / 2), s = std::sin(g.theta / 2);
    switch (g.kind) {
        case K::H: return {r, r, r, -r};
        case K::X: return {0, 1, 1, 0};
        case K::Y: return {0, -I, I, 0};
        case K::Z: return {1, 0, 0, -1};
        case K::S: return {1, 0, 0, I};
        case K::T: return {1, 0, 0, std::polar(1.0, std::atan(1.0))};  // atan(1) = pi/4
        case K::RX: return {c, -I * s, -I * s, c};
        case K::RY: return {c, -s, s, c};
        case K::RZ: return {std::polar(1.0, -g.theta / 2), 0, 0, std::polar(1.0, g.theta / 2)};
        default: throw std::logic_error("matrix() is for one-qubit gates");
    }
}

// Plain complex multiply (std::complex's calls a slow NaN-safe routine in GCC)
C cmul(C a, C b) { return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()}; }

Mat2 operator*(const Mat2& a, const Mat2& b) {
    return {cmul(a[0], b[0]) + cmul(a[1], b[2]), cmul(a[0], b[1]) + cmul(a[1], b[3]),
            cmul(a[2], b[0]) + cmul(a[3], b[2]), cmul(a[2], b[1]) + cmul(a[3], b[3])};
}

// A gate or group of fused gates on up to 3 qubits: a dense 2^k x 2^k matrix,
// where bit t of a row/column index is the bit of q[t]. Fixed-size, so fusing
// never allocates.
struct Block {
    std::array<int, 3> q{};
    int k = 0;
    std::array<C, 64> m{};
    int native = -1;  // index of the gate if the block is exactly one CX/CZ (cheaper kernels)

    bool has(int x) const { return std::find(q.begin(), q.begin() + k, x) != q.begin() + k; }
};

Block block_of(const Gate& g, int index) {
    Block b;
    if (g.kind != Gate::Kind::CX && g.kind != Gate::Kind::CZ) {
        const Mat2 u = matrix(g);
        b.q[0] = g.q0, b.k = 1;
        std::copy(u.begin(), u.end(), b.m.begin());
        return b;
    }
    b.q = {g.q1, g.q0, -1}, b.k = 2, b.native = index;  // index = 2 * control + target
    for (int i = 0; i < 4; ++i) b.m[5 * i] = 1;
    if (g.kind == Gate::Kind::CX) {
        b.m[10] = b.m[15] = 0;  // control 1: swap target states 2 <-> 3
        b.m[11] = b.m[14] = 1;
    } else {
        b.m[15] = -1;
    }
    return b;
}

// b's matrix on the qubits u[0..ku) (a superset of b's)
std::array<C, 64> widen(const Block& b, const std::array<int, 3>& u, int ku) {
    const int n = 1 << ku, dim = 1 << b.k;
    int pos[3] = {}, inside = 0;
    for (int t = 0; t < b.k; ++t) {
        pos[t] = int(std::find(u.begin(), u.begin() + ku, b.q[t]) - u.begin());
        inside |= 1 << pos[t];
    }
    auto sub = [&](int i) {
        int j = 0;
        for (int t = 0; t < b.k; ++t) j |= (i >> pos[t] & 1) << t;
        return j;
    };
    std::array<C, 64> w{};
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
            if (((r ^ c) & ~inside) == 0) w[r * n + c] = b.m[sub(r) * dim + sub(c)];
    return w;
}

// Applying `first` then `then`, as one block (together at most 3 qubits)
Block merge(const Block& first, const Block& then) {
    Block out;
    out.q = first.q, out.k = first.k;
    for (int t = 0; t < then.k; ++t)
        if (!out.has(then.q[t])) out.q[out.k++] = then.q[t];
    const std::array<C, 64> a = widen(first, out.q, out.k), b = widen(then, out.q, out.k);
    const int n = 1 << out.k;
    for (int r = 0; r < n; ++r)
        for (int j = 0; j < n; ++j)
            if (b[r * n + j] != C(0))
                for (int c = 0; c < n; ++c) out.m[r * n + c] += cmul(b[r * n + j], a[j * n + c]);
    return out;
}

// b = (u on b.q[t]) * b: a one-qubit gate applied after the block
void left1(Block& b, int t, const Mat2& u) {
    const int n = 1 << b.k, bit = 1 << t;
    for (int r = 0; r < n; ++r)
        if (!(r & bit))
            for (int c = 0; c < n; ++c) {
                const C x = b.m[r * n + c], y = b.m[(r | bit) * n + c];
                b.m[r * n + c] = cmul(u[0], x) + cmul(u[1], y);
                b.m[(r | bit) * n + c] = cmul(u[2], x) + cmul(u[3], y);
            }
    b.native = -1;
}

// b = b * (u on b.q[t]): a one-qubit gate applied before the block
void right1(Block& b, int t, const Mat2& u) {
    const int n = 1 << b.k, bit = 1 << t;
    for (int c = 0; c < n; ++c)
        if (!(c & bit))
            for (int r = 0; r < n; ++r) {
                const C x = b.m[r * n + c], y = b.m[r * n + (c | bit)];
                b.m[r * n + c] = cmul(x, u[0]) + cmul(y, u[2]);
                b.m[r * n + (c | bit)] = cmul(x, u[1]) + cmul(y, u[3]);
            }
    b.native = -1;
}

}  // namespace

// Below this many qubits, fusing costs more than it saves (tuned with make bench)
constexpr int FUSE_MIN_QUBITS = 10;

// Gate fusion. Two-qubit gates are merged into blocks of up to 3 qubits: a
// gate joins the open blocks on its qubits when all together they span at most
// 3 qubits; otherwise those blocks are finished first. One-qubit gates are
// multiplied into the open block on their qubit, or wait as a 2x2 until the
// next two-qubit gate there. Open blocks never share a qubit,
// so they commute and finishing one early never changes the result. Each
// finished block is one op (a 2x2, 4x4 or 8x8 matrix), and State::apply_ops
// runs the ops cache-blocked. Single steps (Stepper) still apply gates one by one.
State Circuit::run() const {
    if (n_ < FUSE_MIN_QUBITS) {
        State s(n_);
        for (const Gate& g : gates_) s << g;
        return s;
    }
    using Op = State::Op;
    std::vector<Op> ops;
    std::vector<Block> blocks;
    std::vector<bool> open;
    blocks.reserve(gates_.size());
    open.reserve(gates_.size());
    std::vector<int> owner(n_, -1);  // open block on each qubit
    auto finish = [&](int i) {
        const Block& b = blocks[i];
        Op op{Op::M1, b.q[0]};
        if (b.native >= 0) {
            const Gate& g = gates_[b.native];
            op = {g.kind == Gate::Kind::CX ? Op::CX : Op::CZ, g.q0, g.q1};
        } else if (b.k == 2) {
            op = {Op::M2, b.q[1], b.q[0]};  // M2: index = 2 * (bit of a) + (bit of b)
        } else if (b.k == 3) {
            op = {Op::M3, b.q[0], b.q[1], b.q[2]};
        }
        if (b.native < 0)
            for (int i2 = 0; i2 < (1 << 2 * b.k); ++i2) op.m[i2] = cplx(b.m[i2]);
        ops.push_back(op);
        open[i] = false;
        for (int t = 0; t < b.k; ++t) owner[b.q[t]] = -1;
    };
    // one-qubit gates on a qubit with no open block wait here as one 2x2
    std::vector<Mat2> pending(n_, Mat2{1, 0, 0, 1});
    std::vector<bool> has(n_, false);
    for (std::size_t gi = 0; gi < gates_.size(); ++gi) {
        const Gate& gate = gates_[gi];
        if (gate.kind != Gate::Kind::CX && gate.kind != Gate::Kind::CZ) {
            const int o = owner[gate.q0];
            if (o >= 0) {
                left1(blocks[o], int(std::find(blocks[o].q.begin(), blocks[o].q.end(), gate.q0) - blocks[o].q.begin()), matrix(gate));
            } else {
                pending[gate.q0] = matrix(gate) * pending[gate.q0];
                has[gate.q0] = true;
            }
            continue;
        }
        Block g = block_of(gate, int(gi));
        for (int t = 0; t < 2; ++t)  // one-qubit gates waiting on its qubits come first
            if (has[g.q[t]]) {
                right1(g, t, pending[g.q[t]]);
                pending[g.q[t]] = Mat2{1, 0, 0, 1};
                has[g.q[t]] = false;
            }
        int touching[2], nt = 0, span = g.k;  // open blocks on g's qubits, and qubits they all cover
        for (int t = 0; t < g.k; ++t) {
            const int o = owner[g.q[t]];
            if (o < 0 || (nt == 1 && touching[0] == o)) continue;
            touching[nt++] = o;
            for (int u = 0; u < blocks[o].k; ++u) span += !g.has(blocks[o].q[u]);
        }
        if (span > 3) {
            for (int t = 0; t < nt; ++t) finish(touching[t]);
        } else if (nt > 0) {
            Block b = blocks[touching[0]];
            if (nt == 2) b = merge(b, blocks[touching[1]]);
            g = merge(b, g);
            for (int t = 0; t < nt; ++t) open[touching[t]] = false;
        }
        for (int t = 0; t < g.k; ++t) owner[g.q[t]] = int(blocks.size());
        blocks.push_back(std::move(g));
        open.push_back(true);
    }
    for (std::size_t i = 0; i < blocks.size(); ++i)
        if (open[i]) finish(int(i));
    for (int q = 0; q < n_; ++q)  // waiting gates came after every block on their qubit
        if (has[q]) {
            Op op{Op::M1, q};
            for (int i = 0; i < 4; ++i) op.m[i] = cplx(pending[q][i]);
            ops.push_back(op);
        }
    State s(n_);
    s.apply_ops(ops);
    return s;
}

namespace {

struct Error {
    std::size_t gate;  // happens right after this gate
    int paulis;        // 0..3 = I, X, Y, Z on q0, plus 4 * the same for q1
};

std::vector<Error> draw_errors(const std::vector<Gate>& gates, double p, std::mt19937_64& rng) {
    if (!(p >= 0 && p <= 1)) throw std::invalid_argument("error probability must be 0..1");
    std::uniform_real_distribution<double> chance(0, 1);
    std::vector<Error> errors;
    for (std::size_t i = 0; i < gates.size(); ++i)
        if (chance(rng) < p) errors.push_back({i, std::uniform_int_distribution<int>(1, gates[i].q1 < 0 ? 3 : 15)(rng)});
    return errors;
}

Circuit with_errors(const Circuit& c, const std::vector<Error>& errors) {
    Circuit out(c.num_qubits());
    std::size_t next = 0;
    auto pauli = [&](int which, int q) {
        if (which) out << (which == 1 ? X(q) : which == 2 ? Y(q) : Z(q));
    };
    for (std::size_t i = 0; i < c.gates().size(); ++i) {
        const Gate& g = c.gates()[i];
        out << g;
        if (next == errors.size() || errors[next].gate != i) continue;
        pauli(errors[next].paulis & 3, g.q0);
        pauli(errors[next].paulis >> 2, g.q1);
        ++next;
    }
    return out;
}

}  // namespace

Circuit Circuit::noisy(double p, std::mt19937_64& rng) const {
    return with_errors(*this, draw_errors(gates_, p, rng));
}

std::map<std::string, int> Circuit::sample(int shots, double p, std::mt19937_64& rng) const {
    if (shots < 0) throw std::invalid_argument("shots can't be negative");
    if (p == 0) return run().sample(shots, rng);
    std::map<std::string, int> counts;
    int clean = 0;  // shots without any error all share one run
    for (int i = 0; i < shots; ++i) {
        const std::vector<Error> errors = draw_errors(gates_, p, rng);
        if (errors.empty()) ++clean;
        else ++counts[with_errors(*this, errors).run().sample(1, rng).begin()->first];
    }
    if (clean)
        for (const auto& [bits, count] : run().sample(clean, rng)) counts[bits] += count;
    return counts;
}

}  // namespace qubug
