#include "qubug/state.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <stdexcept>
#include <thread>

#include <omp.h>

#ifdef __AVX2__
#include <immintrin.h>
#endif

namespace qubug {

namespace {
const double PI = 3.14159265358979323846;  // M_PI isn't standard C++
const double INV_SQRT2 = 1.0 / std::sqrt(2.0);
const cplx I(0.0, 1.0);
}  // namespace

State::State(int num_qubits) : n_(num_qubits) {
    if (num_qubits < 1 || num_qubits > 30)
        throw std::invalid_argument("num_qubits must be 1..30");
    amp_.assign(std::size_t(1) << num_qubits, cplx(0.0));
    amp_[0] = 1.0;
}

void State::check_qubit(int q) const {
    if (q < 0 || q >= n_) throw std::out_of_range("qubit index out of range");
}

// Index k with a 0 bit inserted at position q: walks every i whose bit q is 0
inline std::size_t insert0(std::size_t k, int q) {
    const std::size_t low = (std::size_t(1) << q) - 1;
    return ((k & ~low) << 1) | (k & low);
}

// Plain complex multiply: std::complex's operator* calls a slow NaN/inf-safe
// routine in GCC unless -ffast-math is on
inline cplx mul(cplx a, cplx b) {
    return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}

// Run f(k) for k in [0, count), split across threads (OpenMP) once the state
// is big enough that the work outweighs waking the threads for every gate.
// The plain loop stays separate: even a disabled parallel region costs ~µs.
constexpr std::size_t PARALLEL_MIN = std::size_t(1) << 14;  // ~15+ qubits; tuned with make bench

template <class F>
void for_each(std::size_t count, F f) {
    if (count < PARALLEL_MIN) {
        for (std::size_t k = 0; k < count; ++k) f(k);
        return;
    }
    const std::ptrdiff_t n = std::ptrdiff_t(count);
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t k = 0; k < n; ++k) f(std::size_t(k));
}

auto for_each_k = [](std::size_t count, auto f) { for_each(count, f); };

inline void spin_pause() {
#if defined(__x86_64__) || defined(__i386__)
    __builtin_ia32_pause();
#endif
}

// Barrier for threads already inside one parallel region. Spinning costs ~1 us
// at 16 threads, where an OpenMP barrier costs ~85 us with MinGW on Windows.
struct SpinBarrier {
    std::atomic<int> count{0}, generation{0};
    void wait(int threads) {
        const int g = generation.load(std::memory_order_acquire);
        if (count.fetch_add(1, std::memory_order_acq_rel) == threads - 1) {  // last one in releases the rest
            count.store(0, std::memory_order_relaxed);
            generation.fetch_add(1, std::memory_order_release);
            return;
        }
        for (int spins = 0; generation.load(std::memory_order_acquire) == g; ++spins) {
            spin_pause();  // lets the other hyperthread on this core run
            if (spins > (1 << 4)) std::this_thread::yield();  // a worker that lost its core gets it back sooner (Windows)
        }
    }
};

// Plain loop, for kernels run on one chunk inside a parallel region
auto sequential = [](std::size_t count, auto f) {
    for (std::size_t k = 0; k < count; ++k) f(k);
};

// Kernels on amp[0, size), looping with `loop` (for_each or sequential)
#ifdef __AVX2__
// AVX2 + FMA: one 256-bit register holds W complex numbers as [re, im, re,
// im, ...] (W = 2 doubles or 4 floats), so each instruction works on W
// amplitudes. Built when the compiler targets AVX2 (the Makefile's SIMD
// flags); otherwise the scalar loops below run.
#ifdef QUBUG_FLOAT
using vec = __m256;
constexpr int LOG_W = 2;
inline vec vset1(float x) { return _mm256_set1_ps(x); }
inline vec vadd(vec a, vec b) { return _mm256_add_ps(a, b); }
inline vec vswap(vec v) { return _mm256_permute_ps(v, 0xB1); }  // swap re/im in each pair
inline vec vmul(vec a, vec b) { return _mm256_mul_ps(a, b); }
inline vec vfmaddsub(vec a, vec b, vec c) { return _mm256_fmaddsub_ps(a, b, c); }
inline vec loadv(const cplx* p) { return _mm256_loadu_ps(reinterpret_cast<const float*>(p)); }
inline void storev(cplx* p, vec v) { _mm256_storeu_ps(reinterpret_cast<float*>(p), v); }
#else
using vec = __m256d;
constexpr int LOG_W = 1;
inline vec vset1(double x) { return _mm256_set1_pd(x); }
inline vec vadd(vec a, vec b) { return _mm256_add_pd(a, b); }
inline vec vswap(vec v) { return _mm256_permute_pd(v, 0b0101); }
inline vec vmul(vec a, vec b) { return _mm256_mul_pd(a, b); }
inline vec vfmaddsub(vec a, vec b, vec c) { return _mm256_fmaddsub_pd(a, b, c); }
inline vec loadv(const cplx* p) { return _mm256_loadu_pd(reinterpret_cast<const double*>(p)); }
inline void storev(cplx* p, vec v) { _mm256_storeu_pd(reinterpret_cast<double*>(p), v); }
#endif
constexpr std::size_t W = std::size_t(1) << LOG_W;  // amplitudes per register

// Lane permutation: swaps complex lanes p <-> p ^ x inside a register
#ifdef QUBUG_FLOAT
struct LanePerm {
    __m256i idx;
    LanePerm() = default;
    explicit LanePerm(int x) {
        int i[8];
        for (int p = 0; p < 4; ++p) i[2 * p] = 2 * (p ^ x), i[2 * p + 1] = 2 * (p ^ x) + 1;
        idx = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(i));
    }
    vec operator()(vec v) const { return _mm256_permutevar8x32_ps(v, idx); }
};
#else
struct LanePerm {
    bool swap = false;
    LanePerm() = default;
    explicit LanePerm(int x) : swap(x != 0) {}
    vec operator()(vec v) const { return swap ? _mm256_permute4x64_pd(v, 0x4E) : v; }
};
#endif

// W complex coefficients, one per lane, ready to multiply a register
struct Coef {
    vec re, im;
    Coef() = default;
    explicit Coef(const cplx* c) {
        real r[2 * W], i[2 * W];
        for (std::size_t p = 0; p < W; ++p) r[2 * p] = r[2 * p + 1] = c[p].real(), i[2 * p] = i[2 * p + 1] = c[p].imag();
#ifdef QUBUG_FLOAT
        re = _mm256_loadu_ps(r), im = _mm256_loadu_ps(i);
#else
        re = _mm256_loadu_pd(r), im = _mm256_loadu_pd(i);
#endif
    }
};

// c * v lane by lane: even lanes re*vr - im*vi, odd lanes re*vi + im*vr
inline vec cmul(const Coef& c, vec v) { return vfmaddsub(c.re, v, vmul(c.im, vswap(v))); }

// Dense 2^K x 2^K matrix m on qubits q[0..K) (bit t of an index = bit of
// q[t]), any qubits. L of them are "inside" a register (below LOG_W): their
// partner amplitudes sit in other lanes of the same register, so each register
// is also used lane-permuted, with per-lane coefficients. Same work per
// amplitude as a plain dense multiply; sizes are compile-time so it unrolls.
template <int K, int L, class Loop>
void dense_avx(cplx* amp, std::size_t size, const int* q, const cplx* m, Loop loop) {
    constexpr int NO = 1 << (K - L), NS = 1 << L, D = 1 << K;
    int in[L > 0 ? L : 1] = {}, out[K - L > 0 ? K - L : 1] = {}, ni = 0, no = 0;
    for (int t = 0; t < K; ++t) (q[t] < LOG_W ? in[ni++] : out[no++]) = t;
    int sorted[K - L > 0 ? K - L : 1] = {};
    for (int v = 0; v < K - L; ++v) sorted[v] = q[out[v]];
    std::sort(sorted, sorted + (K - L));
    std::array<std::size_t, NO> off{};  // register offsets for each setting of the outside qubits
    for (int j = 0; j < NO; ++j)
        for (int v = 0; v < K - L; ++v)
            if (j >> v & 1) off[j] |= std::size_t(1) << q[out[v]];
    int lane_x[NS];  // lane XOR pattern for each setting of the inside qubits
    for (int s = 0; s < NS; ++s) {
        lane_x[s] = 0;
        for (int u = 0; u < L; ++u)
            if (s >> u & 1) lane_x[s] |= 1 << q[in[u]];
    }
    auto index = [&](int outside, int lane) {  // matrix index from outside bits and a lane
        int i = 0;
        for (int v = 0; v < K - L; ++v) i |= (outside >> v & 1) << out[v];
        for (int u = 0; u < L; ++u) i |= (lane >> q[in[u]] & 1) << in[u];
        return i;
    };
    Coef coef[NO * NO * NS];  // [R][J][s], built once per op, on the stack
    LanePerm perm[NS];
    for (int r = 0; r < NO; ++r)
        for (int j = 0; j < NO; ++j)
            for (int s = 0; s < NS; ++s) {
                cplx c[W];
                for (std::size_t p = 0; p < W; ++p) c[p] = m[index(r, int(p)) * D + index(j, int(p) ^ lane_x[s])];
                coef[(r * NO + j) * NS + s] = Coef(c);
            }
    for (int s = 0; s < NS; ++s) perm[s] = LanePerm(lane_x[s]);
    const Coef* cf = coef;
    const LanePerm* pm = perm;
    loop(size / (W * NO), [=](std::size_t g) {
        std::size_t base = W * g;
        for (int v = 0; v < K - L; ++v) base = insert0(base, sorted[v]);
        vec pv[NO * NS];
#pragma GCC unroll 8
        for (int j = 0; j < NO; ++j) {
            const vec v = loadv(amp + base + off[j]);
#pragma GCC unroll 4
            for (int s = 0; s < NS; ++s) pv[j * NS + s] = s ? pm[s](v) : v;
        }
#pragma GCC unroll 8
        for (int r = 0; r < NO; ++r) {
            vec acc = cmul(cf[r * NO * NS], pv[0]);
#pragma GCC unroll 8
            for (int t = 1; t < NO * NS; ++t) acc = vadd(acc, cmul(cf[r * NO * NS + t], pv[t]));
            storev(amp + base + off[r], acc);
        }
    });
}

// Picks dense_avx<K, L> for the qubits; false if the state is too small for registers
template <int K, class Loop>
bool dense_avx(cplx* amp, std::size_t size, const int* q, const cplx* m, Loop loop) {
    int l = 0;
    for (int t = 0; t < K; ++t) l += q[t] < LOG_W;
    if (size < (W << (K - l))) return false;
    if (l == 0) dense_avx<K, 0>(amp, size, q, m, loop);
    if constexpr (K >= 1) if (l == 1) dense_avx<K, 1>(amp, size, q, m, loop);
    if constexpr (K >= 2 && LOG_W >= 2) if (l == 2) dense_avx<K, 2>(amp, size, q, m, loop);
    return true;
}
#endif

// Kernels on amp[0, size), looping with `loop` (for_each or sequential)
template <class Loop>
void kernel_m1(cplx* amp, std::size_t size, int q, const cplx* m, Loop loop) {
    const std::size_t bit = std::size_t(1) << q;
#ifdef __AVX2__
    {
        const int qs[1] = {q};
        if (dense_avx<1>(amp, size, qs, m, loop)) return;
    }
#endif
    const cplx a = m[0], b = m[1], c = m[2], d = m[3];
    loop(size / 2, [=](std::size_t k) {
        const std::size_t i = insert0(k, q);
        const cplx a0 = amp[i], a1 = amp[i | bit];
        amp[i] = mul(a, a0) + mul(b, a1);
        amp[i | bit] = mul(c, a0) + mul(d, a1);
    });
}

template <class Loop>
void kernel_m2(cplx* amp, std::size_t size, int qa, int qb, const cplx* m, Loop loop) {
    const std::size_t ba = std::size_t(1) << qa, bb = std::size_t(1) << qb;
    const int lo = std::min(qa, qb), hi = std::max(qa, qb);
#ifdef __AVX2__
    {
        const int qs[2] = {qb, qa};  // index = 2 * (bit of a) + (bit of b)
        if (dense_avx<2>(amp, size, qs, m, loop)) return;
    }
#endif
    loop(size / 4, [=](std::size_t k) {
        const std::size_t i0 = insert0(insert0(k, lo), hi);
        const std::size_t idx[4] = {i0, i0 | bb, i0 | ba, i0 | ba | bb};
        const cplx v[4] = {amp[idx[0]], amp[idx[1]], amp[idx[2]], amp[idx[3]]};
        for (int r = 0; r < 4; ++r)
            amp[idx[r]] = mul(m[4 * r], v[0]) + mul(m[4 * r + 1], v[1]) + mul(m[4 * r + 2], v[2]) +
                          mul(m[4 * r + 3], v[3]);
    });
}

// 8x8 matrix on qubits q0, q1, q2 (bit t of a row/column index = bit of qt).
// Sizes are fixed at compile time so the compiler unrolls the multiply.
template <class Loop>
void kernel_m3(cplx* amp, std::size_t size, int q0, int q1, int q2, const cplx* m, Loop loop) {
    int s[3] = {q0, q1, q2};  // sorted, for walking groups
    if (s[0] > s[1]) std::swap(s[0], s[1]);
    if (s[1] > s[2]) std::swap(s[1], s[2]);
    if (s[0] > s[1]) std::swap(s[0], s[1]);
    std::array<std::size_t, 8> off{};
    for (int j = 0; j < 8; ++j)
        off[j] = (j & 1 ? std::size_t(1) << q0 : 0) | (j & 2 ? std::size_t(1) << q1 : 0) | (j & 4 ? std::size_t(1) << q2 : 0);
    const int s0 = s[0], s1 = s[1], s2 = s[2];
#ifdef __AVX2__
    {
        const int qs[3] = {q0, q1, q2};
        if (dense_avx<3>(amp, size, qs, m, loop)) return;
    }
#endif
    loop(size / 8, [=](std::size_t k) {
        const std::size_t base = insert0(insert0(insert0(k, s0), s1), s2);
        cplx v[8];
        for (int j = 0; j < 8; ++j) v[j] = amp[base + off[j]];
        for (int r = 0; r < 8; ++r) {
            cplx acc = 0;
            for (int j = 0; j < 8; ++j) acc += mul(m[8 * r + j], v[j]);
            amp[base + off[r]] = acc;
        }
    });
}

// Two-qubit gates visit only the quarter of indices with both bits 0,
// then set bits as needed
template <class Loop>
void kernel_cx(cplx* amp, std::size_t size, int control, int target, Loop loop) {
    const std::size_t cb = std::size_t(1) << control, tb = std::size_t(1) << target;
    const int lo = std::min(control, target), hi = std::max(control, target);
    loop(size / 4, [=](std::size_t k) {
        const std::size_t i = insert0(insert0(k, lo), hi) | cb;
        std::swap(amp[i], amp[i | tb]);
    });
}

template <class Loop>
void kernel_cz(cplx* amp, std::size_t size, int a, int b, Loop loop) {
    const std::size_t both = (std::size_t(1) << a) | (std::size_t(1) << b);
    const int lo = std::min(a, b), hi = std::max(a, b);
    loop(size / 4, [=](std::size_t k) {
        const std::size_t i = insert0(insert0(k, lo), hi) | both;
        amp[i] = -amp[i];
    });
}

template <class Loop>
void kernel_op(cplx* amp, std::size_t size, const State::Op& op, Loop loop) {
    switch (op.kind) {
        case State::Op::M1: kernel_m1(amp, size, op.a, op.m.data(), loop); break;
        case State::Op::M2: kernel_m2(amp, size, op.a, op.b, op.m.data(), loop); break;
        case State::Op::M3: kernel_m3(amp, size, op.a, op.b, op.c, op.m.data(), loop); break;
        case State::Op::CX: kernel_cx(amp, size, op.a, op.b, loop); break;
        case State::Op::CZ: kernel_cz(amp, size, op.a, op.b, loop); break;
    }
}

void State::apply1(int q, cplx a, cplx b, cplx c, cplx d) {
    check_qubit(q);
    const cplx m[4] = {a, b, c, d};
    kernel_m1(amp_.data(), amp_.size(), q, m, for_each_k);
}

// Diagonal gate diag(d0, d1): no mixing, and d0 == 1 skips half the state
void State::apply_diag(int q, cplx d0, cplx d1) {
    check_qubit(q);
    const std::size_t bit = std::size_t(1) << q;
    const bool touch0 = d0 != cplx(1.0);
    cplx* amp = amp_.data();
    for_each(amp_.size() / 2, [=](std::size_t k) {
        const std::size_t i = insert0(k, q);
        if (touch0) amp[i] = mul(d0, amp[i]);
        amp[i | bit] = mul(d1, amp[i | bit]);
    });
}

void State::h(int q) {
    check_qubit(q);
    const std::size_t bit = std::size_t(1) << q;
    cplx* amp = amp_.data();
    for_each(amp_.size() / 2, [=](std::size_t k) {
        const std::size_t i = insert0(k, q);
        const cplx a0 = amp[i], a1 = amp[i | bit];
        amp[i] = (a0 + a1) * real(INV_SQRT2);
        amp[i | bit] = (a0 - a1) * real(INV_SQRT2);
    });
}

void State::x(int q) {
    check_qubit(q);
    const std::size_t bit = std::size_t(1) << q;
    cplx* amp = amp_.data();
    for_each(amp_.size() / 2, [=](std::size_t k) {
        const std::size_t i = insert0(k, q);
        std::swap(amp[i], amp[i | bit]);
    });
}

void State::y(int q) {  // [[0, -i], [i, 0]]
    check_qubit(q);
    const std::size_t bit = std::size_t(1) << q;
    cplx* amp = amp_.data();
    for_each(amp_.size() / 2, [=](std::size_t k) {
        const std::size_t i = insert0(k, q);
        const cplx a0 = amp[i], a1 = amp[i | bit];
        amp[i] = {a1.imag(), -a1.real()};       // -i * a1
        amp[i | bit] = {-a0.imag(), a0.real()};  // i * a0
    });
}

void State::z(int q) { apply_diag(q, 1, -1); }
void State::s(int q) { apply_diag(q, 1, cplx(0, 1)); }
void State::t(int q) { apply_diag(q, 1, cplx(std::polar(1.0, PI / 4))); }

void State::rx(int q, double th) {
    const double c = std::cos(th / 2), s = std::sin(th / 2);
    apply1(q, c, cplx(0, -s), cplx(0, -s), c);
}
void State::ry(int q, double th) {
    const double c = std::cos(th / 2), s = std::sin(th / 2);
    apply1(q, c, -s, s, c);
}
void State::rz(int q, double th) {
    apply_diag(q, cplx(std::polar(1.0, -th / 2)), cplx(std::polar(1.0, th / 2)));
}

// Two-qubit gates visit only the quarter of indices with both bits 0,
// then set bits as needed
void State::cx(int control, int target) {
    check_qubit(control);
    check_qubit(target);
    if (control == target) throw std::invalid_argument("control == target");
    kernel_cx(amp_.data(), amp_.size(), control, target, for_each_k);
}

void State::cz(int control, int target) {
    check_qubit(control);
    check_qubit(target);
    if (control == target) throw std::invalid_argument("control == target");
    kernel_cz(amp_.data(), amp_.size(), control, target, for_each_k);
}

void State::apply2(int a, int b, const std::array<cplx, 16>& m) {
    check_qubit(a);
    check_qubit(b);
    if (a == b) throw std::invalid_argument("apply2 needs two different qubits");
    kernel_m2(amp_.data(), amp_.size(), a, b, m.data(), for_each_k);
}

// Two cache-blocking schemes, picked by state size (crossover measured with
// make bench on a Ryzen 7 5825U, whose L3 cache is 16 MB = 2^20 amplitudes):
//
// In place (state up to 2^20 amplitudes, so it sits in L3): ops on low qubits
// run one chunk at a time; ops on high qubits run over the whole state.
//
// Gathered (bigger states, which only fit in main memory): a batch of
// consecutive ops may use the low qubits [0, low) plus up to HIGH_MAX high qubits. For each setting of the other
// qubits, the 2^(low + high) amplitudes the batch touches are copied into a
// per-thread buffer (2^low contiguous amplitudes per high-qubit setting),
// every op in the batch runs there in cache, and they are copied back. So a
// batch costs one pass over main memory, however many ops it holds, and ops
// never change order. Sizes tuned with make bench.
constexpr int GATHER_MIN_QUBITS = 21;  // state bigger than L3
constexpr int CHUNK_QUBITS = 16;       // in place: 2^16 amplitudes = 1 MB per chunk
constexpr int BUFFER_QUBITS = 15;      // gathered: 2^15 amplitudes = 512 KB, one Zen 3 core's L2
constexpr int HIGH_MAX = 5;            // gathered: high qubits per batch
constexpr int MIN_BLOCK_BITS = 4;      // gathered: at least 2^4 blocks, so every core has work

void State::apply_ops(const std::vector<Op>& ops) {
    for (const Op& op : ops) {
        check_qubit(op.a);
        if (op.kind != Op::M1) check_qubit(op.b);
        if (op.kind == Op::M3) check_qubit(op.c);
        if ((op.kind != Op::M1 && op.a == op.b) || (op.kind == Op::M3 && (op.c == op.a || op.c == op.b)))
            throw std::invalid_argument("op needs different qubits");
    }
    cplx* amp = amp_.data();
    if (n_ <= 14) {  // the whole state fits in cache: just run the ops
        for (const Op& op : ops) kernel_op(amp, amp_.size(), op, sequential);
        return;
    }
    if (n_ < GATHER_MIN_QUBITS) {
        // 16 chunks, one per thread on a 16-thread CPU (tuned with make bench)
        const std::size_t chunk = std::size_t(1) << std::min(CHUNK_QUBITS, n_ - 4);
        const std::ptrdiff_t chunks = std::ptrdiff_t(amp_.size() / chunk);
        auto mask = [](const Op& op) {
            return (std::size_t(1) << op.a) | (op.b < 0 ? 0 : std::size_t(1) << op.b) | (op.c < 0 ? 0 : std::size_t(1) << op.c);
        };

        // `batch`: ops on low qubits only, applied chunk by chunk. `waiting`: ops
        // that touch a high qubit, applied after the batch over the whole state.
        // A low op may join the batch ahead of waiting ops only if it shares no
        // qubit with them (then they commute); otherwise everything is flushed.
        struct Flush {
            std::vector<const Op*> batch, waiting;
        };
        std::vector<Flush> plan(1);
        std::size_t waiting_mask = 0;
        for (const Op& op : ops) {
            const std::size_t m = mask(op);
            if (m >= chunk) {
                plan.back().waiting.push_back(&op);
                waiting_mask |= m;
                continue;
            }
            if (m & waiting_mask) {
                plan.emplace_back();
                waiting_mask = 0;
            }
            plan.back().batch.push_back(&op);
        }

        // The whole plan runs in one parallel region, with spin barriers between
        // steps: with MinGW's OpenMP on Windows an OpenMP barrier (also the one
        // ending every parallel region) costs ~85 us at 16 threads, more than a
        // whole op at these sizes, so threads used to make 16-20 qubits slower.
        SpinBarrier barrier;
        const int threads = int(std::min<std::ptrdiff_t>(omp_get_max_threads(), chunks));  // a thread per chunk at most
#pragma omp parallel num_threads(threads)
        {
            const std::size_t nt = std::size_t(omp_get_num_threads()), id = std::size_t(omp_get_thread_num());
            auto share = [&](std::size_t count, auto f) {  // this thread's part of [0, count), then wait
                const std::size_t end = count * (id + 1) / nt;
                for (std::size_t k = count * id / nt; k < end; ++k) f(k);
                barrier.wait(int(nt));
            };
            for (const Flush& f : plan) {
                if (!f.batch.empty())
                    share(std::size_t(chunks), [&](std::size_t c) {
                        for (const Op* op : f.batch) kernel_op(amp + c * chunk, chunk, *op, sequential);
                    });
                for (const Op* op : f.waiting) kernel_op(amp, amp_.size(), *op, share);
            }
        }
        return;
    }
    const int low = std::min(BUFFER_QUBITS - HIGH_MAX, n_ - HIGH_MAX - MIN_BLOCK_BITS);

    std::vector<const Op*> batch;
    std::vector<int> high;  // high qubits the batch uses, in order of first use
    auto run_batch = [&] {
        if (batch.empty()) return;
        const int kh = int(high.size()), buf_qubits = low + kh;
        // ops rewritten for the buffer: high qubit high[t] sits at bit low + t
        auto local = [&](int q) { return q < low ? q : low + int(std::find(high.begin(), high.end(), q) - high.begin()); };
        std::vector<Op> mapped;
        mapped.reserve(batch.size());
        for (const Op* op : batch) {
            mapped.push_back(*op);
            mapped.back().a = local(op->a);
            if (op->b >= 0) mapped.back().b = local(op->b);
            if (op->c >= 0) mapped.back().c = local(op->c);
        }
        std::vector<int> rest;  // qubits that pick the block
        for (int q = low; q < n_; ++q)
            if (std::find(high.begin(), high.end(), q) == high.end()) rest.push_back(q);
        std::vector<std::size_t> high_off(std::size_t(1) << kh, 0);  // where each high-qubit setting starts
        for (std::size_t j = 0; j < high_off.size(); ++j)
            for (int t = 0; t < kh; ++t)
                if (j >> t & 1) high_off[j] |= std::size_t(1) << high[t];
        const std::size_t run = std::size_t(1) << low;
        const std::ptrdiff_t blocks = std::ptrdiff_t(1) << rest.size();
#pragma omp parallel
        {
            std::vector<cplx> buf(std::size_t(1) << buf_qubits);
#pragma omp for schedule(static)
            for (std::ptrdiff_t blk = 0; blk < blocks; ++blk) {
                std::size_t base = 0;
                for (std::size_t t = 0; t < rest.size(); ++t)
                    if (blk >> t & 1) base |= std::size_t(1) << rest[t];
                for (std::size_t j = 0; j < high_off.size(); ++j)
                    std::copy(amp + (base | high_off[j]), amp + (base | high_off[j]) + run, buf.data() + j * run);
                for (const Op& op : mapped) kernel_op(buf.data(), buf.size(), op, sequential);
                for (std::size_t j = 0; j < high_off.size(); ++j)
                    std::copy(buf.data() + j * run, buf.data() + (j + 1) * run, amp + (base | high_off[j]));
            }
        }
        batch.clear();
        high.clear();
    };
    for (const Op& op : ops) {
        auto is_new = [&](int q) { return q >= low && std::find(high.begin(), high.end(), q) == high.end(); };
        if (int(high.size()) + is_new(op.a) + is_new(op.b) + is_new(op.c) > HIGH_MAX) run_batch();
        for (int q : {op.a, op.b, op.c})
            if (is_new(q)) high.push_back(q);
        batch.push_back(&op);
    }
    run_batch();
}

std::vector<double> State::probabilities() const {
    std::vector<double> p(amp_.size());
    for (std::size_t i = 0; i < amp_.size(); ++i) p[i] = std::norm(amp_[i]);
    return p;
}

int State::measure(int q, std::mt19937_64& rng) {
    check_qubit(q);
    const std::size_t bit = std::size_t(1) << q;
    double p1 = 0.0;
    for (std::size_t i = 0; i < amp_.size(); ++i)
        if (i & bit) p1 += std::norm(amp_[i]);

    const int result = std::uniform_real_distribution<double>(0.0, 1.0)(rng) < p1 ? 1 : 0;
    const double keep = result ? p1 : 1.0 - p1;
    const double scale = 1.0 / std::sqrt(keep);
    for (std::size_t i = 0; i < amp_.size(); ++i) {
        if (bool(i & bit) == bool(result)) amp_[i] *= scale;
        else amp_[i] = 0.0;
    }
    return result;
}

std::map<std::string, int> State::sample(int shots, std::mt19937_64& rng) const {
    if (shots < 0) throw std::invalid_argument("shots can't be negative");
    double total = 0;  // 1 up to rounding
    for (const cplx& a : amp_) total += std::norm(a);

    // Lay the probabilities end to end on a line and throw `shots` darts at it.
    // With the darts sorted, one walk along the line finds where each landed.
    std::uniform_real_distribution<double> dart(0, total);
    std::vector<double> darts(shots);
    for (double& d : darts) d = std::min(dart(rng), std::nextafter(total, 0.0));
    std::sort(darts.begin(), darts.end());

    std::map<std::string, int> counts;
    double end = 0;
    std::size_t next = 0;
    for (std::size_t i = 0; i < amp_.size() && next < darts.size(); ++i) {
        end += std::norm(amp_[i]);
        const std::size_t first = next;
        while (next < darts.size() && darts[next] < end) ++next;
        if (next == first) continue;
        std::string bits(n_, '0');
        for (int q = 0; q < n_; ++q)
            if (i >> q & 1) bits[n_ - 1 - q] = '1';
        counts[bits] = static_cast<int>(next - first);
    }
    return counts;
}

double State::expectation(const std::string& pauli) const {
    if ((int)pauli.size() != n_)
        throw std::invalid_argument("Pauli string length must equal num_qubits");
    State applied = *this;
    for (int k = 0; k < n_; ++k) {
        const int q = n_ - 1 - k;  // rightmost char = qubit 0
        switch (pauli[k]) {
            case 'I': break;
            case 'X': applied.x(q); break;
            case 'Y': applied.y(q); break;
            case 'Z': applied.z(q); break;
            default: throw std::invalid_argument("Pauli string may only contain I, X, Y, Z");
        }
    }
    cplx sum = 0.0;
    for (std::size_t i = 0; i < amp_.size(); ++i) sum += std::conj(amp_[i]) * applied.amp_[i];
    return sum.real();
}

}  // namespace qubug
