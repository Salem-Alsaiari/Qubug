#include "qubug/state.hpp"

#include <cmath>
#include <stdexcept>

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

void State::apply1(int q, cplx a, cplx b, cplx c, cplx d) {
    check_qubit(q);
    const std::size_t bit = std::size_t(1) << q;
    // Visit each pair (i, i|bit) where qubit q is 0 in i
    for (std::size_t i = 0; i < amp_.size(); ++i) {
        if (i & bit) continue;
        const cplx a0 = amp_[i], a1 = amp_[i | bit];
        amp_[i] = a * a0 + b * a1;
        amp_[i | bit] = c * a0 + d * a1;
    }
}

void State::h(int q) { apply1(q, INV_SQRT2, INV_SQRT2, INV_SQRT2, -INV_SQRT2); }
void State::x(int q) { apply1(q, 0, 1, 1, 0); }
void State::y(int q) { apply1(q, 0, -I, I, 0); }
void State::z(int q) { apply1(q, 1, 0, 0, -1); }
void State::s(int q) { apply1(q, 1, 0, 0, I); }
void State::t(int q) { apply1(q, 1, 0, 0, std::polar(1.0, PI / 4)); }

void State::rx(int q, double th) {
    const double c = std::cos(th / 2), s = std::sin(th / 2);
    apply1(q, c, -I * s, -I * s, c);
}
void State::ry(int q, double th) {
    const double c = std::cos(th / 2), s = std::sin(th / 2);
    apply1(q, c, -s, s, c);
}
void State::rz(int q, double th) {
    apply1(q, std::polar(1.0, -th / 2), 0, 0, std::polar(1.0, th / 2));
}

void State::cx(int control, int target) {
    check_qubit(control);
    check_qubit(target);
    if (control == target) throw std::invalid_argument("control == target");
    const std::size_t cb = std::size_t(1) << control, tb = std::size_t(1) << target;
    for (std::size_t i = 0; i < amp_.size(); ++i)
        if ((i & cb) && !(i & tb)) std::swap(amp_[i], amp_[i | tb]);
}

void State::cz(int control, int target) {
    check_qubit(control);
    check_qubit(target);
    if (control == target) throw std::invalid_argument("control == target");
    const std::size_t mask = (std::size_t(1) << control) | (std::size_t(1) << target);
    for (std::size_t i = 0; i < amp_.size(); ++i)
        if ((i & mask) == mask) amp_[i] = -amp_[i];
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
