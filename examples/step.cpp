// Steps through a circuit layer by layer and prints the probabilities.
// Run with: make run EX=step
#include <cstdio>

#include "qubug/stepper.hpp"

using namespace qubug;

static void print_probs(const State& s) {
    const auto p = s.probabilities();
    const int n = s.num_qubits();
    for (std::size_t i = 0; i < p.size(); ++i) {
        if (p[i] < 1e-12) continue;
        std::printf("    |");
        for (int q = n - 1; q >= 0; --q) std::printf("%d", int(i >> q & 1));
        std::printf(">  %.3f  ", p[i]);
        for (int k = 0; k < int(p[i] * 40 + 0.5); ++k) std::printf("#");
        std::printf("\n");
    }
}

int main() {
    Circuit c(2);
    c << H(0) << H(1) << CX(0, 1) << RY(1, 0.5);

    Stepper st(c);
    std::printf("start:\n");
    print_probs(st.state());
    for (int layer = 0; st.next_layer(); ++layer) {
        std::printf("after layer %d (%zu/%zu gates):\n", layer, st.position(), st.total_steps());
        print_probs(st.state());
    }

    st.back_layer();
    std::printf("back one layer (%zu/%zu gates):\n", st.position(), st.total_steps());
    print_probs(st.state());
}
