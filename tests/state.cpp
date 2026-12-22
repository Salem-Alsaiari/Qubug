// Correctness tests for qubug::State. Run with: make test
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "qubug/state.hpp"

using qubug::State;

static int failures = 0;

static void check(bool ok, const char* what) {
    std::printf("%s  %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) ++failures;
}

static bool near(double a, double b) { return std::fabs(a - b) < 1e-9; }

int main() {
    const double PI = 3.14159265358979323846;

    {
        State s(1);
        check(near(s.probabilities()[0], 1.0), "starts in |0>");
        s.x(0);
        check(near(s.probabilities()[1], 1.0), "X flips |0> to |1>");
    }
    {
        State s(1);
        s.h(0);
        auto p = s.probabilities();
        check(near(p[0], 0.5) && near(p[1], 0.5), "H gives 50/50");
        s.h(0);
        check(near(s.probabilities()[0], 1.0), "H twice is identity");
    }
    {
        State s(1);  // H Z H = X
        s.h(0); s.z(0); s.h(0);
        check(near(s.probabilities()[1], 1.0), "HZH acts like X");
    }
    {
        State s(1);
        s.ry(0, PI);
        check(near(s.probabilities()[1], 1.0), "RY(pi) flips");
        State r(1);
        r.rx(0, PI / 2);
        check(near(r.expectation("Z"), 0.0) && near(r.expectation("Y"), -1.0),
              "RX(pi/2) points along -Y");
    }
    {
        State s(1);  // S S = Z and T^4 = Z: check via <X> after H
        s.h(0); s.s(0); s.s(0);
        check(near(s.expectation("X"), -1.0), "S*S acts like Z");
        State t(1);
        t.h(0); t.t(0); t.t(0); t.t(0); t.t(0);
        check(near(t.expectation("X"), -1.0), "T^4 acts like Z");
    }
    {
        State s(2);  // Bell state
        s.h(0); s.cx(0, 1);
        auto p = s.probabilities();
        check(near(p[0], 0.5) && near(p[3], 0.5) && near(p[1], 0) && near(p[2], 0),
              "Bell state is |00> + |11>");
        check(near(s.expectation("ZZ"), 1.0), "Bell <ZZ> = 1");
        check(near(s.expectation("XX"), 1.0), "Bell <XX> = 1");
        check(near(s.expectation("ZI"), 0.0), "Bell <ZI> = 0");
    }
    {
        State s(2);  // qubit order: X on qubit 0 -> index 1, <IZ> = -1
        s.x(0);
        check(near(s.probabilities()[1], 1.0), "qubit 0 is the lowest bit");
        check(near(s.expectation("IZ"), -1.0) && near(s.expectation("ZI"), 1.0),
              "rightmost Pauli acts on qubit 0");
    }
    {
        State s(2);  // CZ on |11> flips the sign: check via H on target
        s.h(0); s.x(1); s.cz(1, 0); s.h(0);
        check(near(s.probabilities()[3], 1.0), "CZ applies phase when both are 1");
    }
    {
        State s(3);  // GHZ
        s.h(0); s.cx(0, 1); s.cx(1, 2);
        auto p = s.probabilities();
        check(near(p[0], 0.5) && near(p[7], 0.5), "GHZ is |000> + |111>");
    }
    {
        std::mt19937_64 rng(42);
        bool agree = true;
        for (int k = 0; k < 200; ++k) {
            State s(2);
            s.h(0); s.cx(0, 1);
            int a = s.measure(0, rng);
            int b = s.measure(1, rng);
            double total = 0;
            for (double x : s.probabilities()) total += x;
            agree = agree && a == b && near(total, 1.0);
        }
        check(agree, "Bell measurements always agree, state stays normalized");
    }
    {
        std::mt19937_64 rng(42);
        State s(3);  // qubit 0 always 1, qubit 1 is 1 a quarter of the time, qubit 2 always 0
        s.x(0); s.ry(1, PI / 3);
        auto counts = s.sample(100000, rng);
        check(counts.size() == 2 && counts["001"] + counts["011"] == 100000,
              "sample gives only possible results and counts every shot");
        check(std::abs(counts["011"] - 25000) < 700,  // 5 standard deviations
              "sample matches the probabilities");
        check(near(s.probabilities()[3], 0.25), "sample doesn't collapse the state");
        check(s.sample(0, rng).empty(), "0 shots gives no counts");
    }

    std::printf("\n%s (%d failed)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
