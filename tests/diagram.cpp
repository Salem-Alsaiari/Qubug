// Tests for draw(). Run with: make test
#include <cstdio>
#include <cstdlib>
#include <string>

#include "qubug/diagram.hpp"

using namespace qubug;

static int failures = 0;

static void check_draw(const Circuit& c, const std::string& expected, const char* what) {
    const std::string got = draw(c);
    const bool ok = got == expected;
    std::printf("%s  %s\n", ok ? "PASS" : "FAIL", what);
    if (!ok) {
        std::printf("--- expected:\n%s--- got:\n%s", expected.c_str(), got.c_str());
        ++failures;
    }
}

int main() {
    {
        Circuit c(2);
        c << H(0) << CX(0, 1);
        check_draw(c,
                   "q0: ─H──●──\n"
                   "        │\n"
                   "q1: ────⊕──\n",
                   "Bell circuit");
    }
    {
        Circuit c(2);
        c << H(0) << H(1) << CX(0, 1) << RY(1, 0.5);
        check_draw(c,
                   "q0: ─H──●────────────\n"
                   "        │\n"
                   "q1: ─H──⊕──RY(0.50)──\n",
                   "parallel gates share a column, angles shown");
    }
    {
        Circuit c(3);
        c << H(0) << CX(0, 1) << CX(1, 2);
        check_draw(c,
                   "q0: ─H──●─────\n"
                   "        │\n"
                   "q1: ────⊕──●──\n"
                   "           │\n"
                   "q2: ───────⊕──\n",
                   "GHZ circuit");
    }
    {
        Circuit c(3);
        c << CX(0, 2) << H(1);
        check_draw(c,
                   "q0: ─●─────\n"
                   "     │\n"
                   "q1: ─┼──H──\n"
                   "     │\n"
                   "q2: ─⊕─────\n",
                   "crossing gate is split into its own column");
    }
    {
        Circuit c(2);
        c << CZ(1, 0);
        check_draw(c,
                   "q0: ─●──\n"
                   "     │\n"
                   "q1: ─●──\n",
                   "CZ draws two dots, control below target works");
    }
    {
        Circuit c(1);
        check_draw(c, "q0: ─\n", "empty circuit");
    }
    {
        Circuit c(11);  // names line up when q10 is wider than q0
        c << X(0) << X(10);
        const std::string d = draw(c);
        const bool ok = d.rfind("q0:  ─X──", 0) == 0 && d.find("q10: ─X──") != std::string::npos;
        std::printf("%s  qubit names line up past q9\n", ok ? "PASS" : "FAIL");
        if (!ok) ++failures;
    }

    {
        Circuit c(2);
        c << H(0) << CX(0, 1);
        Stepper st(c);
        const bool plain = draw(st) == draw(c);  // nothing applied yet -> no color
        st.next();
        const std::string one = draw(st);
        st.next();
        const std::string two = draw(st);
        const bool ok = plain
            && one.find("\x1b[7mH\x1b[0m") != std::string::npos     // H is the last gate
            && one.find("\x1b[32m") == std::string::npos
            && two.find("\x1b[32mH\x1b[0m") != std::string::npos    // H now just applied
            && two.find("\x1b[7m●\x1b[0m") != std::string::npos
            && two.find("\x1b[7m⊕\x1b[0m") != std::string::npos;
        std::printf("%s  draw(stepper) highlights applied and last gate\n", ok ? "PASS" : "FAIL");
        if (!ok) ++failures;
    }
    {
        const bool ok = name(H(0)) == "H(0)" && name(CX(0, 1)) == "CX(0, 1)"
            && name(RY(1, 0.5)) == "RY(1, 0.50)";
        std::printf("%s  gate names\n", ok ? "PASS" : "FAIL");
        if (!ok) ++failures;
    }

    std::printf("\n%s (%d failed)\n", failures ? "FAILED" : "ALL PASSED", failures);
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
