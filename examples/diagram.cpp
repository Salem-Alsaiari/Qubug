// Prints text diagrams of a few circuits. Run with: make run EX=diagram
#include <cstdio>
#ifdef _WIN32
#include <windows.h>
#endif

#include "qubug/diagram.hpp"

using namespace qubug;

int main() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);  // so ─ ● ⊕ show up instead of garbage
#endif
    Circuit bell(2);
    bell << H(0) << CX(0, 1);
    std::printf("Bell state:\n%s\n", draw(bell).c_str());

    Circuit layered(2);
    layered << H(0) << H(1) << CX(0, 1) << RY(1, 0.5);
    std::printf("Parallel gates share a column:\n%s\n", draw(layered).c_str());

    Circuit ghz(3);
    ghz << H(0) << CX(0, 1) << CX(1, 2);
    std::printf("GHZ state:\n%s\n", draw(ghz).c_str());

    Circuit cross(3);
    cross << CX(0, 2) << H(1);
    std::printf("CX(0,2) would cross H(1), so they get separate columns:\n%s\n",
                draw(cross).c_str());
}
