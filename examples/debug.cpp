// Interactive terminal debugger: step through a circuit and watch the state.
// Run with: make run EX=debug      (edit build_circuit() to debug your own)
#include <cmath>
#include <cstdio>
#include <string>
#ifdef _WIN32
#include <conio.h>
#include <windows.h>
#else
#include <iostream>
#endif

#include "qubug/diagram.hpp"

using namespace qubug;

static Circuit build_circuit() {
    Circuit c(3);
    c << H(0) << H(1) << CX(0, 1) << RY(1, 0.5) << CZ(0, 1)
      << T(0) << CX(1, 2) << H(0);
    return c;
}

enum class Key { Next, Back, NextLayer, BackLayer, Reset, End, Quit, Other };

static Key read_key() {
#ifdef _WIN32
    int ch = _getch();
    if (ch == 0 || ch == 224) {  // arrow keys arrive as two codes
        ch = _getch();
        if (ch == 77) return Key::Next;   // right
        if (ch == 75) return Key::Back;   // left
        return Key::Other;
    }
#else
    // shortcut: needs Enter after each key; use termios raw mode if this gets annoying
    std::string line;
    if (!std::getline(std::cin, line)) return Key::Quit;
    int ch = line.empty() ? 'n' : line[0];
#endif
    switch (ch) {
        case 'n': case ' ': return Key::Next;
        case 'b': return Key::Back;
        case 'N': return Key::NextLayer;
        case 'B': return Key::BackLayer;
        case 'r': return Key::Reset;
        case 'e': return Key::End;
        case 'q': case 27: return Key::Quit;  // 27 = Esc
        default: return Key::Other;
    }
}

static std::string render(const Stepper& st) {
    const Circuit& c = st.circuit();
    std::string out = "\x1b[2J\x1b[H";  // clear screen, cursor to top
    char buf[160];

    std::snprintf(buf, sizeof buf, "\x1b[1mQubug debugger\x1b[0m   step %zu/%zu", st.position(),
                  st.total_steps());
    out += buf;
    if (!st.at_start()) {
        const std::size_t gi = st.gate_at_step(st.position() - 1);
        std::snprintf(buf, sizeof buf, "   layer %d/%d   last gate: %s", c.layer_of(gi) + 1,
                      c.depth(), name(c.gates()[gi]).c_str());
        out += buf;
    }
    out += "\n\n" + draw(st) + "\n";

    const int n = c.num_qubits();
    out += "  state  amplitude          prob\n";
    const auto& amp = st.state().amplitudes();
    for (std::size_t i = 0; i < amp.size(); ++i) {
        const double p = std::norm(amp[i]);
        if (p < 1e-12) continue;
        std::string basis = "|";
        for (int q = n - 1; q >= 0; --q) basis += char('0' + (i >> q & 1));
        basis += ">";
        double phase = std::arg(amp[i]) * 180.0 / 3.14159265358979323846;
        if (std::fabs(phase) < 0.5) phase = 0;  // avoid "-0°" from rounding
        if (phase < -179.5) phase = 180;
        const std::string bar(int(p * 20 + 0.5), '#');
        // + 0.0 turns -0 into 0 so it doesn't print as "-0.000"
        std::snprintf(buf, sizeof buf, "  %-6s %+.3f %+.3fi   %.3f  %-20s %+5.0f°\n", basis.c_str(),
                      amp[i].real() + 0.0, amp[i].imag() + 0.0, p, bar.c_str(), phase);
        out += buf;
    }
    out += "\n  [n/→] next  [b/←] back  [N] next layer  [B] back layer  [r] reset  [e] end  [q] quit\n";
    return out;
}

int main() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
    HANDLE h = GetStdHandle(STD_OUTPUT_HANDLE);
    DWORD mode = 0;
    if (GetConsoleMode(h, &mode)) SetConsoleMode(h, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
#endif
    Stepper st(build_circuit());
    for (;;) {
        std::fputs(render(st).c_str(), stdout);
        std::fflush(stdout);
        switch (read_key()) {
            case Key::Next: st.next(); break;
            case Key::Back: st.back(); break;
            case Key::NextLayer: st.next_layer(); break;
            case Key::BackLayer: st.back_layer(); break;
            case Key::Reset: st.reset(); break;
            case Key::End: st.run_to_end(); break;
            case Key::Quit: return 0;
            case Key::Other: break;
        }
    }
}
