#include "qubug/diagram.hpp"

#include <algorithm>
#include <cstdio>
#include <vector>

namespace qubug {

namespace {

bool is_two_qubit(const Gate& g) {
    return g.kind == Gate::Kind::CX || g.kind == Gate::Kind::CZ;
}
int lo(const Gate& g) { return is_two_qubit(g) ? std::min(g.q0, g.q1) : g.q0; }
int hi(const Gate& g) { return is_two_qubit(g) ? std::max(g.q0, g.q1) : g.q0; }

// Text shown on qubit q for gate g. width = display width (UTF-8 symbols are 1).
struct Label { std::string text; int width; };

Label label(const Gate& g, int q) {
    using K = Gate::Kind;
    auto angle = [&](const char* name) {
        char buf[32];
        std::snprintf(buf, sizeof buf, "%s(%.2f)", name, g.theta);
        return Label{buf, int(std::string(buf).size())};
    };
    switch (g.kind) {
        case K::H: return {"H", 1};
        case K::X: return {"X", 1};
        case K::Y: return {"Y", 1};
        case K::Z: return {"Z", 1};
        case K::S: return {"S", 1};
        case K::T: return {"T", 1};
        case K::RX: return angle("RX");
        case K::RY: return angle("RY");
        case K::RZ: return angle("RZ");
        case K::CX: return q == g.q0 ? Label{"●", 1} : Label{"⊕", 1};
        case K::CZ: return {"●", 1};
    }
    return {"?", 1};
}

std::string repeat(const std::string& s, int times) {
    std::string out;
    for (int i = 0; i < times; ++i) out += s;
    return out;
}

// Center `l` in a cell `width` wide, padding with `fill`
std::string cell(const Label& l, int width, const std::string& fill) {
    const int left = (width - l.width) / 2;
    return repeat(fill, left) + l.text + repeat(fill, width - l.width - left);
}

std::string draw_impl(const Circuit& c, const Stepper* st) {
    // ANSI style per gate: "" = plain
    std::vector<std::string> style(c.gates().size());
    if (st) {
        for (std::size_t k = 0; k < st->position(); ++k) style[st->gate_at_step(k)] = "\x1b[32m";
        if (!st->at_start()) style[st->gate_at_step(st->position() - 1)] = "\x1b[7m";
    }

    const int n = c.num_qubits();
    const auto& gates = c.gates();

    // Split each layer into columns whose gates' vertical spans don't overlap
    std::vector<std::vector<std::size_t>> columns;
    for (const auto& layer : c.layers()) {
        std::vector<std::vector<std::size_t>> cols;
        for (std::size_t gi : layer) {
            auto fits = [&](const std::vector<std::size_t>& col) {
                for (std::size_t other : col)
                    if (lo(gates[gi]) <= hi(gates[other]) && lo(gates[other]) <= hi(gates[gi]))
                        return false;
                return true;
            };
            auto it = std::find_if(cols.begin(), cols.end(), fits);
            if (it == cols.end()) cols.push_back({gi});
            else it->push_back(gi);
        }
        columns.insert(columns.end(), cols.begin(), cols.end());
    }

    // Rows: wire for each qubit, with a spacer row between neighbours
    std::vector<std::string> wire(n), spacer(n > 1 ? n - 1 : 0);
    const int name_width = int(("q" + std::to_string(n - 1) + ": ").size());
    for (int q = 0; q < n; ++q) {
        std::string name = "q" + std::to_string(q) + ": ";
        wire[q] = name + std::string(name_width - name.size(), ' ');
        if (q + 1 < n) spacer[q] = std::string(name_width, ' ');
    }

    for (const auto& col : columns) {
        int width = 0;
        for (std::size_t gi : col)
            for (int q : {gates[gi].q0, gates[gi].q1})
                if (q >= 0) width = std::max(width, label(gates[gi], q).width);
        width += 2;  // one wire character on each side

        for (int q = 0; q < n; ++q) {
            Label l{"─", 1};
            for (std::size_t gi : col) {
                const Gate& g = gates[gi];
                if (q == g.q0 || q == g.q1) {
                    l = label(g, q);
                    if (!style[gi].empty()) l.text = style[gi] + l.text + "\x1b[0m";  // width unchanged
                }
                else if (lo(g) < q && q < hi(g)) l = {"┼", 1};  // line passes through
            }
            wire[q] += cell(l, width, "─");

            if (q + 1 < n) {
                bool through = false;
                for (std::size_t gi : col) through |= lo(gates[gi]) <= q && q + 1 <= hi(gates[gi]);
                spacer[q] += cell(through ? Label{"│", 1} : Label{" ", 1}, width, " ");
            }
        }
    }

    std::string out;
    for (int q = 0; q < n; ++q) {
        out += wire[q] + "─\n";
        if (q + 1 < n) {
            std::string s = spacer[q];
            s.erase(s.find_last_not_of(' ') + 1);
            out += s + "\n";
        }
    }
    return out;
}

}  // namespace

std::string draw(const Circuit& c) { return draw_impl(c, nullptr); }
std::string draw(const Stepper& st) { return draw_impl(st.circuit(), &st); }

}  // namespace qubug
