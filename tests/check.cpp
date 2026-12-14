#include "../solver/transport.hpp"
#include <cassert>
#include <cmath>
#include <stdexcept>

int main() {
    Slab s{{.25, .5, .25}, 1, 0, 3, 0, 0};
    auto vacuum = solve(s);
    assert(vacuum.converged && vacuum.iterations == 1);
    assert(std::abs(vacuum.flux[0] - vacuum.flux[2]) < 1e-13);
    assert(std::abs(vacuum.balance) < 1e-12);
    s.scatter = .5;
    Options o;
    o.limit = 1;
    auto first = solve(s, o);
    assert(!first.converged && first.flux == vacuum.flux);
    // Uniform incident angular flux Q/(2*absorption) gives an exact constant field.
    s.left = s.right = 3;
    auto uniform = solve(s);
    assert(uniform.converged && std::abs(uniform.balance) < 1e-9);
    for (double v : uniform.flux) assert(std::abs(v - 6) < 1e-9);
    s.widths[1] = 0;
    try { solve(s); return 1; } catch (const std::invalid_argument&) {}
}
