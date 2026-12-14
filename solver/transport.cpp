#include "transport.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
struct Ordinate { double mu, weight; };

// Positive half of Gauss-Legendre S16. Both signs use the same weight.
constexpr Ordinate rule[] = {
    {0.0950125098376374, 0.1894506104550685},
    {0.2816035507792589, 0.1826034150449236},
    {0.4580167776572274, 0.1691565193950025},
    {0.6178762444026438, 0.1495959888165767},
    {0.7554044083550030, 0.1246289712555339},
    {0.8656312023878318, 0.0951585116824928},
    {0.9445750230732326, 0.0622535239386479},
    {0.9894009349916499, 0.0271524594117541}
};

void sweep(const Slab& slab, const std::vector<double>& old, Result& r, bool trace) {
    const auto n = slab.widths.size();
    r.flux.assign(n, 0);
    r.leakage = 0;
    for (auto [mu, weight] : rule) {
        for (int sign : {1, -1}) {
            double incoming = sign > 0 ? slab.left : slab.right;
            const double boundary = incoming;
            for (std::size_t j = 0; j < n; ++j) {
                const auto i = sign > 0 ? j : n - 1 - j;
                const double q = (slab.source + slab.scatter * old[i]) / 2;
                const double stream = 2 * mu / slab.widths[i];
                const double average = (q + stream * incoming) / (slab.total + stream);
                const double outgoing = 2 * average - incoming;
                if (trace)
                    std::clog << "iteration " << r.iterations << " cell " << i
                              << " mu " << sign * mu << " q " << q << " in "
                              << incoming << " out " << outgoing << '\n';
                r.flux[i] += weight * average;
                incoming = outgoing;
            }
            // Subtract the imposed current at the opposite face.
            r.leakage += weight * mu * (incoming - boundary);
        }
    }
}
} // namespace

Result solve(const Slab& s, const Options& o) {
    if (s.widths.empty() || o.limit < 1 || !(o.relative > 0 && o.absolute > 0)
        || !(s.total >= s.scatter && s.scatter >= 0))
        throw std::invalid_argument("Invalid mesh, cross sections or iteration controls");
    for (double v : {s.total, s.scatter, s.source, s.left, s.right, o.relative, o.absolute})
        if (!std::isfinite(v)) throw std::invalid_argument("Nonfinite input");
    for (double dx : s.widths)
        if (!(dx > 0 && std::isfinite(dx))) throw std::invalid_argument("Invalid cell width");

    Result r;
    r.flux.assign(s.widths.size(), 0);
    while (r.iterations < o.limit) {
        ++r.iterations;
        const auto old = r.flux;
        sweep(s, old, r, o.trace);
        double norm = 0;
        r.balance = -r.leakage;
        r.change = 0;
        for (std::size_t i = 0; i < old.size(); ++i) {
            if (!std::isfinite(r.flux[i])) throw std::runtime_error("Nonfinite scalar flux");
            r.change = std::max(r.change, std::abs(r.flux[i] - old[i]));
            norm = std::max(norm, std::abs(r.flux[i]));
            r.balance += s.widths[i] * (s.source - (s.total - s.scatter) * r.flux[i]);
        }
        if (s.scatter == 0 || r.change <= o.absolute + o.relative * norm) {
            r.converged = true;
            break;
        }
    }
    return r;
}
