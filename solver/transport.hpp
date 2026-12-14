#pragma once

#include <vector>

struct Slab {
    std::vector<double> widths;
    double total, scatter, source; // angle-integrated isotropic source
    double left, right;            // prescribed incoming angular fluxes
};

struct Options {
    double relative = 1e-10;
    double absolute = 1e-12;
    int limit = 1000;
    bool trace = false;
};

struct Result {
    std::vector<double> flux;
    double leakage = 0;
    double balance = 0;
    double change = 0;
    int iterations = 0;
    bool converged = false;
};

Result solve(const Slab& slab, const Options& options = {});
