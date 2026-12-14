#pragma once
#include "../solver/transport.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

// One width per line. The material file contains total, scatter, Q, left, right.
inline void make_input(double scatter) {
    std::ofstream mesh("mesh.txt"), input("input.txt");
    mesh << std::setprecision(17);
    constexpr int cells = 20;
    for (int i = 0; i < cells; ++i) mesh << 1.0 / cells << '\n';
    input << std::setprecision(17) << "1 " << scatter << " 3 0 0\n";
    if (!mesh.flush() || !input.flush()) throw std::runtime_error("Cannot write inputs");
}

inline Slab read_input() {
    Slab s{};
    std::ifstream mesh("mesh.txt"), input("input.txt");
    if (!(input >> s.total >> s.scatter >> s.source >> s.left >> s.right))
        throw std::runtime_error("Check input.txt");
    double width;
    while (mesh >> width) s.widths.push_back(width);
    if (!mesh.eof() || s.widths.empty()) throw std::runtime_error("Check mesh.txt");
    return s;
}

inline void write_solution(const Result& r) {
    if (!r.converged) throw std::runtime_error("Source iteration limit reached");
    std::ofstream output("Output_scalar_flux.txt");
    output << std::setprecision(17);
    for (double value : r.flux) output << value << '\n';
    if (!output.flush()) throw std::runtime_error("Cannot write scalar flux");
    std::cout << "Sweeps " << r.iterations << " net leakage " << r.leakage
              << " balance defect " << r.balance << '\n';
}
