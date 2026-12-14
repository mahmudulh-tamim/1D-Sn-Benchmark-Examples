#include "../files.hpp"
#include <string>

int main(int argc, char** argv) {
    try {
        const Slab slab = read_input();
        Options options;
        options.trace = argc > 1 && std::string(argv[1]) == "--trace";
        const auto result = solve(slab, options);
        write_solution(result);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
