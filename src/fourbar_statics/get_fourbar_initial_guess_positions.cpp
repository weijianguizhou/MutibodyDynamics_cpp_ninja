#include "fourbar.hpp"

std::vector<Eigen::Vector4d> get_fourbar_initial_guess_positions()
{
    std::vector<Eigen::Vector4d> guesses;
    guesses.emplace_back(0.5, 0.9, 1.4, 1.0);
    guesses.emplace_back(0.5, -0.9, 1.4, -1.0);
    guesses.emplace_back(0.3, 1.0, 1.1, 1.1);
    guesses.emplace_back(0.3, -1.0, 1.1, -1.1);
    return guesses;
}
