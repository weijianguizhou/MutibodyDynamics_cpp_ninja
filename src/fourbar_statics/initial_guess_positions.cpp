#include "fourbar.hpp"

using Eigen::Vector4d;
using std::vector;

vector<Vector4d> initial_guess_positions()
{
    vector<Vector4d> guesses;
    guesses.emplace_back(0.5, 0.9, 1.4, 1.0);
    guesses.emplace_back(0.5, -0.9, 1.4, -1.0);
    guesses.emplace_back(0.3, 1.0, 1.1, 1.1);
    guesses.emplace_back(0.3, -1.0, 1.1, -1.1);
    return guesses;
}
