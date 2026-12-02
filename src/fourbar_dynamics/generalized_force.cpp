#include "fourbar_dynamics.hpp"

using Eigen::Vector4d;

Vector4d generalized_force(const FourBarParams& params)
{
    Vector4d h;
    h << 0.0, -params.m1 * params.g, 0.0, -params.m2 * params.g;
    return h;
}
