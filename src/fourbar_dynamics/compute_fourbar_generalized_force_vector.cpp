#include "fourbar_dynamics.hpp"

Eigen::Vector4d compute_fourbar_generalized_force_vector(const FourBarParams& params)
{
    Eigen::Vector4d h;
    h << 0.0, -params.m1 * params.g, 0.0, -params.m2 * params.g;
    return h;
}
