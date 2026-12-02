#include "fourbar.hpp"

#include <cassert>

using Eigen::Vector4d;
using Eigen::VectorXd;

Vector4d gravity_potential_gradient(
    const FourBarParams& params,
    const VectorXd& q)
{
    assert(q.size() == 4);
    (void)q;

    Vector4d gradient;
    gradient << 0.0, params.m1 * params.g, 0.0, params.m2 * params.g;
    return gradient;
}
