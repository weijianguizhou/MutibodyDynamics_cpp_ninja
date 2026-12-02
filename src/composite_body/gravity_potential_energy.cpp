#include "composite_body.hpp"

#include <cassert>

using Eigen::Matrix3d;
using Eigen::Vector3d;
using Eigen::VectorXd;

double gravity_potential_energy(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const VectorXd& state)
{
    assert(state.size() == 12);

    const Vector3d r = state.segment<3>(0);
    const Vector3d theta = state.segment<3>(3);
    const Matrix3d A = zyx_dcm(theta);

    return properties.m * params.g * (r(1) + properties.zC * A(1, 2));
}
