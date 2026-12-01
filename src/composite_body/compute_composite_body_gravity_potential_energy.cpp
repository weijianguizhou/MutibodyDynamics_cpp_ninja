#include "composite_body.hpp"

#include <cassert>

double compute_composite_body_gravity_potential_energy(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state)
{
    assert(state.size() == 12);

    const Eigen::Vector3d r = state.segment<3>(0);
    const Eigen::Vector3d theta = state.segment<3>(3);
    const Eigen::Matrix3d A = compute_zyx_direction_cosine_matrix(theta);

    return properties.m * params.g * (r(1) + properties.zC * A(1, 2));
}
