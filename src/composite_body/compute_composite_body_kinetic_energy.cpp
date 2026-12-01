#include "composite_body.hpp"

#include <cassert>

double compute_composite_body_kinetic_energy(
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state)
{
    assert(state.size() == 12);

    const Eigen::Vector3d theta = state.segment<3>(3);
    const Eigen::Vector3d rd = state.segment<3>(6);
    const Eigen::Vector3d theta_dot = state.segment<3>(9);

    const Eigen::Matrix<double, 6, 6> M =
        compute_composite_body_mass_matrix(properties, theta);

    Eigen::Matrix<double, 6, 1> qd;
    qd << rd, theta_dot;
    return 0.5 * qd.dot(M * qd);
}
