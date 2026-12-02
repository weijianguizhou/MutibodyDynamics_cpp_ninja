#include "composite_body.hpp"

#include <cassert>

using Eigen::Matrix;
using Eigen::Vector3d;
using Eigen::VectorXd;

double kinetic_energy(
    const CompositeBodyProperties& properties,
    const VectorXd& state)
{
    assert(state.size() == 12);

    const Vector3d theta = state.segment<3>(3);
    const Vector3d rd = state.segment<3>(6);
    const Vector3d theta_dot = state.segment<3>(9);

    const Matrix<double, 6, 6> M =
        mass_matrix(properties, theta);

    Matrix<double, 6, 1> qd;
    qd << rd, theta_dot;
    return 0.5 * qd.dot(M * qd);
}
