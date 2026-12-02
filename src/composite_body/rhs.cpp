#include "composite_body.hpp"

#include "math.hpp"

using Eigen::Matrix;
using Eigen::Matrix3d;
using Eigen::Vector3d;

Matrix<double, 6, 1> rhs(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Vector3d& theta,
    const Vector3d& theta_dot)
{
    const Matrix3d A = zyx_dcm(theta);
    const Matrix3d H = zyx_angular_velocity_matrix(theta);
    const Matrix3d Hdot =
        zyx_angular_velocity_derivative(theta, theta_dot);
    const Matrix3d B =
        coupling_matrix(properties, theta);

    const Vector3d l_C(0.0, 0.0, properties.zC);
    const Matrix3d tilde_l_C = skew_matrix(l_C);
    const Matrix3d Bdot = tilde_l_C.transpose() * Hdot;

    const Vector3d omega = H * theta_dot;
    const Matrix3d tilde_omega = skew_matrix(omega);

    const Vector3d g_vec(0.0, -params.g, 0.0);
    const Matrix3d J =
        Vector3d(properties.Jt, properties.Jt, properties.Jz).asDiagonal();

    const Vector3d h_r =
        properties.m * g_vec -
        properties.m * A * (Bdot + tilde_omega * B) * theta_dot;

    const Vector3d h_theta =
        properties.m * H.transpose() * tilde_l_C * A.transpose() * g_vec -
        H.transpose() * (J * Hdot + tilde_omega * J * H) * theta_dot;

    Matrix<double, 6, 1> h;
    h.head<3>() = h_r;
    h.tail<3>() = h_theta;
    return h;
}
