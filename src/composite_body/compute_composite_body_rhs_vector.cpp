#include "composite_body.hpp"

#include "math.hpp"

Eigen::Matrix<double, 6, 1> compute_composite_body_rhs_vector(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta,
    const Eigen::Vector3d& theta_dot)
{
    const Eigen::Matrix3d A = compute_zyx_direction_cosine_matrix(theta);
    const Eigen::Matrix3d H = compute_zyx_angular_velocity_matrix(theta);
    const Eigen::Matrix3d Hdot =
        compute_zyx_angular_velocity_matrix_derivative(theta, theta_dot);
    const Eigen::Matrix3d B =
        compute_composite_body_coupling_matrix(properties, theta);

    const Eigen::Vector3d l_C(0.0, 0.0, properties.zC);
    const Eigen::Matrix3d tilde_l_C = compute_skew_symmetric_matrix(l_C);
    const Eigen::Matrix3d Bdot = tilde_l_C.transpose() * Hdot;

    const Eigen::Vector3d omega = H * theta_dot;
    const Eigen::Matrix3d tilde_omega = compute_skew_symmetric_matrix(omega);

    const Eigen::Vector3d g_vec(0.0, -params.g, 0.0);
    const Eigen::Matrix3d J =
        Eigen::Vector3d(properties.Jt, properties.Jt, properties.Jz).asDiagonal();

    const Eigen::Vector3d h_r =
        properties.m * g_vec -
        properties.m * A * (Bdot + tilde_omega * B) * theta_dot;

    const Eigen::Vector3d h_theta =
        properties.m * H.transpose() * tilde_l_C * A.transpose() * g_vec -
        H.transpose() * (J * Hdot + tilde_omega * J * H) * theta_dot;

    Eigen::Matrix<double, 6, 1> h;
    h.head<3>() = h_r;
    h.tail<3>() = h_theta;
    return h;
}
