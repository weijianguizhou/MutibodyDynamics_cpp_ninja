#pragma once

#include <string>

#include <Eigen/Dense>

struct CompositeBodyParams {
    double H1;
    double H2;
    double R;
    double rho;
    double g;
};

// 报告附录组合体数值算例给定的参数。
inline CompositeBodyParams report_composite_params()
{
    CompositeBodyParams params;
    params.H1 = 4.0;
    params.H2 = 3.0;
    params.R = 1.2;
    params.rho = 1000.0;
    params.g = 9.8;
    return params;
}

// 报告附录组合体数值算例给定的初始状态。
inline Eigen::VectorXd report_composite_initial_state()
{
    Eigen::VectorXd state(12);
    state << 0.0, 0.0, 0.0, 0.3, 0.4, 0.5,
             0.2, -0.1, 0.3, 0.4, -0.2, 0.7;
    return state;
}

inline constexpr double composite_dt = 1e-5;
inline constexpr double composite_t_end = 2.0;
inline constexpr double composite_record_interval = 0.01;

struct CompositeBodyProperties {
    double m1 = 0.0;
    double m2 = 0.0;
    double m = 0.0;
    double zC = 0.0;
    double Jt = 0.0;
    double Jz = 0.0;
};

CompositeBodyProperties mass_properties(
    const CompositeBodyParams& params);

Eigen::Matrix3d zyx_dcm(const Eigen::Vector3d& theta);

Eigen::Matrix3d zyx_angular_velocity_matrix(const Eigen::Vector3d& theta);

Eigen::Matrix3d zyx_angular_velocity_derivative(
    const Eigen::Vector3d& theta,
    const Eigen::Vector3d& theta_dot);

Eigen::Matrix3d coupling_matrix(
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta);

Eigen::Matrix<double, 6, 6> mass_matrix(
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta);

Eigen::Matrix<double, 6, 1> rhs(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta,
    const Eigen::Vector3d& theta_dot);

double kinetic_energy(
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state);

double gravity_potential_energy(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state);

double total_energy(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state);

void simulate_and_write_csv(
    const CompositeBodyParams& params,
    const Eigen::VectorXd& initial_state,
    const std::string& output_path);
