#pragma once

#include <functional>
#include <string>

#include <Eigen/Dense>

Eigen::Matrix3d skew_matrix(const Eigen::Vector3d& v);

int gauss_solve(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b,
    Eigen::VectorXd& x,
    double tolerance = 1e-12);

int solve_dae_system(
    const Eigen::MatrixXd& mass_matrix,
    const Eigen::MatrixXd& constraint_jacobian,
    const Eigen::VectorXd& generalized_force,
    const Eigen::VectorXd& constraint_acceleration,
    Eigen::VectorXd& qdd,
    Eigen::VectorXd& lambda,
    double tolerance = 1e-12);

bool newton_solve(
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& residual,
    const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& jacobian,
    Eigen::VectorXd& x,
    double residual_tolerance = 1e-10,
    double step_tolerance = 1e-14,
    int max_iterations = 100);

Eigen::VectorXd rk4_step(
    const std::function<Eigen::VectorXd(double, const Eigen::VectorXd&)>& derivative,
    double t,
    const Eigen::VectorXd& state,
    double dt);

enum class SecondOrderType {
    Minimum,
    Maximum,
    Unknown
};

struct SecondOrderResult {
    SecondOrderType type = SecondOrderType::Unknown;
    double q = 0.0;
};

SecondOrderResult classify_stationary_point(
    const Eigen::MatrixXd& constraint_jacobian,
    const Eigen::MatrixXd& weighted_hessian,
    double tolerance = 1e-9);

std::string to_string(SecondOrderType type);
