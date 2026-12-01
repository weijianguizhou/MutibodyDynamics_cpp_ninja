#pragma once

#include <functional>
#include <string>

#include <Eigen/Dense>

Eigen::Matrix3d compute_skew_symmetric_matrix(const Eigen::Vector3d& v);

int solve_linear_system_with_gauss_elimination(
    const Eigen::MatrixXd& A,
    const Eigen::VectorXd& b,
    Eigen::VectorXd& x,
    double tolerance = 1e-12);

bool solve_nonlinear_system_with_newton_raphson(
    const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& residual,
    const std::function<Eigen::MatrixXd(const Eigen::VectorXd&)>& jacobian,
    Eigen::VectorXd& x,
    double residual_tolerance = 1e-10,
    double step_tolerance = 1e-14,
    int max_iterations = 100);

Eigen::VectorXd advance_state_by_one_rk4_step(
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

SecondOrderResult classify_stationary_point_by_second_order_criterion(
    const Eigen::MatrixXd& constraint_jacobian,
    const Eigen::MatrixXd& weighted_hessian,
    double tolerance = 1e-9);

std::string convert_second_order_type_to_string(SecondOrderType type);
