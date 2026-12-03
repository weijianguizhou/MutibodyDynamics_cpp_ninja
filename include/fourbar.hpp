#pragma once

#include <vector>

#include <Eigen/Dense>

#include "math.hpp"

struct FourBarParams {
    double l1 = 1.0;
    double l2 = 1.0;
    double l3 = 1.2;
    double l4 = 2.0;
    double m1 = 1.0;
    double m2 = 1.0;
    double g = 9.8;
};

Eigen::Vector3d constraint_vector(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

Eigen::Matrix<double, 3, 4> constraint_jacobian(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

double gravity_potential_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

Eigen::Vector4d gravity_potential_gradient(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

Eigen::Matrix4d weighted_constraint_hessian(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::Vector3d& lambda);

std::vector<Eigen::Vector4d> initial_guess_positions();

Eigen::VectorXd kkt_residual(
    const FourBarParams& params,
    const Eigen::VectorXd& z);

Eigen::MatrixXd kkt_jacobian(
    const FourBarParams& params,
    const Eigen::VectorXd& z);

std::vector<Eigen::VectorXd> solve_equilibrium_points(
    const FourBarParams& params);

void print_equilibrium_points(
    const FourBarParams& params,
    const std::vector<Eigen::VectorXd>& solutions);
