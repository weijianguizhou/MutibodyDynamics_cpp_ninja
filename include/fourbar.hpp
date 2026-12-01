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

Eigen::Vector3d compute_fourbar_constraint_vector(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

Eigen::Matrix<double, 3, 4> compute_fourbar_constraint_jacobian_matrix(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

double compute_fourbar_gravity_potential_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

Eigen::Vector4d compute_fourbar_gravity_potential_gradient(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

Eigen::Matrix4d compute_fourbar_weighted_constraint_hessian(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::Vector3d& lambda);

std::vector<Eigen::Vector4d> get_fourbar_initial_guess_positions();

Eigen::VectorXd build_fourbar_kkt_residual_vector(
    const FourBarParams& params,
    const Eigen::VectorXd& z);

Eigen::MatrixXd build_fourbar_kkt_jacobian_matrix(
    const FourBarParams& params,
    const Eigen::VectorXd& z);

void solve_and_print_fourbar_static_equilibrium_points(const FourBarParams& params);
