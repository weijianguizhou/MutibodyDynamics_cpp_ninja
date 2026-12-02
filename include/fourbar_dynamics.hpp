#pragma once

#include <string>

#include <Eigen/Dense>

#include "fourbar.hpp"

Eigen::Matrix4d mass_matrix(const FourBarParams& params);

Eigen::Vector4d generalized_force(const FourBarParams& params);

Eigen::Vector3d constraint_acceleration(
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd);

void solve_dae(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd,
    Eigen::Vector4d& qdd,
    Eigen::Vector3d& lambda);

double kinetic_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& qd);

double total_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd);

double constraint_norm(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

void simulate_and_write_csv(
    const FourBarParams& params,
    const std::string& output_path);
