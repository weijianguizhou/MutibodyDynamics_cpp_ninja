#pragma once

#include <string>

#include <Eigen/Dense>

#include "fourbar.hpp"

Eigen::Matrix4d compute_fourbar_mass_matrix(const FourBarParams& params);

Eigen::Vector4d compute_fourbar_generalized_force_vector(const FourBarParams& params);

Eigen::Vector3d compute_fourbar_constraint_acceleration_vector(
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd);

void solve_fourbar_dae_for_accelerations_and_constraint_forces(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd,
    Eigen::Vector4d& qdd,
    Eigen::Vector3d& lambda);

double compute_fourbar_kinetic_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& qd);

double compute_fourbar_total_mechanical_energy(
    const FourBarParams& params,
    const Eigen::VectorXd& q,
    const Eigen::VectorXd& qd);

double compute_fourbar_constraint_norm(
    const FourBarParams& params,
    const Eigen::VectorXd& q);

void simulate_fourbar_dynamics_and_write_csv(
    const FourBarParams& params,
    const std::string& output_path);
