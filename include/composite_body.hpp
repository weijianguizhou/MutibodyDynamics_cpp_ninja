#pragma once

#include <string>

#include <Eigen/Dense>

struct CompositeBodyParams {
    double H1 = 4.0;
    double H2 = 3.0;
    double R = 1.2;
    double rho = 1000.0;
    double g = 9.8;
};

struct CompositeBodyProperties {
    double m1 = 0.0;
    double m2 = 0.0;
    double m = 0.0;
    double zC = 0.0;
    double Jt = 0.0;
    double Jz = 0.0;
};

CompositeBodyProperties compute_composite_body_mass_properties(
    const CompositeBodyParams& params);

Eigen::Matrix3d compute_zyx_direction_cosine_matrix(const Eigen::Vector3d& theta);

Eigen::Matrix3d compute_zyx_angular_velocity_matrix(const Eigen::Vector3d& theta);

Eigen::Matrix3d compute_zyx_angular_velocity_matrix_derivative(
    const Eigen::Vector3d& theta,
    const Eigen::Vector3d& theta_dot);

Eigen::Matrix3d compute_composite_body_coupling_matrix(
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta);

Eigen::Matrix<double, 6, 6> compute_composite_body_mass_matrix(
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta);

Eigen::Matrix<double, 6, 1> compute_composite_body_rhs_vector(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::Vector3d& theta,
    const Eigen::Vector3d& theta_dot);

double compute_composite_body_kinetic_energy(
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state);

double compute_composite_body_gravity_potential_energy(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state);

double compute_composite_body_total_mechanical_energy(
    const CompositeBodyParams& params,
    const CompositeBodyProperties& properties,
    const Eigen::VectorXd& state);

void simulate_composite_body_dynamics_and_write_csv(
    const CompositeBodyParams& params,
    const Eigen::VectorXd& initial_state,
    const std::string& output_path);
