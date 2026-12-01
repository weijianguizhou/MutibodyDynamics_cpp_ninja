#pragma once

#include <Eigen/Dense>

Eigen::Matrix3d build_direction_cosine_matrix_from_basis_vectors();

bool check_direction_cosine_matrix_is_orthogonal(
    const Eigen::Matrix3d& A,
    double tolerance = 1e-12);

Eigen::Vector3cd compute_direction_cosine_matrix_eigenvalues(const Eigen::Matrix3d& A);

Eigen::Vector3d compute_rotation_axis_from_direction_cosine_matrix(const Eigen::Matrix3d& A);

double compute_rotation_angle_from_direction_cosine_matrix(const Eigen::Matrix3d& A);

Eigen::Matrix3d build_rodrigues_rotation_matrix(
    const Eigen::Vector3d& axis,
    double angle);

void print_direction_cosine_matrix_checks();
