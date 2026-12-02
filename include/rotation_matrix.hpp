#pragma once

#include <Eigen/Dense>

Eigen::Matrix3d dcm_from_basis_vectors();

bool is_orthogonal(
    const Eigen::Matrix3d& A,
    double tolerance = 1e-12);

Eigen::Vector3cd dcm_eigenvalues(const Eigen::Matrix3d& A);

Eigen::Vector3d rotation_axis(const Eigen::Matrix3d& A);

double rotation_angle(const Eigen::Matrix3d& A);

Eigen::Matrix3d rodrigues_matrix(
    const Eigen::Vector3d& axis,
    double angle);

void print_dcm_checks();
