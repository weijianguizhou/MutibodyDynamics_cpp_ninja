#include "rotation_matrix.hpp"

Eigen::Matrix3d build_direction_cosine_matrix_from_basis_vectors()
{
    Eigen::Matrix3d A;
    A << 0.0, 0.0, 1.0,
         1.0, 0.0, 0.0,
         0.0, 1.0, 0.0;
    return A;
}
