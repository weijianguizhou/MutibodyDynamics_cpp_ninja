#include "rotation_matrix.hpp"

using Eigen::Matrix3d;

Matrix3d dcm_from_basis_vectors()
{
    Matrix3d A;
    A << 0.0, 0.0, 1.0,
         1.0, 0.0, 0.0,
         0.0, 1.0, 0.0;
    return A;
}
