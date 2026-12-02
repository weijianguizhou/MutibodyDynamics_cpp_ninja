#include "fourbar_dynamics.hpp"

using Eigen::Matrix4d;

Matrix4d mass_matrix(const FourBarParams& params)
{
    Matrix4d M = Matrix4d::Zero();
    M(0, 0) = params.m1;
    M(1, 1) = params.m1;
    M(2, 2) = params.m2;
    M(3, 3) = params.m2;
    return M;
}
