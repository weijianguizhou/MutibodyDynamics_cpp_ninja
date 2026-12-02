// 计算斜对称矩阵
#include "math.hpp"

using Eigen::Matrix3d;
using Eigen::Vector3d;

Matrix3d skew_matrix(const Vector3d& v)
{
    Matrix3d m;
    m << 0.0, -v(2), v(1),
         v(2), 0.0, -v(0),
         -v(1), v(0), 0.0;
    return m;
}
