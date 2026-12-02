#include "rotation_matrix.hpp"

using Eigen::Matrix3d;
using Eigen::Vector3d;

Vector3d rotation_axis(const Matrix3d& A)
{
    Vector3d axis;
    axis << A(2, 1) - A(1, 2),
            A(0, 2) - A(2, 0),
            A(1, 0) - A(0, 1);

    const double length = axis.norm();
    if (length < 1e-12)
        return Vector3d::UnitZ();

    return axis / length;
}
