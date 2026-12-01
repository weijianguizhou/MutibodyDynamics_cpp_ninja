#include "rotation_matrix.hpp"

Eigen::Vector3d compute_rotation_axis_from_direction_cosine_matrix(const Eigen::Matrix3d& A)
{
    Eigen::Vector3d axis;
    axis << A(2, 1) - A(1, 2),
            A(0, 2) - A(2, 0),
            A(1, 0) - A(0, 1);

    const double length = axis.norm();
    if (length < 1e-12)
        return Eigen::Vector3d::UnitZ();

    return axis / length;
}
