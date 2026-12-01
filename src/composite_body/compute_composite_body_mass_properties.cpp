#include "composite_body.hpp"

#include <cmath>

CompositeBodyProperties compute_composite_body_mass_properties(
    const CompositeBodyParams& params)
{
    const double pi = std::acos(-1.0);

    CompositeBodyProperties properties;
    properties.m1 = params.rho * pi * params.R * params.R * params.H1 / 3.0;
    properties.m2 = params.rho * pi * params.R * params.R * params.H2;
    properties.m = properties.m1 + properties.m2;
    properties.zC =
        (params.H1 * params.H1 - 6.0 * params.H2 * params.H2) /
        (4.0 * (params.H1 + 3.0 * params.H2));

    const double Jt1 =
        3.0 / 20.0 * properties.m1 * params.R * params.R +
        1.0 / 10.0 * properties.m1 * params.H1 * params.H1;
    const double Jz1 =
        3.0 / 10.0 * properties.m1 * params.R * params.R;
    const double Jt2 =
        1.0 / 4.0 * properties.m2 * params.R * params.R +
        1.0 / 3.0 * properties.m2 * params.H2 * params.H2;
    const double Jz2 =
        1.0 / 2.0 * properties.m2 * params.R * params.R;

    properties.Jt = Jt1 + Jt2;
    properties.Jz = Jz1 + Jz2;
    return properties;
}
