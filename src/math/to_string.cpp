#include "math.hpp"

using std::string;

string to_string(SecondOrderType type)
{
    if (type == SecondOrderType::Minimum)
        return "严格局部极小值";
    if (type == SecondOrderType::Maximum)
        return "严格局部极大值";
    return "无法判定";
}
