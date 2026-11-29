#include <iostream>
#include <windows.h>

#include <Eigen/Dense>
#include "math.hpp"
int main()
{
    SetConsoleOutputCP(CP_UTF8);
    std::cout << "这是我的多体系统动力学大作业。\n";
    std::cout << "下面验证反对称矩阵构建算法，请输入三个数：";
    double a, b, c;
    std::cin >> a >> b >> c;

    Eigen::Vector3d v(a, b, c);

    Eigen::Matrix3d tilde_v = skew(v);
    std::cout << "对应的斜对称矩阵为：\n"
              << tilde_v;


    return 0;
}
