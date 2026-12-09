#include "Transform.h"

#include <iostream>

void Pose::printf() {
    std::cout<<"FK: "<<x<<" "<<y<<" "<<z<<" "<<rz<<" "<<ry<<" "<<rx<<std::endl;
}


// ========= 齐次矩阵 -> pose(x,y,z,rz,ry,rx) =========
Pose matrixToPose(const Eigen::Matrix4d& T)
{
    Pose p;

    // 平移
    p.x = T(0,3);
    p.y = T(1,3);
    p.z = T(2,3);

    Eigen::Matrix3d R = T.block<3,3>(0,0);

    // ZYX 外旋欧拉角
    // R = Rz(rz) * Ry(ry) * Rx(rx)
    p.ry = std::asin(-R(2,0));                     // theta (pitch, Ry)
    p.rz = std::atan2(R(1,0), R(0,0));             // psi   (yaw, Rz)
    p.rx = std::atan2(R(2,1), R(2,2));             // phi   (roll, Rx)

    return p;
}

// ========= pose(x,y,z,rz,ry,rx) -> 齐次矩阵 =========
Eigen::Matrix4d poseToMatrix(const Pose& p)
{
    double cx = std::cos(p.rx);
    double sx = std::sin(p.rx);
    double cy = std::cos(p.ry);
    double sy = std::sin(p.ry);
    double cz = std::cos(p.rz);
    double sz = std::sin(p.rz);

    // ZYX 外旋旋转矩阵
    Eigen::Matrix3d R;
    R <<
        cz*cy,                cz*sy*sx - sz*cx,    cz*sy*cx + sz*sx,
        sz*cy,                sz*sy*sx + cz*cx,    sz*sy*cx - cz*sx,
        -sy,                  cy*sx,               cy*cx;

    // 齐次矩阵
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    T.block<3,3>(0,0) = R;
    T(0,3) = p.x;
    T(1,3) = p.y;
    T(2,3) = p.z;

    return T;
}

double deg2rad(double deg)
{
    return deg * M_PI / 180.0;
}

double rad2deg(double rad)
{
    return rad * 180.0 / M_PI;
}