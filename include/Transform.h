#pragma once
#include <Eigen/Dense>
#include <cmath>

struct Pose
{
    double x, y, z;
    double rz, ry, rx;  // ZYX 外旋 (yaw, pitch, roll)

    void printf();
};

// 齐次矩阵 -> Pose（ZYX 外旋）
Pose matrixToPose(const Eigen::Matrix4d& T);

// Pose -> 齐次矩阵（ZYX 外旋）
Eigen::Matrix4d poseToMatrix(const Pose& p);

double deg2rad(double deg);
double rad2deg(double rad);