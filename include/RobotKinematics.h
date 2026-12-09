#pragma once
#include <Eigen/Dense>
#include <vector>

class RobotKinematics
{
public:
    RobotKinematics() = default;

    // ===== 构造：使用标定 DH =====
    RobotKinematics(
        const Eigen::Matrix<double,6,4>& dh_matrix,
        const Eigen::Matrix4d& initial_T = Eigen::Matrix4d::Identity(),
        const Eigen::Matrix4d& tool_T    = Eigen::Matrix4d::Identity()
    );

    struct IKOptions
    {
        int max_iter   = 1000;
        double pos_tol = 1e-4;
        double ang_tol = 1e-3;

        double lambda  = 1e-3;
        double k_pos   = 1.0;
        double k_rot   = 0.2;

        // 分阶段：位置误差大于该阈值时，只做位置收敛
        double pos_switch = 5e-4;   // 0.5mm

        // 单步最大关节增量（比 time_step 稳定得多）
        double step_max = 0.02;     // rad，建议 0.01~0.05

        // 是否打印
        int print_every = 50;
    };

    // ===== 设置关节角 =====
    void setJointRad(const Eigen::Matrix<double,6,1>& q_rad);
    Eigen::Matrix<double,6,1> getJointRad() const { return q_rad_; }

    // ===== FK（DH/POE） =====
    Eigen::Matrix4d forward_DH();

    // ===== Jacobian =====
    Eigen::Matrix<double,6,6> computeJacobian();

    // 数值IK
    bool inverseIK_DLS(
        const Eigen::Matrix4d& T_target,
        int max_iter,
        double pos_tol,
        double ang_tol,
        double lambda,
        double k_pos,
        double k_rot,
        double time_step);

    bool inverseIK_DLS(const Eigen::Matrix4d& T_target, const IKOptions& opt);

    // ===== 姿态读取 =====
    Eigen::Matrix4d getFlange() const { return T_flange_; }
    Eigen::Vector3d getPosition() const;
    Eigen::Vector3d getEulerZYX() const;
    Eigen::Quaterniond getQuaternion() const;

public:
    // --------- 机器人结构参数 ---------
    Eigen::Matrix<double,6,4> dh_;    // [alpha, a, theta_offset, d]

    // POE 所需

    std::vector<Eigen::Matrix<double,6,1>> screw_axes_;
    Eigen::Matrix4d M_;    // 末端零位矩阵（可自动从 DH 求）

    // 固定变换
    Eigen::Matrix4d Initial_T_;
    Eigen::Matrix4d Tool_T_;

    // 状态
    Eigen::Vector<double,6> q_rad_;    // 当前关节角（弧度）

    // 运算结果
    Eigen::Matrix4d T_flange_;

};
