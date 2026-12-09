#include "RobotKinematics.h"
#include <cmath>
#include "iostream"

static Eigen::Matrix<double,6,1> clampStep6(
    const Eigen::Matrix<double,6,1>& dq,
    double step_max)
{
    double m = dq.cwiseAbs().maxCoeff();
    if (m > step_max && m > 1e-12) {
        return dq * (step_max / m);
    }
    return dq;
}


// ---- 基本变换 ----
static Eigen::Matrix4d RotZ(double t){
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    T(0,0)=cos(t); T(0,1)=-sin(t);
    T(1,0)=sin(t); T(1,1)=cos(t);
    return T;
}

static Eigen::Matrix4d RotX(double a){
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    T(1,1)=cos(a); T(1,2)=-sin(a);
    T(2,1)=sin(a); T(2,2)=cos(a);
    return T;
}

static Eigen::Matrix4d TransZ(double d){
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    T(2,3)=d;
    return T;
}

static Eigen::Matrix4d TransX(double a){
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    T(0,3)=a;
    return T;
}

RobotKinematics::RobotKinematics(
    const Eigen::Matrix<double,6,4>& dh_matrix,
    const Eigen::Matrix4d& initial_T,
    const Eigen::Matrix4d& tool_T)
{
    dh_ = dh_matrix;
    q_rad_.setZero();
    Initial_T_ = initial_T;
    Tool_T_ = tool_T;
}

void RobotKinematics::setJointRad(const Eigen::Vector<double,6>& q_rad)
{
    q_rad_ = q_rad;
}

Eigen::Matrix4d RobotKinematics::forward_DH()
{
    Eigen::Matrix4d T = Initial_T_;

    for (int i = 0; i < 6; ++i)
    {
        double alpha = dh_(i,0) * M_PI / 180.0;          // DH 中的 alpha（度 → 弧度）
        double a     = dh_(i,1);
        double theta = dh_(i,2) * M_PI / 180.0 + q_rad_(i); // theta_offset（度）+ 关节角（弧度）
        double d     = dh_(i,3);

        Eigen::Matrix4d A;
        A <<
            std::cos(theta),                       -std::sin(theta),                        0.0,           a,
            std::sin(theta) * std::cos(alpha),     std::cos(theta) * std::cos(alpha),     -std::sin(alpha),  -d * std::sin(alpha),
            std::sin(theta) * std::sin(alpha),     std::cos(theta) * std::sin(alpha),      std::cos(alpha),   d * std::cos(alpha),
            0.0,                                   0.0,                                    0.0,               1.0;

        T = T * A;
    }

    T_flange_ = T * Tool_T_;
    return T_flange_;
}

Eigen::Vector3d RobotKinematics::getPosition() const
{
    return T_flange_.block<3,1>(0,3);
}

Eigen::Vector3d RobotKinematics::getEulerZYX() const
{
    Eigen::Matrix3d R = T_flange_.block<3,3>(0,0);
    return R.eulerAngles(2,1,0);
}

Eigen::Quaterniond RobotKinematics::getQuaternion() const
{
    Eigen::Matrix3d R = T_flange_.block<3,3>(0,0);
    return Eigen::Quaterniond(R);
}

Eigen::Matrix<double,6,6> RobotKinematics::computeJacobian()
{
    Eigen::Matrix<double,6,6> J;
    Eigen::Matrix4d T = Initial_T_;

    Eigen::Matrix4d T_list[7];
    T_list[0] = Initial_T_;

    // === 构建 MDH 坐标系 {i} ===
    for (int i = 0; i < 6; ++i)
    {
        double alpha = dh_(i,0) * M_PI / 180.0;
        double a     = dh_(i,1);
        double theta = dh_(i,2) * M_PI / 180.0 + q_rad_(i);
        double d     = dh_(i,3);

        Eigen::Matrix4d A;
        A <<
            cos(theta), -sin(theta), 0, a,
            sin(theta)*cos(alpha), cos(theta)*cos(alpha), -sin(alpha), -d*sin(alpha),
            sin(theta)*sin(alpha), cos(theta)*sin(alpha),  cos(alpha),  d*cos(alpha),
            0, 0, 0, 1;

        T = T * A;
        T_list[i+1] = T;   // 注意：这是 {i+1}
    }

    // === 末端点 ===
    Eigen::Vector3d pe =
        (T_list[6] * Tool_T_).block<3,1>(0,3);

    // === MDH Jacobian ===
    for (int i = 0; i < 6; ++i)
    {
        Eigen::Vector3d zi = T_list[i+1].block<3,1>(0,2); // ★ z_i
        Eigen::Vector3d pi = T_list[i+1].block<3,1>(0,3); // ★ p_i

        J.block<3,1>(0,i) = zi.cross(pe - pi);
        J.block<3,1>(3,i) = zi;
    }

    return J;
}

bool RobotKinematics::inverseIK_DLS(
    const Eigen::Matrix4d& T_target,
    int max_iter,
    double pos_tol,
    double ang_tol,
    double lambda,
    double k_pos,
    double k_rot,
    double time_step)
{
    IKOptions opt;
    opt.max_iter = max_iter;
    opt.pos_tol  = pos_tol;
    opt.ang_tol  = ang_tol;
    opt.lambda   = lambda;
    opt.k_pos    = k_pos;
    opt.k_rot    = k_rot;

    // 兼容：把 time_step 映射到 step_max（一个合理的做法）
    // 你之前 q_rad_ += qdot * time_step
    // 现在改为：每步最大关节增量，给个经验换算
    opt.step_max = std::max(1e-4, 20.0 * time_step); // 例如 time_step=0.001 -> step_max=0.02

    // 分阶段阈值给一个默认值
    opt.pos_switch = 5e-4;
    opt.print_every = 50;

    return inverseIK_DLS(T_target, opt);
}


bool RobotKinematics::inverseIK_DLS(
    const Eigen::Matrix4d& T_target,
    const IKOptions& opt)
{
    int end_iter = 0;

    for (int iter = 0; iter < opt.max_iter; ++iter)
    {
        // 1) FK
        forward_DH();

        // 2) 当前 / 目标
        const Eigen::Vector3d p_cur = getPosition();
        const Eigen::Matrix3d R_cur = T_flange_.block<3,3>(0,0);

        const Eigen::Vector3d p_des = T_target.block<3,1>(0,3);
        const Eigen::Matrix3d R_des = T_target.block<3,3>(0,0);

        // 3) 位置误差
        const Eigen::Vector3d e_p = p_des - p_cur;
        const double pos_err = e_p.norm();

        // 4) 姿态误差（SO(3)）
        const Eigen::Matrix3d R_err = R_des * R_cur.transpose();
        Eigen::AngleAxisd aa(R_err);

        double angle = aa.angle();
        Eigen::Vector3d axis = aa.axis();
        if (angle > M_PI) {
            angle = 2.0 * M_PI - angle;
            axis = -axis;
        }
        const Eigen::Vector3d e_R = axis * angle;

        // 5) 收敛判定
        if (pos_err < opt.pos_tol && angle < opt.ang_tol) {
            if (opt.print_every > 0)
                std::cout << "最终迭代次数： " << iter << std::endl;
            return true;
        }

        // ============================================================
        // 6) 分阶段：先位置后姿态（关键提速点）
        //    pos_err > pos_switch 时：只做位置，不锁死姿态自由度
        // ============================================================
        const bool position_only = (pos_err > opt.pos_switch);

        Eigen::Matrix<double,6,1> twist;
        twist.setZero();
        twist.head<3>() = opt.k_pos * e_p;
        // ===== 方案 A：末段姿态加权 =====
        if (!position_only)
        {
            double k_rot_eff = opt.k_rot;

            // 当位置已经非常准时，加快姿态收敛
            if (pos_err < opt.pos_switch * 0.2)
                k_rot_eff *= 3.0;     // 可调：2~5 都是安全区

            if (pos_err < opt.pos_switch * 0.05)
                k_rot_eff *= 2.0;     // 最后再推一把（可选）

            twist.tail<3>() = k_rot_eff * e_R;
        }

        // 7) Jacobian + DLS
        const Eigen::Matrix<double,6,6> J = computeJacobian();
        const Eigen::Matrix<double,6,6> I = Eigen::Matrix<double,6,6>::Identity();
        const Eigen::Matrix<double,6,6> A =
            (J * J.transpose()) + (opt.lambda * opt.lambda) * I;

        Eigen::Matrix<double,6,1> qdot =
            J.transpose() * A.inverse() * twist;

        // ============================================================
        // 8) 单步限幅（比 time_step 更稳、更快、更可控）
        // ============================================================
        qdot = clampStep6(qdot, opt.step_max);

        // 9) 更新
        q_rad_ += qdot;

        end_iter = iter;
    }

    if (opt.print_every > 0)
        std::cout << "最终迭代次数： " << end_iter << std::endl;

    return false;
}
