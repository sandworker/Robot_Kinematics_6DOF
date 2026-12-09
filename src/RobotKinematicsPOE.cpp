#include "RobotKinematicsPOE.h"
#include <cmath>
#include <iostream>
#include <algorithm>

using std::cout;
using std::endl;

// ============================================================
// IKOptions
// ============================================================

RobotKinematicsPOE::IKOptions::IKOptions()
{
    max_iter = 1000;
    pos_tol = 1e-6;
    ang_tol = 1e-6;

    lambda = 1e-3;
    lambda_min = 1e-4;
    lambda_max = 1e-2;

    k_pos = 1.0;
    k_rot = 0.2;

    step_max = 0.05;

    enable_adaptive_lambda = true;
    enable_joint_limit = true;

    mode = IKMode::Continuous;

    print_every = 0;
}

// ============================================================
// 主值化工具
// ============================================================

double RobotKinematicsPOE::wrapToPi(double x) //判断，-720 -- +720
{
    while (x >  M_PI) x -= 2.0 * M_PI;
    while (x < -M_PI) x += 2.0 * M_PI;
    return x;
}

RobotKinematicsPOE::Vec6 RobotKinematicsPOE::wrapVecToPi(const Vec6& q)
{
    Vec6 out = q;
    for (int i = 0; i < 6; ++i)
    {
        out(i) = wrapToPi(out(i));
    }
    return out;
}

// ============================================================
// 构造 / 初始化 最先传入执行
// ============================================================

RobotKinematicsPOE::RobotKinematicsPOE()
{
    dh_.setZero();
    M_ = Eigen::Matrix4d::Identity();
    q_rad_.setZero();
    q_min_ = Vec6::Constant(-2.0 * M_PI);
    q_max_ = Vec6::Constant( 2.0 * M_PI);
    has_joint_limits_ = false;
    T_flange_ = Eigen::Matrix4d::Identity(); //法兰的transform
}

RobotKinematicsPOE::RobotKinematicsPOE(
    const Eigen::Matrix<double, 6, 4>& dh_matrix)
{
    dh_ = dh_matrix;
    M_ = Eigen::Matrix4d::Identity();
    q_rad_.setZero();
    q_min_ = Vec6::Constant(-2.0 * M_PI);
    q_max_ = Vec6::Constant( 2.0 * M_PI);
    has_joint_limits_ = false;
    T_flange_ = Eigen::Matrix4d::Identity();

    buildPOEFromDH();
}

// ============================================================
// Getter / Setter
// ============================================================

void RobotKinematicsPOE::setJointRad(const Vec6& q_rad)
{
    q_rad_ = q_rad;
}

RobotKinematicsPOE::Vec6 RobotKinematicsPOE::getJointRad() const
{
    return q_rad_;
}

void RobotKinematicsPOE::setJointLimits(const Vec6& q_min, const Vec6& q_max)
{
    q_min_ = q_min;
    q_max_ = q_max;
    has_joint_limits_ = true;
}

RobotKinematicsPOE::Vec6 RobotKinematicsPOE::getJointMin() const
{
    return q_min_;
}

RobotKinematicsPOE::Vec6 RobotKinematicsPOE::getJointMax() const
{
    return q_max_;
}

Eigen::Matrix4d RobotKinematicsPOE::getFlange() const
{
    return T_flange_;
}

const std::vector<RobotKinematicsPOE::Vec6>& RobotKinematicsPOE::getScrewAxes() const
{
    return screw_axes_;
}

const Eigen::Matrix4d& RobotKinematicsPOE::getHomeM() const
{
    return M_;
}

// ============================================================
// 内部工具
// ============================================================

RobotKinematicsPOE::Vec6 RobotKinematicsPOE::clampStep6(
    const Vec6& dq,
    double step_max)
{
    double m = dq.cwiseAbs().maxCoeff();
    if (m > step_max && m > 1e-12)
    {
        return dq * (step_max / m);
    }
    return dq;
}

double RobotKinematicsPOE::clampValue(double x, double lo, double hi)
{
    return std::max(lo, std::min(hi, x));
}

RobotKinematicsPOE::Vec6 RobotKinematicsPOE::clampToJointLimits(
    const Vec6& q,
    const Vec6& q_min,
    const Vec6& q_max)
{
    Vec6 out = q;
    for (int i = 0; i < 6; ++i)
    {
        out(i) = clampValue(out(i), q_min(i), q_max(i));
    }
    return out;
}

// 向量 -> 反对称矩阵（本质为想用指数积来进行）
Eigen::Matrix3d RobotKinematicsPOE::VecToso3(const Eigen::Vector3d& w) //轴角形式，或者说指数积
{
    Eigen::Matrix3d W;
    W << 0.0,   -w.z(),  w.y(),
         w.z(),  0.0,   -w.x(),
        -w.y(),  w.x(),  0.0;
    return W;
}

// 反对称矩阵 -> 向量
Eigen::Vector3d RobotKinematicsPOE::so3ToVec(const Eigen::Matrix3d& so3mat)
{
    return Eigen::Vector3d(so3mat(2,1), so3mat(0,2), so3mat(1,0));
}

// 6维螺旋轴 -> se(3)也就是T 4x4
Eigen::Matrix4d RobotKinematicsPOE::VecTose3(const Vec6& S)
{
    Eigen::Matrix4d se3 = Eigen::Matrix4d::Zero();
    se3.block<3,3>(0,0) = VecToso3(S.head<3>());
    se3.block<3,1>(0,3) = S.tail<3>();
    return se3;
}

// 伴随矩阵 S_B=Ad_TS_·A
RobotKinematicsPOE::Mat6 RobotKinematicsPOE::Adjoint(const Eigen::Matrix4d& T)
{
    Mat6 Ad = Mat6::Zero();

    Eigen::Matrix3d R = T.block<3,3>(0,0);
    Eigen::Vector3d p = T.block<3,1>(0,3);

    Eigen::Matrix3d p_hat = VecToso3(p);

    Ad.block<3,3>(0,0) = R;
    Ad.block<3,3>(3,3) = R;
    Ad.block<3,3>(3,0) = p_hat * R;

    return Ad;
}

// Rodrigues 公式
Eigen::Matrix3d RobotKinematicsPOE::MatrixExp3(
    const Eigen::Vector3d& w,
    double theta)
{
    double wn = w.norm();//欧几里德范数
    if (wn < 1e-12 || std::fabs(theta) < 1e-12)
    {
        return Eigen::Matrix3d::Identity();
    }

    Eigen::Vector3d w_unit = w / wn;
    Eigen::Matrix3d W = VecToso3(w_unit); //向量 2 反对称矩阵

    return Eigen::Matrix3d::Identity()
         + std::sin(theta) * W
         + (1.0 - std::cos(theta)) * W * W;
}

// exp(se3) -> SE3 螺旋轴和关节变量
Eigen::Matrix4d RobotKinematicsPOE::MatrixExp6(
    const Vec6& S,
    double theta)
{
    Eigen::Vector3d w = S.head<3>();
    Eigen::Vector3d v = S.tail<3>();

    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();

    // prismatic
    if (w.norm() < 1e-12)
    {
        T.block<3,1>(0,3) = v * theta;
        return T;
    }

    Eigen::Vector3d w_unit = w.normalized();
    Eigen::Matrix3d W = VecToso3(w_unit);

    Eigen::Matrix3d R =
        Eigen::Matrix3d::Identity()
        + std::sin(theta) * W
        + (1.0 - std::cos(theta)) * W * W;

    Eigen::Matrix3d G =
        Eigen::Matrix3d::Identity() * theta
        + (1.0 - std::cos(theta)) * W
        + (theta - std::sin(theta)) * W * W;

    T.block<3,3>(0,0) = R;
    T.block<3,1>(0,3) = G * v;

    return T;
}

// log(SE3) -> 6维 twist
RobotKinematicsPOE::Vec6 RobotKinematicsPOE::MatrixLog6(const Eigen::Matrix4d& T)
{
    Vec6 xi;
    xi.setZero();

    Eigen::Matrix3d R = T.block<3,3>(0,0);
    Eigen::Vector3d p = T.block<3,1>(0,3);

    double acos_input = (R.trace() - 1.0) * 0.5;
    acos_input = std::min(1.0, std::max(-1.0, acos_input));
    double theta = std::acos(acos_input);

    if (theta < 1e-10)
    {
        xi.head<3>().setZero();
        xi.tail<3>() = p;
        return xi;
    }

    Eigen::Matrix3d so3mat =
        theta / (2.0 * std::sin(theta)) * (R - R.transpose());

    Eigen::Vector3d wtheta = so3ToVec(so3mat);
    Eigen::Matrix3d W = so3mat / theta;

    Eigen::Matrix3d G_inv =
        Eigen::Matrix3d::Identity() / theta
        - 0.5 * W
        + (1.0 / theta - 0.5 / std::tan(theta / 2.0)) * W * W;

    Eigen::Vector3d v = G_inv * p;

    xi.head<3>() = wtheta;
    xi.tail<3>() = v * theta;
    return xi;
}

// DH 单节变换
Eigen::Matrix4d RobotKinematicsPOE::DH_A(
    double alpha, double a, double theta, double d)
{
    Eigen::Matrix4d A;
    A <<
        std::cos(theta),                        -std::sin(theta),                       0.0,               a,
        std::sin(theta) * std::cos(alpha),      std::cos(theta) * std::cos(alpha),    -std::sin(alpha),  -d * std::sin(alpha),
        std::sin(theta) * std::sin(alpha),      std::cos(theta) * std::sin(alpha),     std::cos(alpha),   d * std::cos(alpha),
        0.0,                                    0.0,                                   0.0,               1.0;
    return A;
}
////******上方均为所需工具函数******////

// ============================================================
// 从 DH 自动构建 POE
// ============================================================

Eigen::Matrix4d RobotKinematicsPOE::forward_DH_Zero() const //从DH得到零点矩阵
{
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();

    for (int i = 0; i < 6; ++i)
    {
        double alpha = dh_(i,0) * M_PI / 180.0; //deg2rad
        double a     = dh_(i,1);
        double theta = dh_(i,2) * M_PI / 180.0;
        double d     = dh_(i,3);

        T = T * DH_A(alpha, a, theta, d); //DH_A为从DH参数转换为位移旋转矩阵
    }

    return T;
}

// D-H 2 POE CORE CODE A_i=Rx(αi−1)⋅Tx(ai−1)⋅Rz(θi)⋅Tz(di)
void RobotKinematicsPOE::buildPOEFromDH()
{
    screw_axes_.clear();
    screw_axes_.reserve(6);

    M_ = forward_DH_Zero();
    std::cout<<"M_: "<<std::endl<< M_<<std::endl;

    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();

    for (int i = 0; i < 6; ++i) //6_DOF pure D_H
    {
        double alpha = dh_(i,0) * M_PI / 180.0;
        double a     = dh_(i,1);
        double theta = dh_(i,2) * M_PI / 180.0;
        double d     = dh_(i,3);

        Eigen::Matrix4d Rx = Eigen::Matrix4d::Identity(); //build R_x 4x4
        Rx(1,1) = std::cos(alpha);  Rx(1,2) = -std::sin(alpha);
        Rx(2,1) = std::sin(alpha);  Rx(2,2) =  std::cos(alpha);

        Eigen::Matrix4d Tx = Eigen::Matrix4d::Identity();// build T_x 4x4
        Tx(0,3) = a;

        Eigen::Matrix4d T_joint = T * Rx * Tx; //calculate DH //提取旋量轴，确保在零位

        Eigen::Vector3d w = T_joint.block<3,1>(0,2); //get axis Z
        Eigen::Vector3d q = T_joint.block<3,1>(0,3); //get position

        Vec6 S;
        S.head<3>() = w; //零位时，关节轴的位置
        S.tail<3>() = -w.cross(q);
        screw_axes_.push_back(S); //POE (w,v)

        T = T_joint;

        Eigen::Matrix4d Rz = Eigen::Matrix4d::Identity(); //build R_z 4x4
        Rz(0,0) =  std::cos(theta);  Rz(0,1) = -std::sin(theta);
        Rz(1,0) =  std::sin(theta);  Rz(1,1) =  std::cos(theta);

        Eigen::Matrix4d Tz = Eigen::Matrix4d::Identity(); //build T_z 4x4
        Tz(2,3) = d;

        T = T * Rz * Tz; //下一个轴 A_i+1
    }

    Eigen::Matrix<double, 6, 6> Slist;
    Slist.setZero();
    for (size_t i = 0; i < screw_axes_.size() && i < 6; ++i)
    {
        Slist.col(static_cast<int>(i)) = screw_axes_[i];
    }
    std::cout << "螺旋轴 Slist =" << std::endl; //六个旋量竖排 w_xyz v_xyz == 6x6
    std::cout << Slist << std::endl;
}

// ============================================================
// POE正运动学
// ============================================================

Eigen::Matrix4d RobotKinematicsPOE::forward_POE()
{
    T_flange_ = forward_POE(q_rad_);
    return T_flange_;
}

//通过POE方式拿到零点位姿
Eigen::Matrix4d RobotKinematicsPOE::forward_POE(const Vec6& q) const
{
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();

    for (int i = 0; i < 6; ++i)
    {
        T = T * MatrixExp6(screw_axes_[i], q(i)); //MatrixExp6()指数映射函数
    }

    return T * M_;
}

// ============================================================
// 姿态读取
// ============================================================

Eigen::Vector3d RobotKinematicsPOE::getPosition() const
{
    return T_flange_.block<3,1>(0,3);
}

Eigen::Vector3d RobotKinematicsPOE::getEulerZYX() const //欧拉角ZYX
{
    Eigen::Matrix3d R = T_flange_.block<3,3>(0,0);
    return R.eulerAngles(2,1,0);
}

Eigen::Quaterniond RobotKinematicsPOE::getQuaternion() const //四元数形式
{
    Eigen::Matrix3d R = T_flange_.block<3,3>(0,0);
    return Eigen::Quaterniond(R);
}

// ============================================================
// Jacobian
// ============================================================

RobotKinematicsPOE::Mat6 RobotKinematicsPOE::computeSpaceJacobian() const
{
    return computeSpaceJacobian(q_rad_);
}

RobotKinematicsPOE::Mat6 RobotKinematicsPOE::computeBodyJacobian() const
{
    return computeBodyJacobian(q_rad_);
}

RobotKinematicsPOE::Mat6 RobotKinematicsPOE::computeSpaceJacobian(const Vec6& q) const
{
    if (screw_axes_.size() != 6)
    {
        Mat6 J;
        J.setZero();
        return J;
    }

    std::vector<Eigen::Matrix4d> frames;
    Eigen::Matrix4d T_end = Eigen::Matrix4d::Identity();

    computePrefixFrames(q, frames, T_end);

    return computeSpaceJacobianFromFrames(frames);
}
RobotKinematicsPOE::Mat6 RobotKinematicsPOE::computeBodyJacobian(const Vec6& q) const
{
    Eigen::Matrix4d T = forward_POE(q);
    Mat6 Js = computeSpaceJacobian(q);
    return Adjoint(T.inverse()) * Js;
}

// ============================================================
// IK 辅助
// ============================================================

bool RobotKinematicsPOE::withinJointLimits(const Vec6& q) const
{
    if (!has_joint_limits_)
        return true;

    for (int i = 0; i < 6; ++i)
    {
        if (q(i) < q_min_(i) || q(i) > q_max_(i))
        {
            return false;
        }
    }
    return true;
}

double RobotKinematicsPOE::adaptiveLambda(const Mat6& J, const IKOptions& opt) const //自适应阻尼 阻尼最小二乘法
{
    Mat6 A = J * J.transpose();

    double detA = A.determinant();
    if (!std::isfinite(detA) || detA < 0.0)
        detA = 0.0;

    double traceA = A.trace();
    double sigma = detA / std::pow(traceA / 6.0 + 1e-12, 6);

    double t = 1.0 / (sigma + 1e-9);
    double lambda = opt.lambda * std::sqrt(t);

    if (!std::isfinite(lambda))
        lambda = opt.lambda_max;

    lambda = clampValue(lambda, opt.lambda_min, opt.lambda_max);
    return lambda;
}

double RobotKinematicsPOE::computeAdaptiveStepMax( //自适应步长
    double pos_err,
    double ang_err,
    const IKOptions& opt) const
{
    const double e = opt.k_pos * pos_err + opt.k_rot * ang_err;

    double step_max_eff = 0.02 + 0.6 * e;

    // 给一个合理范围
    if (step_max_eff < 0.02) step_max_eff = 0.02;
    if (step_max_eff > opt.step_max) step_max_eff = opt.step_max;

    return step_max_eff;
}
////*********************全局搜索种子***************************////
std::vector<RobotKinematicsPOE::Vec6> RobotKinematicsPOE::buildGlobalSeeds(const Vec6& q_seed) const
{
    std::vector<Vec6> seeds;

    // 1) 用户 seed
    seeds.push_back(q_seed);

    // 2) 主值化后的 seed
    seeds.push_back(wrapVecToPi(q_seed));

    // 3) 全零
    seeds.push_back(Vec6::Zero());

    // 4) 典型姿态
    Vec6 s;

    s.setZero();
    s(1) =  M_PI / 2.0;
    seeds.push_back(s);

    s.setZero();
    s(1) = -M_PI / 2.0;
    seeds.push_back(s);

    s.setZero();
    s(3) =  M_PI / 2.0;
    seeds.push_back(s);

    s.setZero();
    s(3) = -M_PI / 2.0;
    seeds.push_back(s);

    s.setZero();
    s(5) =  M_PI;
    seeds.push_back(s);

    s.setZero();
    s(0) =  M_PI;
    seeds.push_back(s);

    s.setZero();
    s(0) = -M_PI;
    seeds.push_back(s);

    // 5) 一些组合
    s.setZero();
    s(1) =  M_PI / 2.0;
    s(3) =  M_PI / 2.0;
    seeds.push_back(s);

    s.setZero();
    s(1) = -M_PI / 2.0;
    s(3) = -M_PI / 2.0;
    seeds.push_back(s);

    s.setZero();
    s(1) =  M_PI / 2.0;
    s(5) =  M_PI;
    seeds.push_back(s);

    s.setZero();
    s(1) = -M_PI / 2.0;
    s(5) =  M_PI;
    seeds.push_back(s);

    // 去重
    std::vector<Vec6> unique_seeds;
    const double eps = 1e-10;

    for (size_t i = 0; i < seeds.size(); ++i)
    {
        Vec6 candidate = wrapVecToPi(seeds[i]);

        bool duplicated = false;
        for (size_t j = 0; j < unique_seeds.size(); ++j)
        {
            if ((candidate - unique_seeds[j]).norm() < eps)
            {
                duplicated = true;
                break;
            }
        }

        if (!duplicated)
        {
            unique_seeds.push_back(candidate);
        }
    }

    return unique_seeds;
}

// ============================================================
// 单次 IK 接口
// ============================================================

void RobotKinematicsPOE::computePrefixFrames(
    const Vec6& q,
    std::vector<Eigen::Matrix4d>& frames,
    Eigen::Matrix4d& T_end) const
{
    frames.clear();
    frames.resize(6, Eigen::Matrix4d::Identity());

    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();

    for (int i = 0; i < 6; ++i)
    {
        T = T * MatrixExp6(screw_axes_[i], q(i)); //POE的坐标轴拆解
        frames[i] = T; //存贮
    }

    T_end = T * M_;
}

RobotKinematicsPOE::Mat6 RobotKinematicsPOE::computeSpaceJacobianFromFrames(
    const std::vector<Eigen::Matrix4d>& frames) const
{
    Mat6 J;
    J.setZero();

    if (screw_axes_.size() != 6 || frames.size() != 6)
    {
        return J;
    }

    J.col(0) = screw_axes_[0];

    for (int i = 1; i < 6; ++i)
    {
        J.col(i) = Adjoint(frames[i - 1]) * screw_axes_[i];
    }

    return J;
}

double limit_vel = 0.5;
////****************************伪逆求解方式，当伪逆存在问题，启用阻尼最小二乘DLS**********************////
bool RobotKinematicsPOE::inverseIK(
    const Eigen::Matrix4d& T_target,
    const Vec6& q_seed,
    Vec6& q_out,
    const IKOptions& opt,
    int& out_iter) const
{
    Vec6 q = q_seed;

    if (opt.mode == IKMode::GlobalSearch)
    {
        q = wrapVecToPi(q);
    }

    if (has_joint_limits_ && opt.enable_joint_limit)
    {
        q = clampToJointLimits(q, q_min_, q_max_);
    }

    // 比原来宽松一些，避免过早因为“几乎不变”就退出
    const double stall_pos_eps = 1e-14;
    const double stall_ang_eps = 1e-14;
    const int stall_max_count = 200;

    double prev_pos_err = std::numeric_limits<double>::infinity();
    double prev_ang_err = std::numeric_limits<double>::infinity();
    int stall_count = 0;

    for (int iter = 0; iter < opt.max_iter; ++iter)
    {
        std::vector<Eigen::Matrix4d> frames;
        Eigen::Matrix4d T_cur = Eigen::Matrix4d::Identity();

        computePrefixFrames(q, frames, T_cur);

        Eigen::Matrix4d T_err = T_target * T_cur.inverse();
        Vec6 err = MatrixLog6(T_err);

        // 保持你当前 MatrixLog6 的约定：
        // head<3> = 角误差, tail<3> = 位置误差
        double ang_err = err.head<3>().norm();
        double pos_err = err.tail<3>().norm();

        if (pos_err < opt.pos_tol && ang_err < opt.ang_tol)
        {
            q_out = q;

            if (opt.mode == IKMode::GlobalSearch)
            {
                q_out = wrapVecToPi(q_out);
            }

            out_iter = iter + 1;
            return true;
        }

        // stall 检测保留，但放宽
        if (std::fabs(pos_err - prev_pos_err) < stall_pos_eps &&
            std::fabs(ang_err - prev_ang_err) < stall_ang_eps)
        {
            ++stall_count;
        }
        else
        {
            stall_count = 0;
        }

        prev_pos_err = pos_err;
        prev_ang_err = ang_err;

        if (stall_count >= stall_max_count)
        {
            q_out = q;

            if (opt.mode == IKMode::GlobalSearch)
            {
                q_out = wrapVecToPi(q_out);
            }

            out_iter = iter + 1;
            return false;
        }

        // 直接用完整误差，不再像原来那样额外用 k_pos/k_rot 再缩一次
        Vec6 delta_x = err;

        Mat6 Js = computeSpaceJacobianFromFrames(frames);

        // 和 solveIK 一样，使用纯伪逆主更新
        // 但为了数值稳定，遇到明显病态时退回一个很小阻尼
        Mat6 JJt = Js * Js.transpose();

        // 误差自适应 alpha，直接沿用 solveIK 风格
        double total_err = pos_err + ang_err;
        double alpha = 1.0;
        if (total_err > 0.5)
        {
            alpha = 0.1;
        }
        else if (total_err > 0.1)
        {
            alpha = 0.5;
        }
        else if (total_err > 0.05)
        {
            alpha = 1.0;
        }
        else
        {
            alpha = 1.0;
        }

        Vec6 dq = Vec6::Zero();

        // 条件数/行列式判断不做太复杂，优先保持 solveIK 风格
        // 纯伪逆主路径
        double detJJt = JJt.determinant();

        if (std::isfinite(detJJt) && std::fabs(detJJt) > 1e-10)
        {
            dq = Js.transpose() * JJt.inverse() * delta_x;
        }
        else
        {
            // 只在明显不可逆时，退回一个很小阻尼，避免直接炸掉 Mat6::Identity()单位阵
            ////***下方为标准DLS形式***////
            const double lambda_fallback = 1e-5;
            Mat6 A = JJt + (lambda_fallback * lambda_fallback) * Mat6::Identity();
            dq = Js.transpose() * A.ldlt().solve(delta_x);
        }

        dq *= alpha;

        // 不再像原 inverseIK 那样 aggressively clamp
        // 这里只保留一个很宽的保险，防止极端 case 爆步
        const double hard_step_max = std::max(0.5, opt.step_max * 10.0);
        dq = clampStep6(dq, hard_step_max);

        bool speed = false;
        for (int i = 0; i < 6; ++i) {
            if (dq[i] > limit_vel) {
                speed = true;
                break;
            }
        }
        // if (speed == true)std::cout<<"关节超速！！！！"<<std::endl;

        q += dq;

        if (has_joint_limits_ && opt.enable_joint_limit)
        {
            q = clampToJointLimits(q, q_min_, q_max_);
        }

        if (opt.print_every > 0 && (iter % opt.print_every == 0))
        {
            std::cout << "[IK] iter = " << iter
                      << ", pos_err = " << pos_err
                      << ", ang_err = " << ang_err
                      << ", alpha = " << alpha
                      << ", dq_norm = " << dq.norm()
                      << ", stall_count = " << stall_count
                      << ", mode = " << (opt.mode == IKMode::Continuous ? "Continuous" : "GlobalSearch")
                      << std::endl;
        }
    }

    q_out = q;

    if (opt.mode == IKMode::GlobalSearch)
    {
        q_out = wrapVecToPi(q_out);
    }

    out_iter = opt.max_iter;
    return false;
}
////solve IK ////
bool RobotKinematicsPOE::solveIK(
    const Eigen::Matrix4d T_target,
    const Vec6 &q_seed,
    Vec6 &q_out,
    const IKOptions &opt,
    int& outiter) const
{
    constexpr int kDof = 6;
    std::vector<Eigen::Matrix4d> frames;
    outiter = 0;
    Vec6 q = q_seed;
    bool success = false;

    for (outiter = 0; outiter < opt.max_iter; ++outiter) {
        Eigen::Matrix4d T_cur = Eigen::Matrix4d::Identity();
        computePrefixFrames(q, frames, T_cur); //获取正解和每个关节的齐次矩阵
        auto T_err = T_target * T_cur.inverse();

        Vec6 vec_error = MatrixLog6(T_err); //取对数 ==微分

        const auto& p_err = vec_error.head<3>();
        const auto& phi = vec_error.tail<3>();

        double final_pos_err = p_err.norm();
        double final_ang_err = phi.norm();

        if (p_err.norm() < opt.pos_tol &&phi.norm() < opt.ang_tol) {
            q_out = q;
            success = true;
            return true;
        }

        //计算雅可比矩阵
        Mat6 Js = computeSpaceJacobianFromFrames(frames);

        Vec6 delta_x = vec_error;
        double err = p_err.norm() + phi.norm();
        double alpha = 1.0;
        if (err > 0.5) {
            alpha = 0.1;
        } else if (err > 0.1) {
            alpha = 0.5;
        } else if (err > 0.05) {
            alpha = 1.0;
        }
        //伪逆求解
        Eigen::VectorXd delta_q = Js.transpose() * (Js * Js.transpose()).inverse() * delta_x;
        delta_q *= alpha;


        bool speed = false;
        for (int i = 0; i < 6; ++i) {
            if (delta_q[i] > limit_vel) {
                speed = true;
                break;
            }
        }
        // if (speed == true)std::cout<<"关节超速！！！！"<<std::endl;


        if (delta_q.size() != q.size()) {
            throw std::runtime_error("增量向量维度不一致");
        }

        for (int i = 0; i < static_cast<int>(q.size()); ++i) {
            q[i] += delta_q[i];
        }

        if (outiter > opt.max_iter) {
            q_out = q;
            success = false;
            return false;
        }
    }
    return false;
}

// ============================================================
// Analytic IK
// ============================================================
Eigen::Vector3d RobotKinematicsPOE::computeWristCenter(
    const Eigen::Matrix4d& T_target) const {
    const Eigen::Matrix3d R = T_target.block<3, 3>(0, 0);
    const Eigen::Vector3d p = T_target.block<3, 1>(0, 3);

    return p - 0.1925 * R.col(2);
}
////*****************************解析法**************************************////
//前三轴求解
std::vector<RobotKinematicsPOE::Vec6> RobotKinematicsPOE::solvePosition123(
    const Eigen::Vector3d& p_w) const
{
    std::vector<Vec6> out;
    out.reserve(4);

    const double xw = p_w.x();
    const double yw = p_w.y();
    const double zw = p_w.z();

    constexpr double d1 = 0.176;
    constexpr double L1 = 0.3;
    constexpr double L2 = 0.3;

    const double eps = 1e-10;

    // 两个肩部分支
    const double q1_a = std::atan2(yw, xw);
    const double q1_b = wrapToPi(q1_a + M_PI);

    std::vector<double> q1_branches = { q1_a, q1_b };

    for (double q1 : q1_branches)
    {
        // 注意：这里 r 不是固定取 sqrt(x^2+y^2)，而是带符号的平面坐标
        const double r = std::cos(q1) * xw + std::sin(q1) * yw;
        const double h = zw - d1;

        // 由余弦定理求 beta = pi/2 - q3
        double c_beta = (r * r + h * h - L1 * L1 - L2 * L2) / (2.0 * L1 * L2);

        // 不可达
        if (c_beta < -1.0 - 1e-9 || c_beta > 1.0 + 1e-9)
        {
            continue;
        }

        c_beta = clampValue(c_beta, -1.0, 1.0);
        const double s_beta_abs = std::sqrt(std::max(0.0, 1.0 - c_beta * c_beta));

        std::vector<double> beta_branches;

        // 肘上/肘下两个分支
        beta_branches.push_back(std::atan2(+s_beta_abs, c_beta));

        // 若不是完全重根，再加入第二个分支
        if (s_beta_abs > eps)
        {
            beta_branches.push_back(std::atan2(-s_beta_abs, c_beta));
        }

        for (double beta : beta_branches)
        {
            const double q3 = wrapToPi(M_PI_2 - beta);

            // alpha = pi/2 - q2
            const double alpha =
                std::atan2(h, r)
                - std::atan2(L2 * std::sin(beta), L1 + L2 * std::cos(beta));

            const double q2 = wrapToPi(M_PI_2 - alpha);

            Vec6 q = Vec6::Zero();
            q(0) = wrapToPi(q1);
            q(1) = q2;
            q(2) = q3;

            // 去重
            bool duplicated = false;
            for (const auto& old_q : out)
            {
                if ((q.head<3>() - old_q.head<3>()).norm() < 1e-8)
                {
                    duplicated = true;
                    break;
                }
            }

            if (!duplicated)
            {
                out.push_back(q);
            }
        }
    }
    return out;
}

Eigen::Matrix4d RobotKinematicsPOE::forward03_DH(const Vec6 &q) const {
    Eigen::Matrix4d T = Eigen::Matrix4d::Identity();
    for (int i = 0; i < 3; ++i)
    {
        const double alpha = dh_(i, 0) * M_PI / 180.0;
        const double a     = dh_(i, 1);
        const double theta = dh_(i, 2) * M_PI / 180.0 + q(i);
        const double d     = dh_(i, 3);

        T = T * DH_A(alpha, a, theta, d);
    }
    return T;
}
//4 5 6轴解析法求解
std::vector<RobotKinematicsPOE::AnalyticIKSolution> RobotKinematicsPOE::solveWrist456(
    const Eigen::Matrix3d &R36,
    const Vec6 &q123,
    const Vec6 &q_seed) const
{
    std::vector<AnalyticIKSolution> out;
    out.reserve(2);

    const double r11 = R36(0, 0);
    const double r12 = R36(0, 1);
    const double r13 = R36(0, 2);

    const double r21 = R36(1, 0);
    const double r22 = R36(1, 1);
    const double r23 = R36(1, 2);

    const double r31 = R36(2, 0);
    const double r32 = R36(2, 1);
    const double r33 = R36(2, 2);

    const double c5_abs = std::sqrt(r21 * r21 + r31 * r31);
    const double eps = 1e-8;

    // -----------------------------
    // 非奇异：cos(q5) != 0
    // -----------------------------
    if (c5_abs > eps)
    {
        for (int wrist_branch = 0; wrist_branch < 2; ++wrist_branch)
        {
            const double c5_signed = (wrist_branch == 0) ? (+c5_abs) : (-c5_abs);

            AnalyticIKSolution sol;
            sol.q = q123;
            sol.wrist_singular = false;
            sol.wrist_branch = wrist_branch;

            const double q5 = std::atan2(-r11, c5_signed);

            double q4 = 0.0;
            double q6 = 0.0;

            if (c5_signed > 0.0)
            {
                q4 = std::atan2(r21,  r31);
                q6 = std::atan2(r12, -r13);
            }
            else
            {
                // cos(q5) 取负分支时，需要同步修正 q4 / q6 的象限
                q4 = std::atan2(-r21, -r31);
                q6 = std::atan2(-r12,  r13);
            }

            sol.q(3) = wrapToPi(q4);
            sol.q(4) = wrapToPi(q5);
            sol.q(5) = wrapToPi(q6);

            out.push_back(sol);
        }

        return out;
    }

    // -----------------------------
    // 奇异：cos(q5) == 0
    // q5 = +/- pi/2
    // 这时 q4 和 q6 不可唯一分开，需要利用 seed 选连续分支
    // -----------------------------
    {
        AnalyticIKSolution sol;
        sol.q = q123;
        sol.wrist_singular = true;
        sol.wrist_branch = 0;

        // 用 seed 保持连续性；若 seed 无意义，外部传 0 即可
        const double q4_seed = q_seed(3);
        double q4 = wrapToPi(q4_seed);
        double q5 = 0.0;
        double q6 = 0.0;

        if (r11 < 0.0)
        {
            // q5 = +pi/2
            // 此时只能确定 phi = q4 - q6
            q5 = M_PI_2;

            // 由退化矩阵：
            // r22 = cos(phi), r23 = -sin(phi)
            const double phi = std::atan2(-r23, r22);
            q6 = wrapToPi(q4 - phi);
        }
        else
        {
            // q5 = -pi/2
            // 此时只能确定 psi = q4 + q6
            q5 = -M_PI_2;

            // 由退化矩阵：
            // r22 = cos(psi), r23 = sin(psi)
            const double psi = std::atan2(r23, r22);
            q6 = wrapToPi(psi - q4);
        }

        sol.q(3) = wrapToPi(q4);
        sol.q(4) = wrapToPi(q5);
        sol.q(5) = wrapToPi(q6);

        out.push_back(sol);
    }
    return out;
}

bool RobotKinematicsPOE::validateAnalyticSolution(
    const Vec6& q,
    const Eigen::Matrix4d& T_target,
    double& pos_err,
    double& ang_err) const
{
    const Eigen::Matrix4d T = forward_POE(q);
    const Eigen::Matrix4d T_err = T_target * T.inverse();
    const Vec6 xi = MatrixLog6(T_err);

    // 按你当前 MatrixLog6 / inverseIK 的约定：
    // head<3>() = 角误差, tail<3>() = 位置误差
    ang_err = xi.head<3>().norm();
    pos_err = xi.tail<3>().norm();

    return (pos_err < 1e-6 && ang_err < 1e-6);
}

double RobotKinematicsPOE::jointDistance(const Vec6& a, const Vec6& b)
{
    double s = 0.0;
    for (int i = 0; i < 6; ++i)
    {
        const double d = wrapToPi(a(i) - b(i));
        s += d * d;
    }
    return std::sqrt(s);
}
//最佳结果选取判断
bool RobotKinematicsPOE::pickBestSolution(
    const std::vector<AnalyticIKSolution>& candidates,
    const Vec6& q_seed,
    Vec6& q_out) const
{
    if (candidates.empty())
    {
        return false;
    }

    const double pos_tol_pick = 1e-5;
    const double ang_tol_pick = 1e-5;

    bool found = false;
    double best_cost = std::numeric_limits<double>::infinity();
    Vec6 best_q = Vec6::Zero();

    for (const auto& sol : candidates)
    {
        if (!sol.within_limits)
        {
            continue;
        }

        // 先要求解析候选本身足够准
        if (sol.pos_err > pos_tol_pick || sol.ang_err > ang_tol_pick)
        {
            continue;
        }

        // 先以误差为主，再以和 seed 的距离为辅
        const double dist = jointDistance(sol.q, q_seed);
        const double cost = sol.pos_err + sol.ang_err + 1e-3 * dist;

        if (cost < best_cost)
        {
            best_cost = cost;
            best_q = sol.q;
            found = true;
        }
    }

    if (!found)
    {
        return false;
    }

    q_out = best_q;
    return true;
}
////*************************逆运动学求解，解析法************************////
bool RobotKinematicsPOE::solveIKAnalytic(
    const Eigen::Matrix4d& T_target,
    const Vec6& q_seed,
    Vec6& q_out,
    std::vector<AnalyticIKSolution>* all_solutions) const
{
    std::vector<AnalyticIKSolution> candidates;

    // 1) 计算腕心
    const Eigen::Vector3d p_w = computeWristCenter(T_target);

    // 2) 先解前三轴
    const std::vector<Vec6> q123_list = solvePosition123(p_w);

    const Eigen::Matrix3d R_target = T_target.block<3,3>(0,0);

    // 用于粗略推断肩/肘分支，仅做标签辅助
    const double q1_ref = std::atan2(p_w.y(), p_w.x());

    for (const auto& q123 : q123_list)
    {
        // 3) 计算 R03
        const Eigen::Matrix4d T03 = forward03_DH(q123);
        const Eigen::Matrix3d R03 = T03.block<3,3>(0,0);

        // 4) 剩余腕部姿态
        const Eigen::Matrix3d R36 = R03.transpose() * R_target;

        // 5) 解后三轴
        auto wrist_solutions = solveWrist456(R36, q123, q_seed);

        for (auto& sol : wrist_solutions)
        {
            // 标签（辅助用，不影响求解）
            const double d_q1 = wrapToPi(sol.q(0) - q1_ref);
            sol.shoulder_branch = (std::fabs(d_q1) < M_PI_2) ? 0 : 1;
            sol.elbow_branch = (sol.q(2) >= 0.0) ? 0 : 1;

            // 限位
            sol.within_limits = withinJointLimits(sol.q);

            // 正运动学校验
            double pos_err = 0.0;
            double ang_err = 0.0;
            validateAnalyticSolution(sol.q, T_target, pos_err, ang_err);
            sol.pos_err = pos_err;
            sol.ang_err = ang_err;

            candidates.push_back(sol);
        }
    }

    if (all_solutions)
    {
        *all_solutions = candidates;
    }

    // 6) 选最优解析解
    if (pickBestSolution(candidates, q_seed, q_out))
    {
        return true;
    }

    // 7) 若解析解失败，退回数值 IK 兜底
    std::cout<<"解析失败，回退数值IK"<<std::endl;
    IKOptions opt;
    int out_iter = 0;
    return inverseIK(T_target, q_seed, q_out, opt, out_iter);
}

