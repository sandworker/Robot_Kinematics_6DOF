#pragma once
#include <Eigen/Dense>
#include <vector>
#include <limits>

class RobotKinematicsPOE
{
    double eps = 1e-8;
public:
    typedef Eigen::Matrix<double, 6, 1> Vec6;
    typedef Eigen::Matrix<double, 6, 6> Mat6;

    enum class IKMode
    {
        Continuous,   // 连续模式：保持关节连续，不做主值折返
        GlobalSearch  // 全局模式：用于可达性验证
    };

    struct IKOptions
    {
        int max_iter;
        double pos_tol;
        double ang_tol;

        // DLS 阻尼
        double lambda;
        double lambda_min;
        double lambda_max;

        // 误差增益
        double k_pos;
        double k_rot;

        // 基础单步最大关节增量（自适应步长基准）
        double step_max;

        // 功能开关
        bool enable_adaptive_lambda;
        bool enable_joint_limit;

        // IK 模式
        IKMode mode;

        // 调试打印
        int print_every;

        IKOptions();
    };

public:
    RobotKinematicsPOE();

    explicit RobotKinematicsPOE(
        const Eigen::Matrix<double, 6, 4>& dh_matrix);

public:
    // ===== 初始化 =====
    void buildPOEFromDH();

    // ===== 关节角设置 / 读取 =====
    void setJointRad(const Vec6& q_rad);
    Vec6 getJointRad() const;

    // ===== 关节限位 =====
    void setJointLimits(const Vec6& q_min, const Vec6& q_max);
    Vec6 getJointMin() const;
    Vec6 getJointMax() const;

    // ===== 正运动学 =====
    Eigen::Matrix4d forward_POE();
    Eigen::Matrix4d forward_POE(const Vec6& q) const;
    Eigen::Matrix4d forward_DH_Zero() const;

    // ===== Jacobian =====
    Mat6 computeSpaceJacobian() const;
    Mat6 computeBodyJacobian() const;
    Mat6 computeSpaceJacobian(const Vec6& q) const;
    Mat6 computeBodyJacobian(const Vec6& q) const;

    // ===== 单次 IK =====

    bool inverseIK(
        const Eigen::Matrix4d& T_target,
        const Vec6& q_seed,
        Vec6& q_out,
        const IKOptions& opt,
        int& out_iter) const;

    bool solveIK(
        const Eigen::Matrix4d T_target,
        const Vec6& q_seed,
        Vec6& q_out,
        const IKOptions& opt,
        int& outiter) const;

    // 解析解 全局
    struct AnalyticIKSolution
    {
        Vec6 q = Vec6::Zero();
        double pos_err = std::numeric_limits<double>::infinity();
        double ang_err = std::numeric_limits<double>::infinity();
        bool within_limits = false;
        bool wrist_singular = false;
        int shoulder_branch = -1;
        int elbow_branch = -1;
        int wrist_branch = -1;
    };

    bool solveIKAnalytic(
        const Eigen::Matrix4d& T_target,
        const Vec6& q_seed,
        Vec6& q_out,
        std::vector<AnalyticIKSolution>* all_solutions = nullptr) const;

    Eigen::Vector3d computeWristCenter(
        const Eigen::Matrix4d& T_target) const;

    std::vector<Vec6> solvePosition123(
        const Eigen::Vector3d& p_w) const;

    Eigen::Matrix4d forward03_DH(const Vec6& q) const;

    std::vector<AnalyticIKSolution> solveWrist456(
        const Eigen::Matrix3d& R36,
        const Vec6& q123,
        const Vec6& q_seed) const;

    bool validateAnalyticSolution(
        const Vec6& q,
        const Eigen::Matrix4d& T_target,
        double& pos_err,
        double& ang_err) const;

    bool pickBestSolution(
        const std::vector<AnalyticIKSolution>& candidates,
        const Vec6& q_seed,
        Vec6& q_out) const;

    static double jointDistance(const Vec6& a, const Vec6& b);

    // ===== 当前结果读取 =====
    Eigen::Matrix4d getFlange() const;
    Eigen::Vector3d getPosition() const;
    Eigen::Vector3d getEulerZYX() const;
    Eigen::Quaterniond getQuaternion() const;

    const std::vector<Vec6>& getScrewAxes() const;
    const Eigen::Matrix4d& getHomeM() const;

    // ===== 位姿对数映射 =====
    static Vec6 MatrixLog6(const Eigen::Matrix4d& T);

public:
    // --------- 输入参数 ---------
    // [alpha, a, theta_offset, d]
    Eigen::Matrix<double, 6, 4> dh_;

    // --------- POE 参数 ---------
    std::vector<Vec6> screw_axes_;
    Eigen::Matrix4d M_;

    // --------- 当前状态 ---------
    Vec6 q_rad_;

    // --------- 关节限位 ---------
    Vec6 q_min_;
    Vec6 q_max_;
    bool has_joint_limits_;

    // --------- 当前结果 ---------
    Eigen::Matrix4d T_flange_;

// private:
    // ===== 内部工具 =====
    static Vec6 clampStep6(const Vec6& dq, double step_max);
    static double clampValue(double x, double lo, double hi);
    static Vec6 clampToJointLimits(const Vec6& q, const Vec6& q_min, const Vec6& q_max);

    static double wrapToPi(double x);
    static Vec6 wrapVecToPi(const Vec6& q);

    static Eigen::Matrix3d VecToso3(const Eigen::Vector3d& w);
    static Eigen::Vector3d so3ToVec(const Eigen::Matrix3d& so3mat);
    static Eigen::Matrix4d VecTose3(const Vec6& S);
    static Mat6 Adjoint(const Eigen::Matrix4d& T);

    static Eigen::Matrix3d MatrixExp3(const Eigen::Vector3d& w, double theta);
    static Eigen::Matrix4d MatrixExp6(const Vec6& S, double theta);

    static Eigen::Matrix4d DH_A(double alpha, double a, double theta, double d);

    bool withinJointLimits(const Vec6& q) const;
    double adaptiveLambda(const Mat6& J, const IKOptions& opt) const;
    double computeAdaptiveStepMax(double pos_err, double ang_err, const IKOptions& opt) const;

    std::vector<Vec6> buildGlobalSeeds(const Vec6& q_seed) const;

    // 复用前缀 frames(正解)
    void computePrefixFrames(
        const Vec6& q,
        std::vector<Eigen::Matrix4d>& frames,
        Eigen::Matrix4d& T_end) const;

    // 计算雅可比
    Mat6 computeSpaceJacobianFromFrames(
        const std::vector<Eigen::Matrix4d>& frames) const;
};