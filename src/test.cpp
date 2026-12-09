#include "RobotKinematicsPOE.h"
#include "test.h"

#include <Eigen/Dense>
#include <iostream>
#include <random>
#include <chrono>
#include <iomanip>
#include <vector>
#include <cmath>
#include <memory>
#include <string>

// ============================================================
// 基础工具：角度换算、随机采样、位姿误差计算及诊断信息输出
// ============================================================

static double deg2rad(double deg) //角度到弧度
{
    return deg * M_PI / 180.0;
}

static double rad2deg(double rad) //弧度到角度
{
    return rad * 180.0 / M_PI;
}

static double randUniform(std::mt19937& rng, double lo, double hi) //随机数
{
    std::uniform_real_distribution<double> dist(lo, hi);
    return dist(rng);
}

static RobotKinematicsPOE::Vec6 randomJointVec(
    std::mt19937& rng,
    const RobotKinematicsPOE::Vec6& q_min,
    const RobotKinematicsPOE::Vec6& q_max)
{
    RobotKinematicsPOE::Vec6 q;
    // 对六个关节分别在给定范围内均匀采样。
    for (int i = 0; i < 6; ++i)
    {
        q(i) = randUniform(rng, q_min(i), q_max(i));
    }
    return q;
}

static double computePositionError(
    const Eigen::Matrix4d& T1,
    const Eigen::Matrix4d& T2)
{
    // 位姿矩阵右上角的三维向量表示末端位置。
    Eigen::Vector3d p1 = T1.block<3,1>(0,3);
    Eigen::Vector3d p2 = T2.block<3,1>(0,3);
    return (p1 - p2).norm();
}

static double computeAngularError( //旋转矩阵误差求解
    const Eigen::Matrix4d& T1,
    const Eigen::Matrix4d& T2)
{
    // 计算两个姿态之间的相对旋转，并由旋转矩阵迹求夹角。
    Eigen::Matrix3d R1 = T1.block<3,3>(0,0);
    Eigen::Matrix3d R2 = T2.block<3,3>(0,0);

    Eigen::Matrix3d R_err = R1.transpose() * R2;
    double c = (R_err.trace() - 1.0) * 0.5; //角度复原公式，R_err.trace取主对角线之和
    c = std::max(-1.0, std::min(1.0, c));
    return std::acos(c);
}

static void printVecRadDeg(const std::string& name, const RobotKinematicsPOE::Vec6& q)
{
    // 同时以弧度和角度打印六维关节向量，便于查看和对照。
    std::cout << name << " (rad) = " << q.transpose() << std::endl;

    RobotKinematicsPOE::Vec6 q_deg;
    for (int i = 0; i < 6; ++i)
    {
        q_deg(i) = rad2deg(q(i));
    }
    std::cout << name << " (deg) = " << q_deg.transpose() << std::endl;
}

static void analyzeJacobianWithConditionNumber( //输出提示
    const std::string& name,
    const RobotKinematicsPOE::Mat6& J)
{
    // 用雅可比矩阵的奇异值估计条件数，以提示机械臂是否接近奇异位形。
    Eigen::JacobiSVD<RobotKinematicsPOE::Mat6> svd(J);
    Eigen::Matrix<double, 6, 1> sing_vals = svd.singularValues();

    double sigma_max = sing_vals.maxCoeff();
    double sigma_min = sing_vals.minCoeff();
    double cond = (sigma_min > 1e-12) ? (sigma_max / sigma_min) : 1e12;

    std::cout << name << " singular values = " << sing_vals.transpose() << std::endl;
    std::cout << name << " sigma_max       = " << sigma_max << std::endl;
    std::cout << name << " sigma_min       = " << sigma_min << std::endl;
    std::cout << name << " cond(J)         = " << cond << std::endl;

    if (sigma_min < 1e-4 || cond > 1e4)
    {
        std::cout << name << " judge           = near singular" << std::endl;
    }
    else
    {
        std::cout << name << " judge           = not obviously singular" << std::endl;
    }
}

// ============================================================
// 汇总测试次数、耗时、迭代次数和末端误差，并输出平均值及成功率。
// ============================================================

struct IKTestStats
{
    int total_cases = 0;
    int success_cases = 0;

    double total_time_ms = 0.0;
    double max_time_ms = 0.0;

    long long total_iter = 0;
    int max_iter = 0;

    double total_pos_err = 0.0;
    double total_ang_err = 0.0;

    double total_pos_err_ok = 0.0;
    double total_ang_err_ok = 0.0;
    int ok_err_count = 0;

    void add(bool ok, int iter_used, double time_ms, double pos_err, double ang_err)
    {
        // 所有样本都计入总体统计；成功样本另行累计误差。
        ++total_cases;
        if (ok) ++success_cases;

        total_time_ms += time_ms;
        if (time_ms > max_time_ms) max_time_ms = time_ms;

        total_iter += iter_used;
        if (iter_used > max_iter) max_iter = iter_used;

        total_pos_err += pos_err;
        total_ang_err += ang_err;

        if (ok)
        {
            total_pos_err_ok += pos_err;
            total_ang_err_ok += ang_err;
            ++ok_err_count;
        }
    }

    void print(const std::string& title) const
    {
        // 空样本时将统计结果设为 0，避免除以零。
        double success_rate = (total_cases > 0)
            ? 100.0 * static_cast<double>(success_cases) / static_cast<double>(total_cases)
            : 0.0;

        double avg_time = (total_cases > 0)
            ? total_time_ms / static_cast<double>(total_cases)
            : 0.0;

        double avg_iter = (total_cases > 0)
            ? static_cast<double>(total_iter) / static_cast<double>(total_cases)
            : 0.0;

        double avg_pos_all = (total_cases > 0)
            ? total_pos_err / static_cast<double>(total_cases)
            : 0.0;

        double avg_ang_all = (total_cases > 0)
            ? total_ang_err / static_cast<double>(total_cases)
            : 0.0;

        double avg_pos_ok = (ok_err_count > 0)
            ? total_pos_err_ok / static_cast<double>(ok_err_count)
            : 0.0;

        double avg_ang_ok = (ok_err_count > 0)
            ? total_ang_err_ok / static_cast<double>(ok_err_count)
            : 0.0;

        std::cout << std::fixed << std::setprecision(6);
        std::cout << "\n================ " << title << " ================\n";
        std::cout << "total cases                : " << total_cases << "\n";
        std::cout << "success cases              : " << success_cases
                  << " (" << success_rate << "%)\n";
        std::cout << "average time               : " << avg_time << " ms\n";
        std::cout << "max time                   : " << max_time_ms << " ms\n";
        std::cout << "average iterations         : " << avg_iter << "\n";
        std::cout << "max iterations             : " << max_iter << "\n";
        std::cout << "average position error(all): " << avg_pos_all << " m\n";
        std::cout << "average angular error(all) : " << avg_ang_all << " rad\n";
        std::cout << "average position error(ok) : " << avg_pos_ok << " m\n";
        std::cout << "average angular error(ok)  : " << avg_ang_ok << " rad\n";
        std::cout << "==================================================\n";
    }//最终输出显示模块
};

// ============================================================
// 全局数值 IK 测试：每个目标都从零关节角开始求解，检查随机目标的收敛情况。
// ============================================================

static IKTestStats runGlobalIKTest(
    RobotKinematicsPOE& robot,
    std::mt19937& rng,
    const RobotKinematicsPOE::Vec6& q_rand_min,
    const RobotKinematicsPOE::Vec6& q_rand_max,
    const RobotKinematicsPOE::IKOptions& opt,
    int sample_count,
    double pos_check_tol,
    double ang_check_tol,
    int max_fail_print)
{
    using Vec6 = RobotKinematicsPOE::Vec6;
    using Mat6 = RobotKinematicsPOE::Mat6;

    IKTestStats stats;
    int fail_print_count = 0;

    for (int i = 0; i < sample_count; ++i)
    {
        // 随机生成目标关节角，通过正运动学得到目标末端位姿。
        Vec6 q_true = randomJointVec(rng, q_rand_min, q_rand_max);
        Eigen::Matrix4d T_target = robot.forward_POE(q_true);
        Vec6 q_seed = {0,0,0,0,0,0};
        Vec6 q_out;
        int iter_used = 0;
        auto t0 = std::chrono::steady_clock::now();
        bool ok = robot.solveIK(T_target,q_seed, q_out, opt, iter_used);
        // bool ok = robot.inverseIK(T_target,q_seed, q_out, opt, iter_used);
        auto t1 = std::chrono::steady_clock::now();

        double dt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        Eigen::Matrix4d T_out = robot.forward_POE(q_out);
        double pos_err = computePositionError(T_out, T_target);
        double ang_err = computeAngularError(T_out, T_target);

        bool final_ok = ok && (pos_err < pos_check_tol) && (ang_err < ang_check_tol); //三重判定满足
        // 同时要求 IK 返回成功且正运动学复算误差满足阈值。
        stats.add(final_ok, iter_used, dt_ms, pos_err, ang_err);

        if (!final_ok && fail_print_count < max_fail_print)
        {
            Mat6 Js_true = robot.computeSpaceJacobian(q_true);
            Mat6 Js_out  = robot.computeSpaceJacobian(q_out);

            std::cout << "\n================ [Global FAIL CASE " << (fail_print_count + 1) << "] ================\n";
            printVecRadDeg("q_true", q_true);
            printVecRadDeg("q_out ", q_out);
            std::cout << "iter_used       = " << iter_used << std::endl;
            std::cout << "ik_ok           = " << ok << std::endl;
            std::cout << "pos_err         = " << pos_err << " m" << std::endl;
            std::cout << "ang_err         = " << ang_err << " rad" << std::endl;
            analyzeJacobianWithConditionNumber("target Js", Js_true);
            analyzeJacobianWithConditionNumber("final  Js", Js_out);
            std::cout << "============================================================\n";

            ++fail_print_count;
        }

        if ((i + 1) % 100 == 0)
        {
            std::cout << "[Global] progress: " << (i + 1) << "/" << sample_count << std::endl;
        }
    }

    return stats;
}

// ============================================================
// 连续轨迹数值 IK 测试：关节空间线性插值生成目标，并将上一点解作为下一点初值。
// ============================================================

static IKTestStats runContinuousTrajectoryIKTest(
    RobotKinematicsPOE& robot,
    std::mt19937& rng,
    const RobotKinematicsPOE::Vec6& q_rand_min,
    const RobotKinematicsPOE::Vec6& q_rand_max,
    const RobotKinematicsPOE::IKOptions& opt,
    int traj_count,
    int points_per_traj,
    double pos_check_tol,
    double ang_check_tol,
    int max_fail_print)
{
    using Vec6 = RobotKinematicsPOE::Vec6;
    using Mat6 = RobotKinematicsPOE::Mat6;

    IKTestStats stats;
    int fail_print_count = 0;

    for (int traj_idx = 0; traj_idx < traj_count; ++traj_idx)
    {
        Vec6 q_start = randomJointVec(rng, q_rand_min, q_rand_max);
        Vec6 q_goal  = randomJointVec(rng, q_rand_min, q_rand_max);

        // 连续轨迹模式：第一点直接用真实起点作为 seed
        Vec6 q_seed = q_start;
        Vec6 q_prev_out = q_start;

        for (int p = 0; p < points_per_traj; ++p)
        {
            // s 从 0 到 1，连接随机起点和终点；单点轨迹取起点。
            double s = (points_per_traj <= 1)
                ? 0.0
                : static_cast<double>(p) / static_cast<double>(points_per_traj - 1);

            Vec6 q_true = (1.0 - s) * q_start + s * q_goal;
            Eigen::Matrix4d T_target = robot.forward_POE(q_true);

            Vec6 q_out;
            int iter_used = 0;
            auto t0 = std::chrono::steady_clock::now();
            int use_ik = 2;
            bool ok;
            // 通过 use_ik 选择数值求解器：1 为 solveIK，2 为 inverseIK。
            if (use_ik == 1) {
                ok = robot.solveIK(T_target, q_seed, q_out, opt, iter_used);
            }else if (use_ik == 2){
                ok = robot.inverseIK(T_target, q_seed, q_out, opt, iter_used);
            }
            auto t1 = std::chrono::steady_clock::now();

            double dt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

            Eigen::Matrix4d T_out = robot.forward_POE(q_out);
            double pos_err = computePositionError(T_out, T_target);
            double ang_err = computeAngularError(T_out, T_target);

            bool final_ok = ok && (pos_err < pos_check_tol) && (ang_err < ang_check_tol);
            stats.add(final_ok, iter_used, dt_ms, pos_err, ang_err);

            if (!final_ok && fail_print_count < max_fail_print)
            {
                Mat6 Js_true = robot.computeSpaceJacobian(q_true);
                Mat6 Js_out  = robot.computeSpaceJacobian(q_out);

                std::cout << "\n============ [Continuous FAIL CASE " << (fail_print_count + 1) << "] ============\n";
                std::cout << "traj_idx         = " << traj_idx << std::endl;
                std::cout << "point_idx        = " << p << std::endl;
                std::cout << "s                = " << s << std::endl;

                printVecRadDeg("q_true", q_true);
                printVecRadDeg("q_seed", q_seed);
                printVecRadDeg("q_out ", q_out);

                std::cout << "iter_used       = " << iter_used << std::endl;
                std::cout << "ik_ok           = " << ok << std::endl;
                std::cout << "pos_err         = " << pos_err << " m" << std::endl;
                std::cout << "ang_err         = " << ang_err << " rad" << std::endl;
                std::cout << "seed_to_out_norm= " << (q_out - q_seed).norm() << std::endl;
                std::cout << "prev_to_out_norm= " << (q_out - q_prev_out).norm() << std::endl;

                analyzeJacobianWithConditionNumber("target Js", Js_true);
                analyzeJacobianWithConditionNumber("final  Js", Js_out);
                std::cout << "============================================================\n";

                ++fail_print_count;
            }

            // 连续测试里，下一点 seed 用上一点的输出
            q_prev_out = q_out;
            q_seed = q_out;
        }

        if ((traj_idx + 1) % 10 == 0)
        {
            std::cout << "[Continuous] progress: " << (traj_idx + 1) << "/" << traj_count << std::endl;
        }
    }

    return stats;
}

// 解析 IK 全局测试：随机生成目标位姿，检查解析候选解及其正运动学误差。
static IKTestStats runAnalyticIKTest(
    RobotKinematicsPOE& robot,
    std::mt19937& rng,
    const RobotKinematicsPOE::Vec6& q_rand_min,
    const RobotKinematicsPOE::Vec6& q_rand_max,
    int sample_count,
    double pos_check_tol,
    double ang_check_tol,
    int max_fail_print)
{
    using Vec6 = RobotKinematicsPOE::Vec6;  //6x1
    using Mat6 = RobotKinematicsPOE::Mat6;  //6x6

    IKTestStats stats;
    int fail_print_count = 0;

    for (int i = 0; i < sample_count; ++i)
    {
        Vec6 q_true = randomJointVec(rng, q_rand_min, q_rand_max);
        Eigen::Matrix4d T_target = robot.forward_POE(q_true);

        // 使用生成目标的关节角作为 seed，重点检查解析解计算是否正确。
        Vec6 q_seed = q_true;
        Vec6 q_out;
        std::vector<RobotKinematicsPOE::AnalyticIKSolution> all_solutions;

        auto t0 = std::chrono::steady_clock::now();
        bool ok = robot.solveIKAnalytic(T_target, q_seed, q_out, &all_solutions);
        auto t1 = std::chrono::steady_clock::now();

        double dt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        Eigen::Matrix4d T_out = robot.forward_POE(q_out);
        double pos_err = computePositionError(T_out, T_target);
        double ang_err = computeAngularError(T_out, T_target);

        bool final_ok = ok && (pos_err < pos_check_tol) && (ang_err < ang_check_tol);
        stats.add(final_ok, static_cast<int>(all_solutions.size()), dt_ms, pos_err, ang_err);

        if (!final_ok && fail_print_count < max_fail_print)
        {
            Mat6 Js_true = robot.computeSpaceJacobian(q_true);
            Mat6 Js_out  = robot.computeSpaceJacobian(q_out);

            std::cout << "\n============ [Analytic FAIL CASE " << (fail_print_count + 1) << "] ============\n";
            printVecRadDeg("q_true", q_true);
            printVecRadDeg("q_seed", q_seed);
            printVecRadDeg("q_out ", q_out);
            std::cout << "candidate_count = " << all_solutions.size() << std::endl;
            std::cout << "analytic_ok     = " << ok << std::endl;
            std::cout << "pos_err         = " << pos_err << " m" << std::endl;
            std::cout << "ang_err         = " << ang_err << " rad" << std::endl;
            std::cout << "seed_to_out_norm= " << (q_out - q_seed).norm() << std::endl;
            analyzeJacobianWithConditionNumber("target Js", Js_true);
            analyzeJacobianWithConditionNumber("final  Js", Js_out);

            if (!all_solutions.empty())
            {
                // 失败时逐个打印解析候选解的误差、分支和限位信息。
                std::cout << "-- candidate summary --" << std::endl;
                for (size_t k = 0; k < all_solutions.size(); ++k)
                {
                    const auto& sol = all_solutions[k];
                    std::cout << "candidate[" << k << "] : "
                              << "pos_err=" << sol.pos_err
                              << ", ang_err=" << sol.ang_err
                              << ", within_limits=" << sol.within_limits
                              << ", wrist_singular=" << sol.wrist_singular
                              << ", shoulder=" << sol.shoulder_branch
                              << ", elbow=" << sol.elbow_branch
                              << ", wrist=" << sol.wrist_branch
                              << std::endl;
                }
            }
            std::cout << "============================================================\n";

            ++fail_print_count;
        }

        if ((i + 1) % 100 == 0)
        {
            std::cout << "[Analytic Global] progress: " << (i + 1) << "/" << sample_count << std::endl;
        }
    }

    return stats;
}
//逆运动学的求解（解析法）
static IKTestStats runAnalyticContinuousTrajectoryIKTest(
    RobotKinematicsPOE& robot,
    std::mt19937& rng,
    const RobotKinematicsPOE::Vec6& q_rand_min,
    const RobotKinematicsPOE::Vec6& q_rand_max,
    int traj_count,
    int points_per_traj,
    double pos_check_tol,
    double ang_check_tol,
    int max_fail_print)
{
    // 与数值连续轨迹测试相同，但每个路径点调用解析 IK。
    using Vec6 = RobotKinematicsPOE::Vec6;
    using Mat6 = RobotKinematicsPOE::Mat6;

    IKTestStats stats;
    int fail_print_count = 0;

    for (int traj_idx = 0; traj_idx < traj_count; ++traj_idx)
    {
        Vec6 q_start = randomJointVec(rng, q_rand_min, q_rand_max);
        Vec6 q_goal  = randomJointVec(rng, q_rand_min, q_rand_max);

        Vec6 q_seed = q_start;
        Vec6 q_prev_out = q_start;

        for (int p = 0; p < points_per_traj; ++p)
        {
            // 在起点与终点的关节角之间插值，形成连续目标序列。
            double s = (points_per_traj <= 1)
                ? 0.0
                : static_cast<double>(p) / static_cast<double>(points_per_traj - 1);

            Vec6 q_true = (1.0 - s) * q_start + s * q_goal;
            Eigen::Matrix4d T_target = robot.forward_POE(q_true);

            Vec6 q_out;
            std::vector<RobotKinematicsPOE::AnalyticIKSolution> all_solutions;

            auto t0 = std::chrono::steady_clock::now();
            bool ok = robot.solveIKAnalytic(T_target, q_seed, q_out, &all_solutions);
            auto t1 = std::chrono::steady_clock::now();

            double dt_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

            Eigen::Matrix4d T_out = robot.forward_POE(q_out);
            double pos_err = computePositionError(T_out, T_target);
            double ang_err = computeAngularError(T_out, T_target);

            bool final_ok = ok && (pos_err < pos_check_tol) && (ang_err < ang_check_tol);
            stats.add(final_ok, static_cast<int>(all_solutions.size()), dt_ms, pos_err, ang_err);

            if (!final_ok && fail_print_count < max_fail_print)
            {
                Mat6 Js_true = robot.computeSpaceJacobian(q_true);
                Mat6 Js_out  = robot.computeSpaceJacobian(q_out);

                std::cout << "\n======== [Analytic Continuous FAIL CASE " << (fail_print_count + 1) << "] ========\n";
                std::cout << "traj_idx         = " << traj_idx << std::endl;
                std::cout << "point_idx        = " << p << std::endl;
                std::cout << "s                = " << s << std::endl;
                printVecRadDeg("q_true", q_true);
                printVecRadDeg("q_seed", q_seed);
                printVecRadDeg("q_out ", q_out);
                std::cout << "candidate_count  = " << all_solutions.size() << std::endl;
                std::cout << "analytic_ok      = " << ok << std::endl;
                std::cout << "pos_err          = " << pos_err << " m" << std::endl;
                std::cout << "ang_err          = " << ang_err << " rad" << std::endl;
                std::cout << "seed_to_out_norm = " << (q_out - q_seed).norm() << std::endl;
                std::cout << "prev_to_out_norm = " << (q_out - q_prev_out).norm() << std::endl;
                analyzeJacobianWithConditionNumber("target Js", Js_true);
                analyzeJacobianWithConditionNumber("final  Js", Js_out);
                std::cout << "============================================================\n";

                ++fail_print_count;
            }

            q_prev_out = q_out;
            q_seed = q_out;
        }

        if ((traj_idx + 1) % 10 == 0)
        {
            std::cout << "[Analytic Continuous] progress: " << (traj_idx + 1) << "/" << traj_count << std::endl;
        }
    }

    return stats;
}

// ============================================================
// 主测试入口：构造机器人模型、配置采样和求解参数，并运行解析 IK 测试。
// ============================================================

int main_test()
{
    using Vec6 = RobotKinematicsPOE::Vec6;

    // =========================
    // 1) 机器人参数
    // =========================
    Eigen::Matrix<double, 6, 4> mdh;
    // 每行依次为 MDH 参数 alpha、a、theta、d；角度参数以度表示。
    mdh <<
        0,     0,     0,     0.176,
        -90,   0,    -90,    0,
        0,     0.30,  0,     0,
        90,    0,     180,   0.3,
        -90,   0,    -90,    0,
        -90,   0,     90,    0.1925;

    RobotKinematicsPOE robot(mdh); //初始化PEOE模型

    // =========================
    // 2) 关节限位
    // =========================
    Vec6 q_limit_min, q_limit_max;
    q_limit_min <<
        -2.0 * M_PI, -2.0 * M_PI, -2.0 * M_PI,
        -2.0 * M_PI, -2.0 * M_PI, -2.0 * M_PI;

    q_limit_max <<
         2.0 * M_PI,  2.0 * M_PI,  2.0 * M_PI,
         2.0 * M_PI,  2.0 * M_PI,  2.0 * M_PI;

    robot.setJointLimits(q_limit_min, q_limit_max);

    // =========================
    // 3) 随机采样范围
    // =========================
    Vec6 q_rand_min, q_rand_max;
    q_rand_min <<
        -2.0 * M_PI, -2.0 * M_PI, -2.0 * M_PI,
        -2.0 * M_PI, -2.0 * M_PI, -2.0 * M_PI;

    q_rand_max <<
         2.0 * M_PI,  2.0 * M_PI,  2.0 * M_PI,
         2.0 * M_PI,  2.0 * M_PI,  2.0 * M_PI;
    // 随机关节采样范围与机器人限位相同，均为每个关节 ±2π。

    // =========================
    // 4) 随机种子
    // =========================
    std::random_device rd;
    std::vector<unsigned int> seed_data(8);
    for (size_t i = 0; i < seed_data.size(); ++i)
    {
        seed_data[i] = rd();
    }

    std::seed_seq seed_seq(seed_data.begin(), seed_data.end());
    std::mt19937 rng(seed_seq);

    std::cout << "random seed data = ";
    for (size_t i = 0; i < seed_data.size(); ++i)
    {
        std::cout << seed_data[i];
        if (i + 1 < seed_data.size()) std::cout << ", ";
    }
    std::cout << std::endl;

    // =========================
    // 5) 数值 IK 参数（保留，方便对照）
    // =========================
    RobotKinematicsPOE::IKOptions opt_global;
    // 全局数值 IK 配置：迭代上限较高，并启用关节限位约束。
    opt_global.mode = RobotKinematicsPOE::IKMode::GlobalSearch;
    opt_global.max_iter = 1000;
    opt_global.pos_tol = 1e-7;
    opt_global.ang_tol = 1e-6;
    opt_global.lambda = 1e-3;
    opt_global.lambda_min = 1e-4;
    opt_global.lambda_max = 1e-2;
    opt_global.k_pos = 1.0;
    opt_global.k_rot = 0.2;
    opt_global.step_max = 0.05;
    opt_global.enable_adaptive_lambda = true;
    opt_global.enable_joint_limit = true;
    opt_global.print_every = 0;

    RobotKinematicsPOE::IKOptions opt_cont;
    // 连续数值 IK 配置：使用上一时刻解作为初值，不启用关节限位约束。
    opt_cont.mode = RobotKinematicsPOE::IKMode::Continuous;
    opt_cont.max_iter = 200;
    opt_cont.pos_tol = 1e-7;
    opt_cont.ang_tol = 1e-6;
    opt_cont.lambda = 1e-4;
    opt_cont.lambda_min = 1e-8;
    opt_cont.lambda_max = 5e-3;
    opt_cont.k_pos = 1.0;
    opt_cont.k_rot = 0.5;
    opt_cont.step_max = 0.12;
    opt_cont.enable_adaptive_lambda = true;
    opt_cont.enable_joint_limit = false;
    opt_cont.print_every = 0;

     // =========================
     // 6) 统一测试配置
     // =========================
     const double pos_check_tol = 1e-6;
     const double ang_check_tol = 1e-4;

     const int sample_count    = 1000; // 解析全局随机测试样本数
     const int traj_count      = 50;   // 连续轨迹条数
     const int points_per_traj = 200;  // 每条轨迹的插值点数
     const int max_fail_print  = 10;   // 最多打印失败案例数

     // =========================
     // 7) 先跑解析全局测试
     // =========================
     std::cout << "\n================ Start Analytic Global IK Test ================\n";

     IKTestStats analytic_global_stats = runAnalyticIKTest(
         robot,
         rng,
         q_rand_min,
         q_rand_max,
         sample_count,
         pos_check_tol,
         ang_check_tol,
         max_fail_print);

     analytic_global_stats.print("Analytic Global IK Test Summary");

     // =========================
     // 8) 再跑解析连续轨迹测试
     // =========================
     std::cout << "\n================ Start Analytic Continuous IK Test ================\n";

     IKTestStats analytic_cont_stats = runAnalyticContinuousTrajectoryIKTest(
         robot,
         rng,
         q_rand_min,
         q_rand_max,
         traj_count,
         points_per_traj,
         pos_check_tol,
         ang_check_tol,
         max_fail_print);

    analytic_cont_stats.print("Analytic Continuous Trajectory IK Test Summary");

    // =========================
    // 9) 如需对照数值 IK，可打开下面两段
    // =========================
#if 0
    // 取消注释预处理条件，可额外运行数值 IK 全局测试和连续轨迹测试。
    IKTestStats global_stats = runGlobalIKTest(
        robot,
        rng,
        q_rand_min,
        q_rand_max,
        opt_global,
        sample_count,
        pos_check_tol,
        ang_check_tol,
        max_fail_print);

    global_stats.print("Global IK Test Summary");

    IKTestStats continuous_stats = runContinuousTrajectoryIKTest(
        robot,
        rng,
        q_rand_min,
        q_rand_max,
        opt_cont,
        traj_count,
        points_per_traj,
        pos_check_tol,
        ang_check_tol,
        max_fail_print);

    continuous_stats.print("Continuous Trajectory IK Test Summary");
#endif

    return 0;
}
