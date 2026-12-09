#ifndef SCURVEINTERPRETER_H
#define SCURVEINTERPRETER_H

#pragma once
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <functional>

class SCurveInterpret {
public:
    // 输入/输出参数
    double x0 = 0;
    double xe = 0;
    double v0 = 0;
    double ve = 0;
    double vm = 0;  // 速度上限（目标）
    double am = 0;  // 最大加速度幅值（加速侧）
    double dm = 0;  // 最大减速度幅值（减速侧）
    double jm = 0;  // 最大 jerk 幅值

    SCurveInterpret() = default;

    int interpolate();

    double x(double t) const;
    double v(double t) const;
    double a(double t) const;
    double j(double t) const;

    double TotalTime() const { return total_time_; }

    void print_segments() const;
    bool validate_segments(double eps = 1e-9) const;

private:
    enum Phase { J1, A1, J2, V, J3, D1, J4 };

    struct Segment {
        double t0 = 0.0;
        double dur = 0.0;
        Phase  ph = J1;

        // 段起点状态（用于闭式计算）
        double x0 = 0.0;
        double v0 = 0.0;
        double a0 = 0.0;
        double j0 = 0.0;
    };

    // 规划得到的时间
    double Tj1_ = 0.0, Ta_ = 0.0;
    double Tj2_ = 0.0, Td_ = 0.0;
    double Tv_  = 0.0;
    double total_time_ = 0.0;

    // 段表
    std::vector<Segment> segs_;
    const Segment* find_seg(double t) const;

private:
    static inline bool finite(double x) { return std::isfinite(x); }
    static inline double clamp0(double x) { return (x < 0.0) ? 0.0 : x; }
    static inline double sgn(double x) { return (x > 0) - (x < 0); }

    // ========= 论文步骤需要的核心工具 =========
    // Step 2/3：给定 v_start->v_end 以及 (a_max, j_max)，求 (Tj, Ta)
    static void phase_times(double v_start, double v_end,
                            double a_max, double j_max,
                            double &Tj, double &Ta);

    // 给定 (Tj, Ta)，计算从 v_start 加速到 v_end 的位移（含三段 J/A/J）
    static double accel_dist(double v_start, double v_end,
                             double j_max, double Tj, double Ta);

    // Step 1：给定 S，如果距离不足以把 v_start 变化到 v_end，则二分修正速度
    static double bisection_solve(const std::function<double(double)> &f,
                                  double lo, double hi, double target,
                                  double eps = 1e-12, int it = 80);

    // 根据 vmax 计算 (Tj1,Ta,Tj2,Td) 和 (Sa,Sd)
    void plan_with_vmax(double vs, double ve,
                        double vmax,
                        double a_acc, double a_dec, double j_max,
                        double &Tj1, double &Ta,
                        double &Tj2, double &Td,
                        double &Sa,  double &Sd) const;

    // 构建段表（含段起点状态）
    void build_segments(double dir);

    // 查询：在 seg 上用闭式多项式
    static inline double poly_x(double x0,double v0,double a0,double j0,double dt){
        return x0 + v0*dt + 0.5*a0*dt*dt + (j0*dt*dt*dt)/6.0;
    }
    static inline double poly_v(double v0,double a0,double j0,double dt){
        return v0 + a0*dt + 0.5*j0*dt*dt;
    }
    static inline double poly_a(double a0,double j0,double dt){
        return a0 + j0*dt;
    }
};

#endif
