#include "SCurveInterpret.h"
#include <functional>

// ========================= 工具函数 =========================
double SCurveInterpret::bisection_solve(const std::function<double(double)> &f,
                                       double lo, double hi, double target,
                                       double eps, int it)
{
    double flo = f(lo) - target;
    double fhi = f(hi) - target;

    if (std::abs(flo) <= eps) return lo;
    if (std::abs(fhi) <= eps) return hi;

    // 假定 f 单调递增（本问题成立：vmax 增大 => Sa+Sd 增大）
    for (int k = 0; k < it; ++k) {
        double mid = 0.5 * (lo + hi);
        double fmid = f(mid) - target;
        if (std::abs(fmid) <= eps) return mid;

        if (fmid < 0) { lo = mid; }
        else         { hi = mid; }
    }
    return 0.5 * (lo + hi);
}

// Step 2/3：求加速侧时间（支持“达不到 a_max”的三角加速度退化）
void SCurveInterpret::phase_times(double v_start, double v_end,
                                 double a_max, double j_max,
                                 double &Tj, double &Ta)
{
    Tj = 0.0; Ta = 0.0;
    double dv = v_end - v_start;
    if (dv <= 0.0) return;

    const double a = std::abs(a_max);
    const double j = std::abs(j_max);
    if (a <= 0.0 || j <= 0.0) return;

    const double dv_th = a*a / j;      // 能否达到 a_max 的阈值
    if (dv >= dv_th) {
        Tj = a / j;
        double T2 = dv / a - Tj;       // 恒加速度段时长
        if (T2 < 0.0) T2 = 0.0;
        Ta = 2.0*Tj + T2;
    } else {
        Tj = std::sqrt(dv / j);        // 达不到 a_max：三角加速度
        Ta = 2.0*Tj;
    }
}

// 三段(J/A/J)位移（只要保证 v_end>=v_start；否则调用方自己处理）
double SCurveInterpret::accel_dist(double v_start, double v_end,
                                   double j_max, double Tj, double Ta)
{
    double dv = v_end - v_start;
    if (dv <= 0.0) return 0.0;

    const double j = std::abs(j_max);
    if (j <= 0.0) return 0.0;

    double T2 = Ta - 2.0*Tj;
    if (T2 < 0.0) T2 = 0.0;

    const double a_peak = j * Tj;

    // 段1：+j
    const double s1 = v_start*Tj + (j*Tj*Tj*Tj)/6.0;
    const double v1 = v_start + 0.5*j*Tj*Tj;

    // 段2：恒加速度 a_peak
    const double s2 = v1*T2 + 0.5*a_peak*T2*T2;
    const double v2 = v1 + a_peak*T2;

    // 段3：-j
    const double s3 = v2*Tj + 0.5*a_peak*Tj*Tj - (j*Tj*Tj*Tj)/6.0;

    return s1 + s2 + s3;
}

void SCurveInterpret::plan_with_vmax(double vs, double ve,
                                    double vmax,
                                    double a_acc, double a_dec, double j_max,
                                    double &Tj1, double &Ta,
                                    double &Tj2, double &Td,
                                    double &Sa,  double &Sd) const
{
    // 加速：vs -> vmax
    phase_times(vs, vmax, a_acc, j_max, Tj1, Ta);
    Sa = accel_dist(vs, vmax, j_max, Tj1, Ta);

    // 减速：vmax -> ve  等价为 ve -> vmax 的“加速”距离（用 a_dec）
    phase_times(ve, vmax, a_dec, j_max, Tj2, Td);
    Sd = accel_dist(ve, vmax, j_max, Tj2, Td);
}

// ========================= 论文 5 步骤插补 =========================
//
// Step 1：起终速度可达性（距离不足时修正 v0/ve）
// Step 2：加速侧 a/j 限制下的时间求解
// Step 3：减速侧 d/j 限制下的时间求解
// Step 4：判断是否存在匀速段 Tv
// Step 5：若 Tv<0，则求可达峰值速度 vmax（无匀速段）
//
int SCurveInterpret::interpolate()
{
    segs_.clear();
    total_time_ = 0.0;

    // ---- 输入合法性 ----
    if (!finite(x0) || !finite(xe) || !finite(v0) || !finite(ve) ||
        !finite(vm) || !finite(am) || !finite(dm) || !finite(jm)) {
        return -1;
    }
    const double S_raw = xe - x0;
    if (std::abs(S_raw) < 1e-12) return -1;

    const double dir = (S_raw >= 0.0) ? 1.0 : -1.0;
    const double S   = std::abs(S_raw);

    const double a_acc = std::abs(am);
    const double a_dec = std::abs(dm);
    const double j_max = std::abs(jm);
    if (a_acc <= 0.0 || a_dec <= 0.0 || j_max <= 0.0) return -1;

    // ---- 统一在正方向规划：速度投影到正方向 ----
    double vs  = this->v0 * dir;
    double ve_p = this->ve * dir;
    double vlim = std::abs(vm);

    // 论文类型通常默认同向非负；这里保底裁剪成 >=0（后续你要更严格时再拓展“先刹停再走”）
    if (vs < 0.0) vs = 0.0;
    if (ve_p < 0.0) ve_p = 0.0;

    if (vlim < std::max(vs, ve_p)) vlim = std::max(vs, ve_p);

    // ================= Step 1：起/终速度可达性修正 =================
    // 如果距离不足以完成 vs->ve 的速度变化（仅靠一侧加/减速），就修正较大的那端速度
    auto minDistChange = [&](double v_start, double v_end)->double{
        if (v_end >= v_start) {
            double Tj, Ta; phase_times(v_start, v_end, a_acc, j_max, Tj, Ta);
            return accel_dist(v_start, v_end, j_max, Tj, Ta);
        } else {
            // 减速等价：v_end->v_start 使用 a_dec
            double Tj, Ta; phase_times(v_end, v_start, a_dec, j_max, Tj, Ta);
            return accel_dist(v_end, v_start, j_max, Tj, Ta);
        }
    };

    if (std::abs(vs - ve_p) > 1e-12) {
        const double s_need = minDistChange(vs, ve_p);
        if (S < s_need) {
            if (ve_p > vs) {
                // 修正 ve（降低）
                auto f = [&](double vend){ return minDistChange(vs, vend); };
                ve_p = bisection_solve(f, vs, ve_p, S);
            } else {
                // 修正 vs（降低）
                auto f = [&](double vstart){ return minDistChange(vstart, ve_p); };
                vs = bisection_solve(f, ve_p, vs, S);
            }
        }
    }

    // ================= Step 2/3：计算加速/减速段时间与距离 =================
    double Tj1, Ta, Tj2, Td, Sa, Sd;
    plan_with_vmax(vs, ve_p, vlim, a_acc, a_dec, j_max, Tj1, Ta, Tj2, Td, Sa, Sd);

    // ================= Step 4：判断是否有匀速段 =================
    double vmax = vlim;
    double Tv   = 0.0;

    if (S >= Sa + Sd) {
        Tv = (S - Sa - Sd) / std::max(vmax, 1e-12);
    } else {
        // ================= Step 5：无匀速段，求可达 vmax =================
        const double v_lo = std::max(vs, ve_p);
        const double v_hi = vlim;

        if (v_hi <= v_lo + 1e-12) {
            vmax = v_lo;
            Tv = 0.0;
        } else {
            auto g = [&](double v)->double{
                double _Tj1,_Ta,_Tj2,_Td,_Sa,_Sd;
                plan_with_vmax(vs, ve_p, v, a_acc, a_dec, j_max, _Tj1,_Ta,_Tj2,_Td,_Sa,_Sd);
                return _Sa + _Sd;
            };

            const double g_lo = g(v_lo);
            const double g_hi = g(v_hi);

            if (g_lo > S) vmax = v_lo;
            else if (g_hi < S) vmax = v_hi;
            else vmax = bisection_solve(g, v_lo, v_hi, S);

            plan_with_vmax(vs, ve_p, vmax, a_acc, a_dec, j_max, Tj1, Ta, Tj2, Td, Sa, Sd);
            Tv = 0.0;
        }
    }

    // ---- 写回规划结果（带回方向）----
    v0 = vs * dir;
    ve_p = ve_p * dir;       // 注意：这里 ve 已是修正后的终点速度（投影后），乘回 dir
    // 为了不与局部 ve 变量混淆，重新赋回成员 ve：
    this->ve = ve_p;
    this->vm = vmax * dir;

    // 约束幅值保持为正
    this->am = a_acc;
    this->dm = a_dec;
    this->jm = j_max;

    // 保存时间
    Tj1_ = Tj1; Ta_ = Ta;
    Tj2_ = Tj2; Td_ = Td;
    Tv_  = Tv;

    build_segments(dir);
    total_time_ = (segs_.empty() ? 0.0 : (segs_.back().t0 + segs_.back().dur));

    return 0;
}

// ========================= 构建段表（含段起点状态） =========================
void SCurveInterpret::build_segments(double dir)
{
    segs_.clear();

    // 各段 duration（允许为 0）
    const double A1_dur = clamp0(Ta_ - 2.0*Tj1_);
    const double D1_dur = clamp0(Td_ - 2.0*Tj2_);

    struct RawSeg { Phase ph; double dur; };
    std::vector<RawSeg> raw = {
        {J1, Tj1_}, {A1, A1_dur}, {J2, Tj1_},
        {V,  Tv_ },
        {J3, Tj2_}, {D1, D1_dur}, {J4, Tj2_},
    };

    auto jerk_of = [&](Phase ph)->double{
        // jerk 幅值在 jm，方向由段相位与 dir 决定
        switch(ph){
            case J1: return +jm * dir;
            case J2: return -jm * dir;
            case J3: return -jm * dir;
            case J4: return +jm * dir;
            case A1: return 0.0;
            case D1: return 0.0;
            case V:  return 0.0;
        }
        return 0.0;
    };

    // 逐段推进，记录段起点状态
    double t = 0.0;
    double xs = x0;
    double vs = v0;
    double as = 0.0;

    for (auto &r : raw) {
        if (r.dur < 0.0) r.dur = 0.0;

        Segment seg;
        seg.t0 = t;
        seg.dur = r.dur;
        seg.ph = r.ph;
        seg.x0 = xs;
        seg.v0 = vs;
        seg.a0 = as;

        // V 段：速度应为 vm（规划结果），加速度 0
        if (r.ph == V) {
            seg.j0 = 0.0;
            seg.a0 = 0.0;
        } else {
            seg.j0 = jerk_of(r.ph);
        }

        // 如果 dur=0，也保留段（便于你打印看形态）；也可以选择跳过
        segs_.push_back(seg);

        // 推进状态到段末
        const double dt = seg.dur;
        xs = poly_x(seg.x0, seg.v0, seg.a0, seg.j0, dt);
        vs = poly_v(seg.v0, seg.a0, seg.j0, dt);
        as = poly_a(seg.a0, seg.j0, dt);

        // V 段结束后：a=0 保持，v 保持
        if (r.ph == V) {
            as = 0.0;
            // vs = this->vm;
        }

        t += dt;
    }
}

// ========================= 查询接口 =========================
const SCurveInterpret::Segment* SCurveInterpret::find_seg(double t) const
{
    if (segs_.empty()) return nullptr;
    if (t <= 0.0) return &segs_.front();

    const double T = segs_.back().t0 + segs_.back().dur;
    if (t >= T) return &segs_.back();

    for (const auto &s : segs_) {
        if (t <= s.t0 + s.dur + 1e-15) return &s;
    }
    return &segs_.back();
}


double SCurveInterpret::x(double t) const
{
    if (segs_.empty()) return xe;
    t = std::clamp(t, 0.0, TotalTime());
    const Segment* s = find_seg(t);    if (!s) return xe;
    double dt = t - s->t0;
    return poly_x(s->x0, s->v0, s->a0, s->j0, dt);
}

double SCurveInterpret::v(double t) const
{
    if (segs_.empty()) return ve;
    t = std::clamp(t, 0.0, TotalTime());
    const Segment* s = find_seg(t);    if (!s) return ve;
    double dt = t - s->t0;
    return poly_v(s->v0, s->a0, s->j0, dt);
}

double SCurveInterpret::a(double t) const
{
    if (segs_.empty()) return 0.0;
    t = std::clamp(t, 0.0, TotalTime());
    const Segment* s = find_seg(t);    if (!s) return 0;
    double dt = t - s->t0;
    return poly_a(s->a0, s->j0, dt);
}

double SCurveInterpret::j(double t) const
{
    if (segs_.empty()) return 0.0;
    t = std::clamp(t, 0.0, TotalTime());
    const Segment* s = find_seg(t);    if (!s) return 0;
    return s->j0;
}

// ========================= 调试/验证 =========================

void SCurveInterpret::print_segments() const
{
    auto name = [](Phase p)->const char*{
        switch(p){
            case J1: return "J1";
            case A1: return "A1";
            case J2: return "J2";
            case V:  return "V";
            case J3: return "J3";
            case D1: return "D1";
            case J4: return "J4";
        }
        return "?";
    };

    std::cout << "==== S-Curve Segments ====\n";
    for (size_t i=0;i<segs_.size();++i){
        const auto &s = segs_[i];
        std::cout << "seg " << i << " [" << name(s.ph) << "] "
                  << "t0=" << s.t0 << ", dur=" << s.dur
                  << ", j=" << s.j0
                  << ", x0=" << s.x0 << ", v0=" << s.v0 << ", a0=" << s.a0
                  << "\n";
    }
    std::cout << "TotalTime=" << TotalTime()
              << "  S=" << (xe-x0)
              << "  v0=" << v0 << " ve=" << ve << " vm=" << vm
              << "  am=" << am << " dm=" << dm << " jm=" << jm
              << "\n";
}

bool SCurveInterpret::validate_segments(double eps) const
{
    if (segs_.empty()) return false;
    if (!finite(TotalTime())) return false;

    // 约束幅值必须正
    if (jm <= 0.0 || am <= 0.0 || dm <= 0.0) return false;

    // 段时长必须非负
    for (auto &s : segs_) {
        if (!finite(s.t0) || !finite(s.dur)) return false;
        if (s.dur < -eps) return false;
    }

    // 简单一致性：段起点递增
    for (size_t i=1;i<segs_.size();++i){
        if (segs_[i].t0 + eps < segs_[i-1].t0) return false;
    }

    // 末端误差检查（位置/速度）
    const double xf = x(TotalTime());
    const double vf = v(TotalTime());
    if (std::abs(xf - xe) > 1e-4) return false;
    if (std::abs(vf - ve) > 1e-4) return false;

    for (size_t i = 1; i < segs_.size(); ++i) {
        const auto& p = segs_[i-1];
        const auto& c = segs_[i];

        double x_end = poly_x(p.x0, p.v0, p.a0, p.j0, p.dur);
        double v_end = poly_v(p.v0, p.a0, p.j0, p.dur);
        double a_end = poly_a(p.a0, p.j0, p.dur);

        if (std::abs(x_end - c.x0) > 1e-6) return false;
        if (std::abs(v_end - c.v0) > 1e-6) return false;
        if (std::abs(a_end - c.a0) > 1e-6) return false;
    }

    return true;
}
