#pragma once
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>
#include <algorithm>
#include <iostream>

#include "SCurveInterpret.h"

// 头文件里提供实现：必须 inline（或 static，但 inline 更推荐）
inline bool export_scurve_csv(const SCurveInterpret& s,
                       const std::string& path,
                       double dt)
{
    if (dt <= 0.0) return false;

    const double T = s.TotalTime();
    if (!(T > 0.0) || !std::isfinite(T)) return false;

    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;

    ofs << std::setprecision(17);
    ofs << "t,x,v,a,j\n";

    // 让最后一个点精确落到 T
    const int N = std::max(1, (int)std::ceil(T / dt));
    for (int i = 0; i <= N; ++i) {
        double t = (i == N) ? T : (i * dt);
        ofs << t << ","
            << s.x(t) << ","
            << s.v(t) << ","
            << s.a(t) << ","
            << s.j(t) << "\n";
    }
    return true;
}