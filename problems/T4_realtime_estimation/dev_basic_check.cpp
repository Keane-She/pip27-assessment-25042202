// 本地开发工具：离线复现 T4 Basic 的去噪估计（不依赖 ROS2）。
// 与 src/estimator_node.cpp 的 OnlineEstimator(基础模式) 使用相同算法。
// 用法: dev_basic_check <observations.csv>
// 输出: timestamp,estimate 两列，供 dev_basic_grade.py 对齐真值算 RMSE。
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

struct Sample { double t; double v; };

bool solve2(double a[2][3], double& x0, double& x1) {
    if (std::abs(a[0][0]) < std::abs(a[1][0]))
        for (int c = 0; c < 3; ++c) std::swap(a[0][c], a[1][c]);
    if (std::abs(a[0][0]) < 1e-14) return false;
    const double f = a[1][0] / a[0][0];
    for (int c = 1; c < 3; ++c) a[1][c] -= f * a[0][c];
    if (std::abs(a[1][1]) < 1e-14) return false;
    x1 = a[1][2] / a[1][1];
    x0 = (a[0][2] - a[0][1] * x1) / a[0][0];
    return true;
}

double estimateCurrent(const std::deque<Sample>& hist) {
    if (hist.empty()) return 0.0;
    const double window = 0.25;  // Basic 模式窗口
    const double origin = hist.back().t;
    double a[2][3] = {};
    bool any = false;
    for (const auto& s : hist) {
        const double dt = s.t - origin;
        if (dt > 0.001) continue;
        if (dt < -window) continue;
        const double w = std::exp(-std::abs(dt) / (0.60 * window));
        const double terms[2] = {1.0, dt};
        for (int i = 0; i < 2; ++i) {
            a[i][2] += w * terms[i] * s.v;
            for (int j = 0; j < 2; ++j) a[i][j] += w * terms[i] * terms[j];
        }
        any = true;
    }
    if (!any) return hist.back().v;
    double c0 = 0, c1 = 0;
    if (!solve2(a, c0, c1)) return hist.back().v;
    return c0;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "usage: dev_basic_check <observations.csv>\n"; return 2; }
    std::ifstream in(argv[1]);
    if (!in) { std::cerr << "cannot open " << argv[1] << "\n"; return 2; }
    std::deque<Sample> hist;
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream ss(line);
        std::string ts, obs;
        if (!std::getline(ss, ts, ',')) continue;
        if (!std::getline(ss, obs, ',')) break;
        double t = std::stod(ts), v = std::stod(obs);
        if (!std::isfinite(v)) continue;
        if (!hist.empty() && t <= hist.back().t) continue;
        hist.push_back({t, v});
        while (hist.size() > 512) hist.pop_front();
        std::cout << std::setprecision(12) << t << "," << estimateCurrent(hist) << "\n";
    }
    return 0;
}
