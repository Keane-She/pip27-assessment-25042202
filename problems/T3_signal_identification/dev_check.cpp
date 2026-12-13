// 本地开发工具：读一条公开样例的观测序列，输出 6 个估计参数。
// 不属于测评代码（测评只编译 src/ 下文件），可放心放在题目根目录。
#include "signal_identifier.hpp"
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

static SignalMode parseMode(const std::string& s) {
    if (s == "Constant") return SignalMode::Constant;
    if (s == "Linear") return SignalMode::Linear;
    if (s == "Quadratic") return SignalMode::Quadratic;
    if (s == "Sine") return SignalMode::Sine;
    if (s == "QuadraticSine") return SignalMode::QuadraticSine;
    throw std::runtime_error("bad mode: " + s);
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::cerr << "usage: dev_check <mode> <noise_stddev> <csv>\n";
        return 2;
    }
    SignalMode mode = parseMode(argv[1]);
    double sigma = std::stod(argv[2]);
    std::ifstream in(argv[3]);
    if (!in) { std::cerr << "cannot open " << argv[3] << "\n"; return 2; }

    SignalIdentifier id(mode, sigma);
    std::string line;
    std::getline(in, line);  // header
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::istringstream ss(line);
        std::string ts, obs;
        if (!std::getline(ss, ts, ',')) continue;
        if (!std::getline(ss, obs, ',')) break;
        id.update(std::stod(ts), std::stod(obs));
    }
    auto p = id.estimate().parameters;
    std::cout << std::setprecision(17);
    for (int i = 0; i < 6; ++i) {
        if (i) std::cout << ' ';
        std::cout << p[i];
    }
    std::cout << "\n";
    return 0;
}
