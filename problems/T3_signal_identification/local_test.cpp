#include "signal_identifier.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <vector>

int main() {
    const double kPi = 3.14159265358979323846;
    const double t0 = 100.0;
    const double dt = 0.01;
    const int n = 1001;

    auto check = [&](SignalMode mode, const std::vector<double>& truth,
                     const std::vector<std::size_t>& indices) {
        SignalIdentifier id(mode, 0.0);
        for (int i = 0; i < n; ++i) {
            const double t = t0 + i * dt;
            const double tau = t - t0;
            double s = 0.0;
            switch (mode) {
                case SignalMode::Constant:
                    s = truth[0];
                    break;
                case SignalMode::Linear:
                    s = truth[0] + truth[1] * tau;
                    break;
                case SignalMode::Quadratic:
                    s = truth[0] + truth[1] * tau + 0.5 * truth[2] * tau * tau;
                    break;
                case SignalMode::Sine:
                    s = truth[0] + truth[1] * std::sin(2 * kPi * truth[2] * tau + truth[3]);
                    break;
                case SignalMode::QuadraticSine:
                    s = truth[0] + truth[1] * tau + 0.5 * truth[2] * tau * tau +
                        truth[3] * std::sin(2 * kPi * truth[4] * tau + truth[5]);
                    break;
            }
            id.update(t, s);
        }
        const auto est = id.estimate();
        bool ok = true;
        for (auto idx : indices) {
            double diff = std::abs(est.parameters[idx] - truth[idx]);
            if (idx == 3 || idx == 5) {
                diff = std::abs(std::atan2(std::sin(est.parameters[idx] - truth[idx]),
                                           std::cos(est.parameters[idx] - truth[idx])));
            }
            if (diff > 2e-3) ok = false;
        }
        std::cout << "mode " << static_cast<int>(mode) << ": ";
        for (auto v : est.parameters) std::cout << v << " ";
        std::cout << (ok ? " OK" : " FAIL") << "\n";
        return ok;
    };

    bool all = true;
    all &= check(SignalMode::Constant, {2.5, 0, 0, 0, 0, 0}, {0});
    all &= check(SignalMode::Linear, {1.2, -0.8, 0, 0, 0, 0}, {0, 1});
    all &= check(SignalMode::Quadratic, {0.5, 1.0, 0.4, 0, 0, 0}, {0, 1, 2});
    all &= check(SignalMode::Sine, {1.0, 2.0, 0.7, 0.6, 0, 0}, {0, 1, 2, 3});
    all &= check(SignalMode::QuadraticSine, {0.3, 0.5, 0.2, 1.5, 1.1, -1.0}, {0, 1, 2, 3, 4, 5});
    return all ? 0 : 1;
}
