#include "signal_identifier.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace {

using ld = long double;

constexpr ld kPi = 3.141592653589793238462643383279502884L;

bool solveLinear(std::vector<std::vector<ld>> a, std::vector<ld> b, std::vector<ld>& x) {
    const int n = static_cast<int>(b.size());
    for (int col = 0; col < n; ++col) {
        int pivot = col;
        for (int r = col + 1; r < n; ++r) {
            if (std::abs(a[r][col]) > std::abs(a[pivot][col])) pivot = r;
        }
        if (std::abs(a[pivot][col]) < 1e-18L) return false;
        if (pivot != col) {
            std::swap(a[pivot], a[col]);
            std::swap(b[pivot], b[col]);
        }
        for (int r = col + 1; r < n; ++r) {
            const ld factor = a[r][col] / a[col][col];
            a[r][col] = 0;
            for (int c = col + 1; c < n; ++c) a[r][c] -= factor * a[col][c];
            b[r] -= factor * b[col];
        }
    }
    x.assign(n, 0);
    for (int i = n - 1; i >= 0; --i) {
        ld sum = b[i];
        for (int j = i + 1; j < n; ++j) sum -= a[i][j] * x[j];
        x[i] = sum / a[i][i];
    }
    return true;
}

ld wrapPhase(ld phi) {
    while (phi >= kPi) phi -= 2 * kPi;
    while (phi < -kPi) phi += 2 * kPi;
    return phi;
}

struct FitResult {
    ld sse;
    std::vector<ld> coef;
    bool ok;
};

FitResult fitAtFrequency(const std::vector<ld>& tau, const std::vector<ld>& y,
                         bool with_quadratic, double frequency) {
    const int p = with_quadratic ? 5 : 3;
    std::vector<std::vector<ld>> ata(p, std::vector<ld>(p, 0));
    std::vector<ld> aty(p, 0);
    const ld w = 2 * kPi * static_cast<ld>(frequency);

    for (std::size_t k = 0; k < tau.size(); ++k) {
        std::vector<ld> x(p);
        x[0] = 1;
        if (with_quadratic) {
            x[1] = tau[k];
            x[2] = 0.5L * tau[k] * tau[k];
            x[3] = std::cos(w * tau[k]);
            x[4] = std::sin(w * tau[k]);
        } else {
            x[1] = std::cos(w * tau[k]);
            x[2] = std::sin(w * tau[k]);
        }
        for (int i = 0; i < p; ++i) {
            aty[i] += x[i] * y[k];
            for (int j = 0; j < p; ++j) ata[i][j] += x[i] * x[j];
        }
    }

    std::vector<ld> coef;
    if (!solveLinear(ata, aty, coef)) return {std::numeric_limits<ld>::infinity(), {}, false};

    ld sse = 0;
    for (std::size_t k = 0; k < tau.size(); ++k) {
        ld pred = 0;
        if (with_quadratic) {
            pred = coef[0] + coef[1] * tau[k] + coef[2] * 0.5L * tau[k] * tau[k] +
                   coef[3] * std::cos(w * tau[k]) + coef[4] * std::sin(w * tau[k]);
        } else {
            pred = coef[0] + coef[1] * std::cos(w * tau[k]) + coef[2] * std::sin(w * tau[k]);
        }
        const ld diff = y[k] - pred;
        sse += diff * diff;
    }
    return {sse, coef, true};
}

double refineFrequency(const std::vector<ld>& tau, const std::vector<ld>& y,
                       bool with_quadratic, double left, double right) {
    const ld golden = (std::sqrt(5.0L) - 1) / 2;
    ld c = right - golden * (right - left);
    ld d = left + golden * (right - left);
    ld fc = fitAtFrequency(tau, y, with_quadratic, static_cast<double>(c)).sse;
    ld fd = fitAtFrequency(tau, y, with_quadratic, static_cast<double>(d)).sse;
    for (int i = 0; i < 60; ++i) {
        if (fc < fd) {
            right = d;
            d = c;
            fd = fc;
            c = right - golden * (right - left);
            fc = fitAtFrequency(tau, y, with_quadratic, static_cast<double>(c)).sse;
        } else {
            left = c;
            c = d;
            fc = fd;
            d = left + golden * (right - left);
            fd = fitAtFrequency(tau, y, with_quadratic, static_cast<double>(d)).sse;
        }
    }
    return static_cast<double>((left + right) / 2);
}

}  // namespace

struct SignalIdentifier::Impl {
    Impl(SignalMode mode, double noise_stddev) : mode(mode), noise_stddev(noise_stddev) {}

    SignalMode mode;
    double noise_stddev;
    std::vector<ld> tau;
    std::vector<ld> y;
    bool has_first = false;
    double t0 = 0.0;
};

SignalIdentifier::SignalIdentifier(SignalMode mode, double noise_stddev)
    : impl_(std::make_unique<Impl>(mode, noise_stddev)) {}

SignalIdentifier::~SignalIdentifier() = default;

void SignalIdentifier::update(double timestamp, double observation) {
    if (!impl_->has_first) {
        impl_->t0 = timestamp;
        impl_->has_first = true;
    }
    impl_->tau.push_back(static_cast<ld>(timestamp - impl_->t0));
    impl_->y.push_back(static_cast<ld>(observation));
}

ParameterEstimate SignalIdentifier::estimate() const {
    ParameterEstimate result;
    result.parameters.fill(0.0);
    const auto& tau = impl_->tau;
    const auto& y = impl_->y;
    if (tau.empty()) return result;

    switch (impl_->mode) {
        case SignalMode::Constant: {
            ld sum = 0;
            for (auto v : y) sum += v;
            result.parameters[0] = static_cast<double>(sum / static_cast<ld>(y.size()));
            return result;
        }
        case SignalMode::Linear:
        case SignalMode::Quadratic: {
            const int p = (impl_->mode == SignalMode::Linear) ? 2 : 3;
            std::vector<std::vector<ld>> ata(p, std::vector<ld>(p, 0));
            std::vector<ld> aty(p, 0);
            for (std::size_t k = 0; k < tau.size(); ++k) {
                std::vector<ld> x(p);
                x[0] = 1;
                x[1] = tau[k];
                if (p == 3) x[2] = 0.5L * tau[k] * tau[k];
                for (int i = 0; i < p; ++i) {
                    aty[i] += x[i] * y[k];
                    for (int j = 0; j < p; ++j) ata[i][j] += x[i] * x[j];
                }
            }
            std::vector<ld> coef;
            if (solveLinear(ata, aty, coef)) {
                for (int i = 0; i < p; ++i) result.parameters[i] = static_cast<double>(coef[i]);
            }
            return result;
        }
        case SignalMode::Sine:
        case SignalMode::QuadraticSine: {
            const bool with_quad = (impl_->mode == SignalMode::QuadraticSine);
            const ld span = tau.back();
            double step = 0.005;
            if (span > 0) step = std::max(0.0005, std::min(0.005, 0.25 / static_cast<double>(span)));

            double best_f = 0.2;
            ld best_sse = std::numeric_limits<ld>::infinity();
            for (double f = 0.2; f <= 2.0 + 1e-12; f += step) {
                const ld sse = fitAtFrequency(tau, y, with_quad, f).sse;
                if (sse < best_sse) {
                    best_sse = sse;
                    best_f = f;
                }
            }

            const double lo = std::max(0.2, best_f - step);
            const double hi = std::min(2.0, best_f + step);
            best_f = refineFrequency(tau, y, with_quad, lo, hi);

            const FitResult fit = fitAtFrequency(tau, y, with_quad, best_f);
            if (!fit.ok) return result;

            if (!with_quad) {
                const ld b = fit.coef[0];
                const ld c = fit.coef[1];  // coefficient of cos = A sin(phi)
                const ld s = fit.coef[2];  // coefficient of sin = A cos(phi)
                ld amp = std::sqrt(c * c + s * s);
                ld phi = wrapPhase(std::atan2(c, s));
                if (amp < 0) amp = -amp;
                result.parameters[0] = static_cast<double>(b);
                result.parameters[1] = static_cast<double>(amp);
                result.parameters[2] = best_f;
                result.parameters[3] = static_cast<double>(phi);
            } else {
                const ld c = fit.coef[3];
                const ld s = fit.coef[4];
                ld amp = std::sqrt(c * c + s * s);
                ld phi = wrapPhase(std::atan2(c, s));
                if (amp < 0) amp = -amp;
                result.parameters[0] = static_cast<double>(fit.coef[0]);
                result.parameters[1] = static_cast<double>(fit.coef[1]);
                result.parameters[2] = static_cast<double>(fit.coef[2]);
                result.parameters[3] = static_cast<double>(amp);
                result.parameters[4] = best_f;
                result.parameters[5] = static_cast<double>(phi);
            }
            return result;
        }
    }
    return result;
}
