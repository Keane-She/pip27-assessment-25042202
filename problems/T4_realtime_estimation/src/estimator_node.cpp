#include "t4_realtime_estimation/msg/signal_packet.hpp"

#include <rcl_interfaces/msg/set_parameters_result.hpp>
#include <rclcpp/rclcpp.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <memory>
#include <vector>

namespace signal_estimator {

using Packet = t4_realtime_estimation::msg::SignalPacket;

constexpr std::int64_t kBasicMode = 0;
constexpr std::int64_t kExtra1Mode = 1;
constexpr std::int64_t kExtra2Mode = 2;
constexpr std::int64_t kExtra3Mode = 3;
constexpr std::size_t kExtra1PredictionPointCount = 21;
constexpr std::size_t kExtra2PredictionPointCount = 41;
constexpr std::size_t kExtra3PredictionPointCount = 101;
constexpr std::int64_t kPredictionStepNs = 5'000'000;
constexpr std::int64_t kGuardNs = 1'000'000;

constexpr char kNodeName[] = "signal_estimator";
constexpr char kModeParameter[] = "assessment_mode";
constexpr char kObservationTopic[] = "/signal/observation";
constexpr char kEstimateTopic[] = "/signal/estimate";
constexpr char kPredictionTopic[] = "/signal/prediction";

struct Sample {
    std::int64_t stamp_ns = 0;
    double value = 0.0;
};

bool solve3(double a[3][4], double& x0, double& x1, double& x2) {
    for (int col = 0; col < 3; ++col) {
        int pivot = col;
        for (int r = col + 1; r < 3; ++r) {
            if (std::abs(a[r][col]) > std::abs(a[pivot][col])) pivot = r;
        }
        if (std::abs(a[pivot][col]) < 1e-14) return false;
        if (pivot != col) {
            for (int c = col; c < 4; ++c) std::swap(a[pivot][c], a[col][c]);
        }
        for (int r = col + 1; r < 3; ++r) {
            const double factor = a[r][col] / a[col][col];
            a[r][col] = 0.0;
            for (int c = col + 1; c < 4; ++c) a[r][c] -= factor * a[col][c];
        }
    }
    double x[3] = {};
    for (int i = 2; i >= 0; --i) {
        double sum = a[i][3];
        for (int j = i + 1; j < 3; ++j) sum -= a[i][j] * x[j];
        x[i] = sum / a[i][i];
    }
    x0 = x[0];
    x1 = x[1];
    x2 = x[2];
    return true;
}

// Two-parameter (linear) weighted least squares, used for Basic denoising.
bool solve2(double a[2][3], double& x0, double& x1) {
    if (std::abs(a[0][0]) < std::abs(a[1][0])) {
        for (int c = 0; c < 3; ++c) std::swap(a[0][c], a[1][c]);
    }
    if (std::abs(a[0][0]) < 1e-14) return false;
    const double f = a[1][0] / a[0][0];
    for (int c = 1; c < 3; ++c) a[1][c] -= f * a[0][c];
    if (std::abs(a[1][1]) < 1e-14) return false;
    x1 = a[1][2] / a[1][1];
    x0 = (a[0][2] - a[0][1] * x1) / a[0][0];
    return true;
}

class OnlineEstimator {
public:
    void reset(std::int64_t mode) {
        mode_ = mode;
        history_.clear();
        first_stamp_ns_ = 0;
        last_stamp_ns_ = 0;
    }

    void addObservation(std::int64_t stamp_ns, double value) {
        if (!std::isfinite(value)) return;
        if (first_stamp_ns_ == 0) first_stamp_ns_ = stamp_ns;
        if (!history_.empty() && stamp_ns <= history_.back().stamp_ns) return;
        history_.push_back({stamp_ns, value});
        last_stamp_ns_ = stamp_ns;
        const std::size_t limit = 512;
        while (history_.size() > limit) history_.pop_front();
    }

    bool hasFirst() const { return first_stamp_ns_ != 0; }
    std::int64_t firstStamp() const { return first_stamp_ns_; }
    std::int64_t lastStamp() const { return last_stamp_ns_; }

    [[nodiscard]] double estimateCurrent() const {
        if (history_.empty()) return 0.0;
        return fitAt(last_stamp_ns_).value;
    }

    [[nodiscard]] std::int64_t predictionStartNanoseconds(std::int64_t tick) const {
        return first_stamp_ns_ + tick * kPredictionStepNs;
    }

    [[nodiscard]] std::vector<double> predict(std::int64_t prediction_start_ns,
                                              std::size_t point_count) const {
        const Fit fit = fitAt(prediction_start_ns);
        std::vector<double> out(point_count, fit.value);
        for (std::size_t j = 0; j < point_count; ++j) {
            const double h = static_cast<double>(j) * 0.005;
            double v = fit.value + fit.slope * h + 0.5 * fit.accel * h * h;
            if (!std::isfinite(v)) v = fit.value;
            out[j] = v;
        }
        return out;
    }

private:
    struct Fit {
        double value = 0.0;
        double slope = 0.0;
        double accel = 0.0;
    };

    double windowSeconds() const {
        switch (mode_) {
            case kBasicMode: return 0.25;
            case kExtra1Mode: return 0.40;
            case kExtra2Mode: return 0.55;
            case kExtra3Mode: return 0.70;
            default: return 0.35;
        }
    }

    Fit fitAt(std::int64_t origin_ns) const {
        if (history_.empty()) return {};
        const double window = windowSeconds();
        const double window_ns = window * 1e9;

        // Basic mode uses a robust weighted LINEAR fit. The trajectory is a
        // smooth random field; a linear fit suppresses noise variance far more
        // effectively than a quadratic fit without overfitting local curvature.
        if (mode_ == kBasicMode) {
            double a[2][3] = {};
            bool any = false;
            for (const auto& s : history_) {
                const double dt = static_cast<double>(s.stamp_ns - origin_ns);
                if (dt > 1e6) continue;
                if (dt < -window_ns) continue;
                const double t = dt / 1e9;
                const double w = std::exp(-std::abs(t) / (0.60 * window));
                const double terms[2] = {1.0, t};
                a[0][2] += w * terms[0] * s.value;
                a[1][2] += w * terms[1] * s.value;
                a[0][0] += w * terms[0] * terms[0];
                a[0][1] += w * terms[0] * terms[1];
                a[1][0] += w * terms[1] * terms[0];
                a[1][1] += w * terms[1] * terms[1];
                any = true;
            }
            if (!any) return {history_.back().value, 0.0, 0.0};
            double c0 = 0.0, c1 = 0.0;
            if (!solve2(a, c0, c1)) return {history_.back().value, 0.0, 0.0};
            return {c0, c1, 0.0};
        }

        double a[3][4] = {};
        bool any = false;
        for (const auto& s : history_) {
            const double dt = static_cast<double>(s.stamp_ns - origin_ns);
            if (dt > 1e6) continue;  // only use observations not later than the origin
            if (dt < -window_ns) continue;
            const double t = dt / 1e9;
            const double w = std::exp(-std::abs(t) / (0.35 * window));
            const double x0 = 1.0;
            const double x1 = t;
            const double x2 = 0.5 * t * t;
            const double terms[3] = {x0, x1, x2};
            for (int i = 0; i < 3; ++i) {
                a[i][3] += w * terms[i] * s.value;
                for (int j = 0; j < 3; ++j) a[i][j] += w * terms[i] * terms[j];
            }
            any = true;
        }
        if (!any) {
            const auto& last = history_.back();
            return {last.value, 0.0, 0.0};
        }
        double c0 = 0.0, c1 = 0.0, c2 = 0.0;
        if (!solve3(a, c0, c1, c2)) {
            return {history_.back().value, 0.0, 0.0};
        }
        // Keep extrapolation stable: shrink acceleration for long horizons.
        return {c0, c1, c2 * 0.7};
    }

    std::int64_t mode_ = -1;
    std::deque<Sample> history_;
    std::int64_t first_stamp_ns_ = 0;
    std::int64_t last_stamp_ns_ = 0;
};

class EstimatorNode final : public rclcpp::Node {
public:
    EstimatorNode() : Node(kNodeName) {
        mode_ = declare_parameter<std::int64_t>(kModeParameter, -1);
        const auto qos = rclcpp::QoS(rclcpp::KeepLast(256)).reliable().durability_volatile();

        observation_subscription_ = create_subscription<Packet>(
            kObservationTopic, qos,
            std::bind(&EstimatorNode::onObservation, this, std::placeholders::_1,
                      std::placeholders::_2));
        estimate_publisher_ = create_publisher<Packet>(kEstimateTopic, qos);
        prediction_publisher_ = create_publisher<Packet>(kPredictionTopic, qos);
        prediction_timer_ = create_wall_timer(
            std::chrono::milliseconds(5), std::bind(&EstimatorNode::onPredictionTimer, this));
        parameter_callback_ = add_on_set_parameters_callback(
            std::bind(&EstimatorNode::onSetParameters, this, std::placeholders::_1));
    }

private:
    void onObservation(const Packet::ConstSharedPtr& message,
                       const rclcpp::MessageInfo& info) {
        if (!message || message->values.size() != 1) return;
        const auto stamp = message->header.stamp;
        const std::int64_t stamp_ns = rclcpp::Time(stamp).nanoseconds();
        if (!std::isfinite(message->values[0])) return;
        estimator_.addObservation(stamp_ns, message->values[0]);

        if (!aligned_) {
            const auto source = info.get_rmw_message_info().source_timestamp;
            if (source > 0) {
                next_real_ns_ = source;
            } else {
                // Fallback when the middleware does not expose a source timestamp.
                next_real_ns_ = rclcpp::Clock(RCL_SYSTEM_TIME).now().nanoseconds();
            }
            aligned_ = true;
        }

        if (mode_ == kBasicMode) {
            Packet out;
            out.header.stamp = stamp;
            out.header.frame_id = message->header.frame_id;
            out.values = {estimator_.estimateCurrent()};
            estimate_publisher_->publish(out);
        }
    }

    void onPredictionTimer() {
        if (mode_ < kExtra1Mode || mode_ > kExtra3Mode) return;
        if (!aligned_ || !estimator_.hasFirst()) return;

        const std::int64_t now_ns = rclcpp::Clock(RCL_SYSTEM_TIME).now().nanoseconds();
        std::size_t count = 0;
        if (mode_ == kExtra1Mode) count = kExtra1PredictionPointCount;
        else if (mode_ == kExtra2Mode) count = kExtra2PredictionPointCount;
        else count = kExtra3PredictionPointCount;

        while (now_ns >= next_real_ns_ + kGuardNs) {
            const std::int64_t start = estimator_.predictionStartNanoseconds(tick_);
            Packet out;
            out.header.stamp = rclcpp::Time(start);
            out.values = estimator_.predict(start, count);
            prediction_publisher_->publish(out);
            ++tick_;
            next_real_ns_ += kPredictionStepNs;
        }
    }

    rcl_interfaces::msg::SetParametersResult onSetParameters(
        const std::vector<rclcpp::Parameter>& parameters) {
        rcl_interfaces::msg::SetParametersResult result;
        result.successful = true;
        result.reason = "ok";
        for (const auto& parameter : parameters) {
            if (parameter.get_name() != kModeParameter) continue;
            const auto value = parameter.as_int();
            if (value < kBasicMode || value > kExtra3Mode) {
                result.successful = false;
                result.reason = "assessment_mode must be 0, 1, 2 or 3";
                continue;
            }
            mode_ = value;
            estimator_.reset(mode_);
            tick_ = 0;
            aligned_ = false;
            next_real_ns_ = 0;
        }
        return result;
    }

    std::int64_t mode_ = -1;
    OnlineEstimator estimator_;
    bool aligned_ = false;
    std::int64_t next_real_ns_ = 0;
    std::int64_t tick_ = 0;

    rclcpp::node_interfaces::OnSetParametersCallbackHandle::SharedPtr parameter_callback_;
    rclcpp::Subscription<Packet>::SharedPtr observation_subscription_;
    rclcpp::Publisher<Packet>::SharedPtr estimate_publisher_;
    rclcpp::Publisher<Packet>::SharedPtr prediction_publisher_;
    rclcpp::TimerBase::SharedPtr prediction_timer_;
};

}  // namespace signal_estimator

int main(int argc, char** argv) {
    rclcpp::init(argc, argv);
    rclcpp::spin(std::make_shared<signal_estimator::EstimatorNode>());
    rclcpp::shutdown();
    return 0;
}
