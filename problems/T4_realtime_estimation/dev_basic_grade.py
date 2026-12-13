#!/usr/bin/env python3
# 在 problems/T4_realtime_estimation 目录下运行：
#   python3 dev_basic_grade.py
# 用公开 basic 样例真值，离线核对去噪 RMSE 是否达标（阈值 L = 0.46*sigma）。
# 注意：这只验证数值精度，不验证 ROS2 消息协议/20ms 延迟（那部分靠代码审查）。
import json, math, subprocess, os

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "examples", "basic")
EXE = "./dev_basic_v2"
CASES = ["rho_0p02", "rho_0p05", "rho_0p10", "rho_0p15", "rho_0p20"]
C_NOISE = 0.46

for c in CASES:
    d = os.path.join(ROOT, c)
    cfg = json.load(open(os.path.join(d, "config.json")))
    sigma = cfg["noise_stddev"]
    # 真值：1000Hz 网格，按时间线性插值
    truth = []
    with open(os.path.join(d, "truth.csv")) as f:
        next(f)
        for line in f:
            a, b = line.rstrip().split(",")
            truth.append((float(a), float(b)))
    ts_t = [p[0] for p in truth]

    est = subprocess.check_output([EXE, os.path.join(d, "observations.csv")], text=True)
    def truth_at(t):
        import bisect
        i = bisect.bisect_left(ts_t, t)
        if i == 0: return truth[0][1]
        if i >= len(truth): return truth[-1][1]
        t0, v0 = truth[i-1]; t1, v1 = truth[i]
        if t1 == t0: return v0
        return v0 + (v1 - v0) * (t - t0) / (t1 - t0)

    err2 = 0.0
    n = 0
    for line in est.strip().splitlines():
        a, b = line.split(",")
        e = float(b) - truth_at(float(a))
        err2 += e * e
        n += 1
    rmse = math.sqrt(err2 / n) if n else float("nan")
    L = C_NOISE * sigma
    ok = rmse <= L
    print("[%s] RMSE=%.5f  L=0.46*sigma=%.5f  sigma=%.4f  ratio=%.3f  %s"
          % (c, rmse, L, sigma, rmse / sigma if sigma else 0, "PASS" if ok else "FAIL"))
