#!/usr/bin/env python3
# 在 problems/T3_signal_identification 目录下运行：
#   python3 dev_grade.py
# 用官方公开样例（含真噪声 + truth.json 阈值）严格判定每个样例是否通过。
import json, math, subprocess, os, sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "examples")
EXE = "./dev_check"

samples = [
    ("basic/constant", 0,  "基础-常值"),
    ("basic/linear",   0,  "基础-匀速"),
    ("extra1",        10,  "拓展1-匀加速"),
    ("extra2",        20,  "拓展2-正弦"),
    ("extra3",        20,  "拓展3-匀加速叠加正弦"),
]

total = 0
earned = 0
basic_ok = True

for d, pts, name in samples:
    cfg = json.load(open(os.path.join(ROOT, d, "config.json")))
    truth = json.load(open(os.path.join(ROOT, d, "truth.json")))
    out = subprocess.check_output(
        [EXE, cfg["mode"], str(cfg["noise_stddev"]), os.path.join(ROOT, d, "observations.csv")],
        text=True)
    got = [float(x) for x in out.strip().split()]
    ref = truth["parameters"]
    names = truth["active_parameter_names"]
    tol = truth["grading"]["absolute_tolerance"]
    phase_err = truth["grading"].get("phase_error", "")
    ok = True
    details = []
    for i, pn in enumerate(names):
        g, r, tt = got[i], ref[i], tol[i]
        if phase_err and pn == "phi":
            diff = abs(g - r) % (2 * math.pi)
            diff = min(diff, 2 * math.pi - diff)
        else:
            diff = abs(g - r)
        good = diff <= tt
        ok = ok and good
        details.append("    %-3s got=% .6f ref=% .6f err=%.6f tol=%.6f %s"
                       % (pn, g, r, diff, tt, "OK" if good else "FAIL"))
    mark = "PASS" if ok else "FAIL"
    print("[%-16s] %-22s (%2d分): %s" % (d, name, pts, mark))
    if not ok or "-v" in sys.argv:
        print("\n".join(details))
    if pts == 0 and not ok:
        basic_ok = False
    total += pts
    if ok:
        earned += pts

print("\nT3 官方样例实测：%d / %d 拓展分" % (earned, total))
print("基础任务：%s" % ("全部通过" if basic_ok else "存在未通过，请注意！"))
