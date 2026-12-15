import json
import os
import subprocess
import sys
import time

import psutil

TIMEOUT = 900
STATE_LIMIT_GB = 2.0
n_from = int(sys.argv[1]) if len(sys.argv) > 1 else 3
n_to = int(sys.argv[2]) if len(sys.argv) > 2 else 30
os.makedirs("results", exist_ok=True)
log_path = "results/task3_scaling.jsonl"

for n in range(n_from, n_to + 1):
    state_gb = 2 ** (n + 1) * 16 / 2 ** 30
    if state_gb > STATE_LIMIT_GB:
        rec = {"n": n, "status": "skipped_memory", "note": f"вектор стану {state_gb:.0f} ГіБ > {STATE_LIMIT_GB} ГіБ"}
        print(json.dumps(rec, ensure_ascii=False), flush=True)
        with open(log_path, "a") as f:
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")
        break
    cmd = [sys.executable, "task3_point.py", str(n), "256"]
    t0 = time.perf_counter()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    ps = psutil.Process(proc.pid)
    peak, timed_out = 0, False
    while proc.poll() is None:
        try:
            peak = max(peak, ps.memory_info().rss)
        except psutil.Error:
            pass
        if time.perf_counter() - t0 > TIMEOUT:
            proc.kill()
            timed_out = True
            break
        time.sleep(0.1)
    out, err = proc.communicate()
    wall = time.perf_counter() - t0
    if timed_out:
        rec = {"n": n, "status": "timeout", "wall": wall}
    elif proc.returncode != 0:
        rec = {"n": n, "status": "error", "wall": wall, "err": err.strip()[-300:]}
    else:
        rec = json.loads(out.strip().splitlines()[-1])
        rec.update(status="ok", wall=wall)
    rec["peak_rss_mb"] = round(peak / 2 ** 20, 1)
    print(json.dumps(rec, ensure_ascii=False), flush=True)
    with open(log_path, "a") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    if rec["status"] != "ok":
        break
    time.sleep(5)
