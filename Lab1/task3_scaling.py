import json
import os
import subprocess
import sys
import time

import psutil

POINTS = {4: 15, 5: 21, 6: 35, 7: 77, 8: 143, 9: 323, 10: 899, 11: 1763,
          12: 3599, 13: 6557, 14: 11663}
A = 2
TIMEOUT = 900

mode = sys.argv[1]
n_from = int(sys.argv[2]) if len(sys.argv) > 2 else 4
n_to = int(sys.argv[3]) if len(sys.argv) > 3 else 14
os.makedirs("results", exist_ok=True)
log_path = f"results/task3_{mode}.jsonl"

for n in range(n_from, n_to + 1):
    N = POINTS[n]
    if mode == "std":
        shots, mult = 2048, "matrix"
        state_gb = 2 ** (3 * n) * 16 / 2 ** 30
        if state_gb > 0.75 * psutil.virtual_memory().total / 2 ** 30:
            rec = {"mode": mode, "N": N, "n": n, "qubits": 3 * n, "status": "out_of_memory",
                   "note": f"вектор стану {state_gb:.0f} ГіБ > 75% RAM"}
            print(json.dumps(rec, ensure_ascii=False), flush=True)
            with open(log_path, "a") as f:
                f.write(json.dumps(rec, ensure_ascii=False) + "\n")
            break
    else:
        shots, mult = 20, ("matrix" if n <= 10 else "mcx")

    cmd = [sys.executable, "task3_point.py", mode, str(N), str(A), str(shots), mult]
    t0 = time.perf_counter()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    ps = psutil.Process(proc.pid)
    peak = 0
    timed_out = False
    while proc.poll() is None:
        try:
            peak = max(peak, ps.memory_info().rss)
        except psutil.Error:
            pass
        if time.perf_counter() - t0 > TIMEOUT:
            proc.kill()
            timed_out = True
            break
        time.sleep(0.2)
    out, err = proc.communicate()
    wall = time.perf_counter() - t0
    if timed_out:
        rec = {"mode": mode, "N": N, "n": n, "status": "timeout", "wall": wall}
    elif proc.returncode != 0:
        rec = {"mode": mode, "N": N, "n": n, "status": "error", "wall": wall, "err": err.strip()[-300:]}
    else:
        rec = json.loads(out.strip().splitlines()[-1])
        rec["wall"] = wall
    rec["peak_rss_mb"] = round(peak / 2 ** 20, 1)
    print(json.dumps(rec, ensure_ascii=False), flush=True)
    with open(log_path, "a") as f:
        f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    if rec["status"] in ("timeout", "error"):
        break
    time.sleep(10)
