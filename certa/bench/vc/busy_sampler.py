#!/usr/bin/env python3
"""busy_sampler.py SECONDS: until killed, every SECONDS a line of the CPU that processes outside this one's session
used in those seconds (cores busy on average; kernel threads left out), with the busiest three, after the epoch
second of the line. vc/near_fast_run.sh starts it in its own session, so the run's own processes are not counted."""
import os
import sys
import time

dt = float(sys.argv[1])
hz = os.sysconf("SC_CLK_TCK")
me = os.getsid(0)


def ticks():
    out = {}
    for p in os.listdir("/proc"):
        if not p.isdigit():
            continue
        try:
            with open(f"/proc/{p}/stat") as f:
                s = f.read()
        except OSError:
            continue
        r = s.rfind(")")
        comm, f = s[s.find("(") + 1:r], s[r + 2:].split()
        ppid, sid = int(f[1]), int(f[3])
        if sid == me or int(p) == 2 or ppid == 2:
            continue
        out[int(p)] = (comm, int(f[11]) + int(f[12]))
    return out


print("epoch\tcores\tbusiest", flush=True)
prev = ticks()
while True:
    time.sleep(dt)
    cur = ticks()
    used = sorted(((t - prev.get(p, (c, 0))[1], c) for p, (c, t) in cur.items()), reverse=True)
    total = sum(u for u, _ in used if u > 0) / (dt * hz)
    top = ", ".join(f"{c} {u / (dt * hz):.2f}" for u, c in used[:3] if u > 0)
    print(f"{time.time():.0f}\t{total:.2f}\t{top}", flush=True)
    prev = cur
