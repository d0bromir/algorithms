#!/usr/bin/env python3
# Peak resident memory of a pipeline as a whole. Runs COMMAND in a session of
# its own and, every INTERVAL seconds, sums the resident memory (VmRSS) of every
# process in that session; the largest sum is the pipeline's peak. Also records
# each process's own peak (VmHWM, what /usr/bin/time's %M reports for a single
# process), whose sum bounds the pipeline's peak from above. The session's
# processes are found by a scan of /proc every 0.5 s.
#   pipeline_rss.py INTERVAL -- COMMAND...
# Prints one line: wall_s, peak_sum_kb, the time of that peak (s), sum_hwm_kb,
# samples, then name:hwm_kb for each process. Exits with COMMAND's status.
import os, subprocess, sys, time

if len(sys.argv) < 4 or sys.argv[2] != '--':
    sys.exit('usage: pipeline_rss.py INTERVAL -- COMMAND...')
interval = float(sys.argv[1])
t0 = time.time()
p = subprocess.Popen(sys.argv[3:], start_new_session=True)
sid = p.pid


def session(pid):
    with open(f'/proc/{pid}/stat', 'rb') as f:
        s = f.read()
    return int(s[s.rindex(b')') + 2:].split()[3])  # after "(comm)": state ppid pgrp session


def members():
    out = []
    for d in os.listdir('/proc'):
        if d.isdigit():
            try:
                if session(d) == sid:
                    out.append(int(d))
            except (OSError, ValueError, IndexError):
                pass
    return out


def status(pid):
    with open(f'/proc/{pid}/status') as f:
        st = dict(ln.split(':', 1) for ln in f if ':' in ln)
    kb = lambda k: int(st[k].split()[0]) if k in st else 0
    return st['Name'].strip(), kb('VmRSS'), kb('VmHWM')


known, hwm, name = [], {}, {}
peak, peak_t, n, last_scan = 0, 0.0, 0, 0.0
while p.poll() is None:
    now = time.time()
    if now - last_scan >= 0.5:
        known, last_scan = members(), now
    tot = 0
    for pid in known:
        try:
            if session(pid) != sid:  # exited, and its PID taken by another process
                continue
            nm, rss, h = status(pid)
        except (OSError, KeyError, ValueError, IndexError):
            continue
        tot += rss
        name[pid] = nm
        hwm[pid] = max(hwm.get(pid, 0), h)
    if tot > peak:
        peak, peak_t = tot, now - t0
    n += 1
    time.sleep(interval)
rc = p.wait()
wall = time.time() - t0
procs = ' '.join(f'{name[q]}:{hwm[q]}' for q in sorted(hwm, key=lambda q: -hwm[q]))
print(f'{wall:.2f}\t{peak}\t{peak_t:.1f}\t{sum(hwm.values())}\t{n}\t{procs}')
sys.exit(rc)
