#!/usr/bin/env python3
"""Run all MTE measurements under qemu-aarch64 and store raw outputs in results/raw/."""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "results", "raw")
LAB = os.path.join(ROOT, "mte_lab")
QEMU = os.environ.get("QEMU", "qemu-aarch64-static")
QEMU_ARGS = ["-cpu", "max"]   # "max" is the CPU model that implements MTE
os.makedirs(RAW, exist_ok=True)

RUNS = 10            # independent processes = independent LFSR seeds
SEQ_N = 100_000      # IRG outputs per run (E1)
TRIALS = 5_000       # UAF trials per run (E2)
MAXK = 500           # attempt cap per trial (E2)


def mask_for(n):
    """Include mask with n allowed tags: all 16, else tags 1..n (tag 0 excluded)."""
    return 0xFFFF if n == 16 else ((1 << n) - 1) << 1


def run(args):
    subprocess.run([QEMU] + QEMU_ARGS + [LAB] + [str(a) for a in args], check=True)


def preflight():
    """Fail early with a clear message if this QEMU cannot emulate MTE."""
    try:
        ver = subprocess.run([QEMU, "--version"], capture_output=True, text=True).stdout.splitlines()[0]
    except (FileNotFoundError, IndexError):
        sys.exit(f"ERROR: '{QEMU}' not found. Install it: sudo apt-get install qemu-user-static")
    print(f"Using {ver}", flush=True)
    probe = os.path.join(RAW, "_preflight.bin")
    r = subprocess.run([QEMU] + QEMU_ARGS + [LAB, "dump", "fffe", "16", probe],
                       capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit("ERROR: this QEMU does not emulate ARM MTE (" + r.stderr.strip() + ").\n"
                 "MTE in qemu-user needs QEMU >= 6.0 (tested with 8.2.2). Check:\n"
                 "  qemu-aarch64-static --version; which qemu-aarch64-static; echo $QEMU_CPU\n"
                 "Ubuntu 22.04/24.04: sudo apt-get install --reinstall qemu-user-static")
    os.remove(probe)


preflight()


# E1: IRG tag sequences for different allowed-tag counts N
for n in [16, 15, 14, 12, 10, 8, 6, 5, 4, 3, 2]:
    for r in range(RUNS):
        run(["dump", f"{mask_for(n):x}", SEQ_N, os.path.join(RAW, f"seq_N{n}_r{r}.bin")])
    print(f"E1 N={n} done", flush=True)

# E1b: one long sequence to test periodicity (N=15)
run(["dump", f"{mask_for(15):x}", 600_000, os.path.join(RAW, "long_N15.bin")])
print("E1b done", flush=True)

# E2: end-to-end UAF retry with real tag-check faults
for n, policy in [(15, "plain"), (15, "exclprev"), (16, "plain")]:
    for r in range(RUNS):
        run(["retry", f"{mask_for(n):x}", policy, TRIALS, MAXK,
             os.path.join(RAW, f"retry_N{n}_{policy}_r{r}.bin")])
    print(f"E2 N={n} {policy} done", flush=True)
