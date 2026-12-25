#!/usr/bin/env python3
"""Analyse MTE measurements: tag-sequence statistics (E1), periodicity (E1b),
end-to-end UAF retry experiment (E2), exact models, and figures for the report."""
import glob
import json
import math
import os
import struct

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "results", "raw")
OUT = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figs")
os.makedirs(FIG, exist_ok=True)

NS = [16, 15, 14, 12, 10, 8, 6, 5, 4, 3, 2]
KMAX = 500

# ---------------------------------------------------------------- helpers
def mask_for(n):
    return 0xFFFF if n == 16 else ((1 << n) - 1) << 1

def allowed(n):
    m = mask_for(n)
    return [t for t in range(16) if m >> t & 1]

def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"),) * 2
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h

# Offset distribution of Arm's RandomTag(): 4 consecutive bits of a maximal
# 16-bit LFSR. Over one period every non-zero nibble appears 4096 times, zero 4095.
P_OFF = np.array([4095] + [4096] * 15, dtype=float) / 65535.0

def choose_nonexcluded_tag(tag, offset, exclude):
    """Exact port of QEMU target/arm/tcg/mte_helper.c (Arm pseudocode)."""
    if exclude == 0xFFFF:
        return 0
    if offset == 0:
        while exclude & (1 << tag):
            tag = (tag + 1) & 15
    else:
        while offset > 0:
            tag = (tag + 1) & 15
            while exclude & (1 << tag):
                tag = (tag + 1) & 15
            offset -= 1
    return tag

def predicted_psame(n):
    """P(next IRG tag == previous) under the Arm pseudocode, previous tag allowed."""
    ex = 0xFFFF & ~mask_for(n)
    s = allowed(n)[0]
    return float(sum(P_OFF[o] for o in range(16) if choose_nonexcluded_tag(s, o, ex) == s))

def markov_first_hit(n, exclprev, kmax=KMAX):
    """Exact distribution of the attempt at which the reallocated tag first equals T0.
    State = previous IRG output (the 'start' tag); attempt 1 starts from T0."""
    base_ex = 0xFFFF & ~mask_for(n)
    tags = allowed(n)
    out = np.zeros(kmax + 1)
    for t0 in tags:                       # average over T0 (uniform)
        dist = {t0: 1.0}                  # distribution of start state, not yet hit
        for i in range(1, kmax + 1):
            nd = {}
            for s, ps in dist.items():
                ex = base_ex | ((1 << s) if exclprev else 0)
                for o in range(16):
                    nt = choose_nonexcluded_tag(s, o, ex)
                    pr = ps * P_OFF[o]
                    if nt == t0:
                        out[i] += pr / len(tags)
                    else:
                        nd[nt] = nd.get(nt, 0.0) + pr
            dist = nd
    return out  # out[i] = P(first hit at attempt i)

def uniform_first_hit(n, exclprev, kmax=KMAX):
    out = np.zeros(kmax + 1)
    surv = 1.0
    for i in range(1, kmax + 1):
        p = 0.0 if (exclprev and i == 1) else (1.0 / (n - 1) if exclprev else 1.0 / n)
        out[i] = surv * p
        surv *= 1 - p
    return out

# ---------------------------------------------------------------- E1
e1 = []
for n in NS:
    runs = []
    pooled_same = pooled_tot = 0
    counts = np.zeros(16)
    for f in sorted(glob.glob(os.path.join(RAW, f"seq_N{n}_r*.bin"))):
        d = np.frombuffer(open(f, "rb").read(), dtype=np.uint8)
        same = int(np.sum(d[1:] == d[:-1]))
        runs.append(same / (len(d) - 1))
        pooled_same += same
        pooled_tot += len(d) - 1
        counts += np.bincount(d, minlength=16)
    seen = [t for t in range(16) if counts[t] > 0]
    marg = counts[seen] / counts.sum()
    lo, hi = wilson(pooled_same, pooled_tot)
    e1.append(dict(N=n, runs=len(runs), samples=pooled_tot, measured=pooled_same / pooled_tot,
                   ci_lo=lo, ci_hi=hi, run_min=min(runs), run_max=max(runs),
                   predicted=predicted_psame(n), naive=1 / n, distinct_tags=len(seen),
                   marginal_min=float(marg.min()), marginal_max=float(marg.max())))

# offset (ring-distance) distribution for N=15, pooled
tags15 = allowed(15)
pos = {t: i for i, t in enumerate(tags15)}
dist_counts = np.zeros(15)
for f in glob.glob(os.path.join(RAW, "seq_N15_r*.bin")):
    d = np.frombuffer(open(f, "rb").read(), dtype=np.uint8)
    a = np.array([pos[x] for x in d])
    np.add.at(dist_counts, (a[1:] - a[:-1]) % 15, 1)
dist_frac = (dist_counts / dist_counts.sum()).tolist()

# ---------------------------------------------------------------- E1b periodicity
d = np.frombuffer(open(os.path.join(RAW, "long_N15.bin"), "rb").read(), dtype=np.uint8)
L = 4000
period = None
for p in range(1, len(d) - L):
    if d[p] == d[0] and np.array_equal(d[p:p + L], d[:L]):
        period = p
        break
period_verified = bool(period and np.array_equal(d[period:], d[:len(d) - period]))

# ---------------------------------------------------------------- E2
def load_attempts(n, policy):
    arr = []
    per_run = []
    for f in sorted(glob.glob(os.path.join(RAW, f"retry_N{n}_{policy}_r*.bin"))):
        b = open(f, "rb").read()
        a = np.array(struct.unpack("<%dH" % (len(b) // 2), b))
        arr.append(a)
        per_run.append(a)
    return np.concatenate(arr), per_run

KS = [1, 2, 3, 5, 10, 20, 30, 50, 100]
e2 = {}
for n, pol in [(15, "plain"), (15, "exclprev"), (16, "plain")]:
    a, per_run = load_attempts(n, pol)
    T = len(a)
    model = markov_first_hit(n, pol == "exclprev")
    uni = uniform_first_hit(n, pol == "exclprev")
    cm, cu = np.cumsum(model), np.cumsum(uni)
    rows = []
    for k in KS:
        hits = int(np.sum((a >= 1) & (a <= k)))
        lo, hi = wilson(hits, T)
        rr = [float(np.mean((r >= 1) & (r <= k))) for r in per_run]
        rows.append(dict(k=k, measured=hits / T, ci_lo=lo, ci_hi=hi, run_min=min(rr), run_max=max(rr),
                         model=float(cm[k]), uniform=float(cu[k])))
    # hazard: P(bypass at attempt i | no bypass before)
    haz = []
    for i in range(1, 31):
        at_risk = int(np.sum((a == 0) | (a >= i)))
        ev = int(np.sum(a == i))
        lo, hi = wilson(ev, at_risk)
        haz.append(dict(i=i, at_risk=at_risk, events=ev, measured=ev / at_risk, ci_lo=lo, ci_hi=hi,
                        model=float(model[i] / (1 - cm[i - 1])), uniform=float(uni[i] / (1 - cu[i - 1]))))
    full_k = np.arange(1, 101)
    e2[f"N{n}_{pol}"] = dict(trials=T, no_bypass_within_cap=int(np.sum(a == 0)), cap=KMAX,
                             mean_attempts=float(a[a > 0].mean()),
                             model_mean=float(np.sum(np.arange(KMAX + 1) * model) / np.sum(model)),
                             table=rows, hazard=haz,
                             curve_measured=[float(np.mean((a >= 1) & (a <= k))) for k in full_k],
                             curve_model=[float(cm[k]) for k in full_k],
                             curve_uniform=[float(cu[k]) for k in full_k])

# smallest budget k keeping cumulative bypass below thresholds (N=15)
def budget(curve, thr):
    for k, v in enumerate(curve, start=1):
        if v > thr:
            return k - 1
    return len(curve)
budgets = {}
for key in ["N15_plain", "N15_exclprev"]:
    budgets[key] = {str(t): dict(model=budget(e2[key]["curve_model"], t),
                                 uniform=budget(e2[key]["curve_uniform"], t),
                                 measured=budget(e2[key]["curve_measured"], t))
                    for t in [0.10, 0.25, 0.50]}

results = dict(e1=e1, offset_distribution_N15=dist_frac, period=dict(sequence_period=period,
               verified_over_full_sequence=period_verified, lfsr_period=65535), e2=e2, budgets=budgets)
json.dump(results, open(os.path.join(OUT, "results.json"), "w"), indent=1)

# ---------------------------------------------------------------- figures
BLUE, ORANGE, AQUA, GRAY, INK, INK2 = "#257de0", "#f47230", "#00b894", "#7a7a7a", "#1f1f1f", "#5c5c5c"
plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman", "DejaVu Serif"],
                     "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.edgecolor": "#9a9a9a", "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "grid.color": "#e6e6e6", "grid.linewidth": 0.5, "legend.frameon": False,
                     "legend.fontsize": 7, "pdf.fonttype": 42})
W = 3.45

# Fig 1: P(same tag) vs N
fig, ax = plt.subplots(figsize=(W, 2.3))
ns = [r["N"] for r in e1][::-1]
pred = [r["predicted"] for r in e1][::-1]
meas = [r["measured"] for r in e1][::-1]
naive = [1 / n for n in ns]
xs = np.arange(2, 17)
ax.plot(xs, 1 / xs, ls="--", lw=1.2, color=GRAY, label="Naive model 1/N")
nall = list(range(2, 17))
ax.plot(nall, [predicted_psame(n) for n in nall], ls="-", lw=1.4, color=ORANGE, label="Arm pseudocode (exact)", zorder=2)
ax.errorbar(ns, meas, yerr=[[m - r["ci_lo"] for m, r in zip(meas, e1[::-1])],
                            [r["ci_hi"] - m for m, r in zip(meas, e1[::-1])]],
            fmt="o", ms=4, mfc=BLUE, mec="white", mew=0.8, ecolor=BLUE, elinewidth=1, color=BLUE,
            label="Measured (QEMU, 10 runs)", zorder=3)
ax.set_xlabel("Number of allowed tags N")
ax.set_ylabel("P(next IRG tag = previous)")
ax.set_xticks([2, 3, 4, 5, 6, 8, 10, 12, 14, 16])
ax.set_ylim(0, 0.55)
ax.grid(axis="y")
ax.legend(loc="upper right")
fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(FIG, "fig1_psame.pdf")); fig.savefig(os.path.join(FIG, "fig1_psame.png"), dpi=200)
plt.close(fig)

# Fig 2: cumulative bypass probability vs attempts (N=15)
fig, ax = plt.subplots(figsize=(W, 2.5))
k = np.arange(1, 101)
P, X = e2["N15_plain"], e2["N15_exclprev"]
ax.plot(k, P["curve_uniform"], ls="--", lw=1.2, color=GRAY, label="Uniform i.i.d. model (1/15)")
ax.plot(k, P["curve_model"], lw=1.4, color=BLUE, label="Plain IRG: exact model")
ax.plot(k, X["curve_model"], lw=1.4, color=ORANGE, label="Exclude-previous: exact model")
sel = [0, 1, 2, 4, 9, 19, 29, 49, 99]
ax.plot(k[sel], np.array(P["curve_measured"])[sel], "o", ms=4, mfc=BLUE, mec="white", mew=0.8, label="Plain IRG: measured")
ax.plot(k[sel], np.array(X["curve_measured"])[sel], "s", ms=4, mfc=ORANGE, mec="white", mew=0.8, label="Exclude-previous: measured")
ax.set_xscale("log")
ax.set_xlabel("Recovery attempts permitted (fault budget k)")
ax.set_ylabel("P(undetected access within k)")
ax.set_xticks([1, 2, 5, 10, 20, 50, 100]); ax.set_xticklabels(["1", "2", "5", "10", "20", "50", "100"])
ax.set_ylim(0, 1.02)
ax.grid(axis="y")
ax.legend(loc="upper left")
fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(FIG, "fig2_cumulative.pdf")); fig.savefig(os.path.join(FIG, "fig2_cumulative.png"), dpi=200)
plt.close(fig)

# Fig 3: per-attempt hazard (N=15)
fig, ax = plt.subplots(figsize=(W, 2.3))
I = np.arange(1, 13)
for key, col, mk, lab in [("N15_plain", BLUE, "o", "Plain IRG"), ("N15_exclprev", ORANGE, "s", "Exclude-previous")]:
    hz = e2[key]["hazard"][:12]
    m = np.array([h["measured"] for h in hz]); lo = np.array([h["ci_lo"] for h in hz]); hi = np.array([h["ci_hi"] for h in hz])
    ax.step(I, [h["model"] for h in hz], where="mid", lw=1.3, color=col)
    off = -0.12 if key == "N15_plain" else 0.12
    ax.errorbar(I + off, m, yerr=[m - lo, hi - m], fmt=mk, ms=3.5, mfc=col, mec="white", mew=0.7, ecolor=col,
                elinewidth=0.9, label=f"{lab} (measured; line = exact model)")
ax.axhline(1 / 15, ls="--", lw=1.2, color=GRAY, label="Uniform i.i.d. (1/15)")
ax.set_xlabel("Attempt number i")
ax.set_ylabel("P(bypass at i | none before)")
ax.set_xticks(I)
ax.set_ylim(0, 0.16)
ax.grid(axis="y")
ax.legend(loc="upper right")
fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(FIG, "fig3_hazard.pdf")); fig.savefig(os.path.join(FIG, "fig3_hazard.png"), dpi=200)
plt.close(fig)

print(json.dumps({"e1": [(r["N"], round(r["measured"], 4), round(r["predicted"], 4), round(r["naive"], 4)) for r in e1],
                  "period": results["period"],
                  "offsets15": [round(x, 4) for x in dist_frac]}, indent=0))
for key in e2:
    print(key, "trials", e2[key]["trials"], "nobypass", e2[key]["no_bypass_within_cap"], "mean", round(e2[key]["mean_attempts"], 2), "model_mean", round(e2[key]["model_mean"], 2))
    for r in e2[key]["table"]:
        print("  k=%3d meas %.4f [%.4f,%.4f] model %.4f uniform %.4f" % (r["k"], r["measured"], r["ci_lo"], r["ci_hi"], r["model"], r["uniform"]))
    print("  hazard 1-4:", [(h["i"], round(h["measured"], 4), round(h["model"], 4)) for h in e2[key]["hazard"][:4]])
print("budgets", json.dumps(budgets))
