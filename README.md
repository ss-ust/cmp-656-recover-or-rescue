# Recover or Expose? Modeling the Security Impact of Repeated Attempts on ARM MTE

CMP656 term project — Süleyman Sertaç Üst, Yasin Arslan (Hacettepe University).

Measures the tags produced by the ARM MTE `IRG` instruction under QEMU user-mode
emulation, runs an end-to-end retry experiment with real tag-check faults, and
compares both with an exact model of the Arm tag-generation pseudocode.

## Requirements

Linux (Ubuntu 22.04/24.04 or WSL2 on Windows). macOS has no `qemu-user`; use a
Linux VM or Docker (`docker run -it -v $PWD:/w -w /w ubuntu:24.04`).

```bash
sudo apt-get update
sudo apt-get install -y gcc-aarch64-linux-gnu qemu-user-static python3-numpy python3-matplotlib make
# optional, to build the report:
sudo apt-get install -y texlive-latex-extra texlive-publishers
```

Tested with QEMU 8.2.2 and GCC 13.3 (Ubuntu 24.04). QEMU >= 6.0 is required for MTE in user mode;
the scripts run it with `-cpu max`. To use a different QEMU binary: `make QEMU=/path/to/qemu-aarch64`.

## Run

```bash
make            # build + run experiments (~15 s) + analysis + LaTeX tables
make report     # optional: report/report.pdf
```

Step by step:

| Command | What it does | Output |
|---|---|---|
| `make build` | cross-compiles `src/mte_lab.c` | `mte_lab` |
| `make run` | E1 (tag sequences) and E2 (retries) under `qemu-aarch64-static` | `results/raw/*.bin` |
| `make analyze` | statistics, exact model, figures | `results/results.json`, `figs/` |
| `make tables` | LaTeX tables/macros from `results.json` | `report/*.tex` |

Quick manual check (N=15, Linux default mask `0xfffe`):

```bash
qemu-aarch64-static -cpu max ./mte_lab dump fffe 100000 /tmp/t.bin
python3 -c "import numpy as n; d=n.fromfile('/tmp/t.bin',n.uint8); print((d[1:]==d[:-1]).mean())"
# ≈ 0.125, not 1/15 ≈ 0.067
```

`mte_lab` modes:
- `dump <include_mask_hex> <n> <outfile>` — write `n` IRG tags (one byte each).
- `retry <include_mask_hex> <plain|exclprev> <trials> <max_attempts> <outfile>` —
  per trial, the attempt number of the first undetected stale access (uint16, 0 = none).

## Expected results

QEMU seeds the generator randomly per process, so a new run gives slightly
different numbers; they should agree with `results/results.json` (the run used in
the report) within sampling noise. Key values: P(same tag) = 0.125 for N=15;
period 65,535; cumulative bypass at k=1 ≈ 0.125 (plain) vs 0 (exclude-previous).

## Why 0.125?

QEMU implements the Arm pseudocode (`refs/mte_helper_v8.2.2.c`,
`choose_nonexcluded_tag`): a 16-bit LFSR gives an offset 0–15 and the new tag is
the previous tag advanced by that many allowed tags. With 15 allowed tags,
offsets 0 and 15 both return the previous tag: P ≈ (⌊15/N⌋+1)/16.
Linux sets `GCR_EL1.RRND=1` (`refs/linux_mte_v6.12.c`); QEMU still uses the
deterministic algorithm in that case. Real hardware is not measured here.

## Layout

```
src/      mte_lab.c, run_experiments.py, analyze.py, make_tables.py
results/  results.json (data behind the report)
figs/     figures (PDF + PNG)
report/   report.tex (IEEEtran)
refs/     QEMU 8.2.2 and Linux 6.12 source excerpts used in the analysis (GPL)
```
