"""Generate LaTeX tables and number macros for the report from results/results.json."""
import json, os
R = json.load(open(os.path.join(os.path.dirname(__file__), '..', 'results', 'results.json')))
OUT = os.path.join(os.path.dirname(__file__), '..', 'report')
os.makedirs(OUT, exist_ok=True)

f3 = lambda x: f"{x:.3f}"
f4 = lambda x: f"{x:.4f}"

# ---- Table I: E1 ----
rows = []
for r in R['e1']:
    rows.append(f"{r['N']} & {f4(r['measured'])} & [{f4(r['ci_lo'])}, {f4(r['ci_hi'])}] & "
                f"{f4(r['predicted'])} & {f4(r['naive'])} & {r['measured']/r['naive']:.2f} \\\\")
open(os.path.join(OUT, 'tab_e1.tex'), 'w').write("\n".join(rows) + "\n")

# ---- Table II: E2 cumulative ----
KS = [1, 2, 3, 5, 10, 20, 50, 100]
e2 = R['e2']
def row(k):
    out = [str(k)]
    for key in ['N15_plain', 'N15_exclprev', 'N16_plain']:
        t = {x['k']: x for x in e2[key]['table']}[k]
        out += [f3(t['measured']), f3(t['model'])]
    out.append(f3({x['k']: x for x in e2['N15_plain']['table']}[k]['uniform']))
    return " & ".join(out) + " \\\\"
open(os.path.join(OUT, 'tab_e2.tex'), 'w').write("\n".join(row(k) for k in KS) + "\n")

# ---- macros ----
e1 = {r['N']: r for r in R['e1']}
p = e2['N15_plain']; x = e2['N15_exclprev']; s = e2['N16_plain']
tab = lambda d, k: {t['k']: t for t in d['table']}[k]
M = {
    'PsameFifteen': f4(e1[15]['measured']),
    'PsameFifteenLo': f4(e1[15]['ci_lo']),
    'PsameFifteenHi': f4(e1[15]['ci_hi']),
    'RatioFifteen': f"{e1[15]['measured']/e1[15]['naive']:.2f}",
    'EOneSamples': f"{e1[15]['samples']:,}".replace(',', '{,}'),
    'Period': f"{R['period']['sequence_period']:,}".replace(',', '{,}'),
    'OffZero': f4(R['offset_distribution_N15'][0]),
    'OffMin': f4(min(R['offset_distribution_N15'][1:])),
    'OffMax': f4(max(R['offset_distribution_N15'][1:])),
    'ETwoTrials': f"{p['trials']:,}".replace(',', '{,}'),
    'PlainKOne': f4(tab(p, 1)['measured']),
    'PlainKOneModel': f4(tab(p, 1)['model']),
    'PlainKTen': f3(tab(p, 10)['measured']),
    'PlainMean': f"{p['mean_attempts']:.2f}",
    'ExclKTwo': f4(tab(x, 2)['measured']),
    'ExclKTen': f3(tab(x, 10)['measured']),
    'ExclMean': f"{x['mean_attempts']:.2f}",
    'SixteenKOne': f4(tab(s, 1)['measured']),
    'SixteenMean': f"{s['mean_attempts']:.2f}",
    'PlainHazTwoToThirty': f"{min(h['measured'] for h in p['hazard'][1:]):.3f}--{max(h['measured'] for h in p['hazard'][1:]):.3f}",
    'ExclHazTwoToThirty': f"{min(h['measured'] for h in x['hazard'][1:]):.3f}--{max(h['measured'] for h in x['hazard'][1:]):.3f}",
}
b = R['budgets']
for th, name in [('0.1', 'Ten'), ('0.25', 'TwentyFive'), ('0.5', 'Fifty')]:
    M[f'BudPlain{name}'] = str(b['N15_plain'][th]['measured'])
    M[f'BudPlainModel{name}'] = str(b['N15_plain'][th]['model'])
    M[f'BudUnif{name}'] = str(b['N15_plain'][th]['uniform'])
    M[f'BudExcl{name}'] = str(b['N15_exclprev'][th]['measured'])

# sanity: model inside per-run range for every tabulated k
for key in ['N15_plain', 'N15_exclprev', 'N16_plain']:
    for t in e2[key]['table']:
        assert t['run_min'] <= t['model'] <= t['run_max'], (key, t['k'])

open(os.path.join(OUT, 'numbers.tex'), 'w').write(
    "\n".join(f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in M.items()) + "\n")
print("\n".join(f"{k} = {v}" for k, v in M.items()))
