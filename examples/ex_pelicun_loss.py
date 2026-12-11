# Seismic damage and loss assessment (FEMA P-58) with OpenSees + pelicun + SimCenter DLML
# 1) OpenSees: nonlinear time-history analysis of a 4-storey steel moment-frame office
#    (11 synthetic two-component records at two hazard levels: DBE and MCE)
# 2) simcenter-dlml: read FEMA P-58 component fragilities and consequence data
# 3) pelicun: Monte Carlo damage and repair cost / time / irreparability
# units: t, kN, m, s
import json
import os
import subprocess
import sys
import numpy as np
import pandas as pd
import dlml
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

g = 9.81
nst, h = 4, 3.6
plan = 30.0 * 30.0                       # m2 per floor
area_ft2 = plan * 10.7639
m_floor = [1.0 * plan] * (nst - 1) + [0.8 * plan]   # t
T1_target, Cy, zeta = 0.80, 0.30, 0.05   # Cy includes overstrength of a code-designed SMF
cost_ft2 = 300.0                         # replacement cost (USD 2011 per ft2)
dt, dur = 0.01, 20.0
t = np.arange(0, dur, dt)
levels = {'DBE (PGA 0.35 g)': 0.35, 'MCE (PGA 0.53 g)': 0.525}
nrec = 11
D = 'seismic/building/component/FEMA P-58 2nd Edition'

CMP = """ID,Units,Location,Direction,Theta_0,Blocks,Family,Theta_1,Comment
B.10.35.022,ea,1--4,"1,2",8,8,,,"Post-Northridge welded steel moment connection, beam one side"
B.10.31.011b,ea,1,"1,2",8,8,,,"Steel column base plates"
B.20.22.031,ft2,1--4,"1,2",2325,78,,,"Midrise stick-built curtain wall"
C.10.11.001a,ft,1--4,"1,2",485,5,,,"Gypsum partitions, full height"
C.20.11.001b,ea,1--4,"1,2",2,2,,,"Prefabricated steel stairs"
C.30.32.003b,ft2,all,0,9688,16,,,"Suspended ceiling SDC D"
C.30.34.002,ea,all,0,290,10,,,"Pendant lighting, seismically rated"
D.10.14.011,ea,1,0,2,2,,,"Traction elevator"
D.20.21.023a,ft,all,0,400,2,,,"Potable water piping"
D.30.41.021c,ft,all,0,700,2,,,"HVAC ducting"
D.40.11.033a,ea,all,0,90,2,,,"Fire sprinkler drops"
"""


def record(seed):
    r = np.random.default_rng(seed)
    a = np.zeros_like(t)
    for f in np.linspace(0.3, 10.0, 60):
        a += np.sin(2 * np.pi * f * t + r.uniform(0, 2 * np.pi)) * r.uniform(.5, 1.5) / f ** 0.5
    tp = r.uniform(2.0, 4.0)
    a *= (t / tp) ** 2 * np.exp(2 * (1 - t / tp))
    return a / np.abs(a).max()


def build(k, Vy):
    import openseespy.opensees as ops
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.node(0, 0.0)
    ops.fix(0, 1)
    for i in range(1, nst + 1):
        ops.node(i, 0.0)
        ops.mass(i, m_floor[i - 1])
        if Vy is None:
            ops.uniaxialMaterial('Elastic', i, k[i - 1])
        else:
            ops.uniaxialMaterial('Steel02', i, Vy[i - 1], k[i - 1], 0.03, 18.0, 0.925, 0.15)
        ops.element('zeroLength', i, i - 1, i, '-mat', i, '-dir', 1)
    return ops


# storey stiffness (taller storeys softer above) tuned to T1 = 0.90 s
k = np.array([1.0, 0.9, 0.75, 0.6]) * 1.0e5
ops = build(k, None)
T = 2 * np.pi / np.sqrt(ops.eigen('-fullGenLapack', 1)[0])
k *= (T / T1_target) ** 2
ops = build(k, None)
lam = ops.eigen('-fullGenLapack', 3)
Ts = 2 * np.pi / np.sqrt(np.array(lam))
# storey yield shear from an inverted-triangle (ASCE 7 type) pattern, base shear = Cy W
W = sum(m_floor) * g
wh = np.array(m_floor) * np.arange(1, nst + 1) * h
Fx = Cy * W * wh / wh.sum()
Vy = np.array([Fx[i:].sum() for i in range(nst)])


def tha(acc_g):
    ops = build(k, Vy)
    w1, w3 = 2 * np.pi / Ts[0], 2 * np.pi / Ts[2]
    a0 = zeta * 2 * w1 * w3 / (w1 + w3)
    a1 = zeta * 2 / (w1 + w3)
    ops.rayleigh(a0, 0.0, 0.0, a1)
    ops.timeSeries('Path', 1, '-dt', dt, '-values', *(acc_g * g).tolist())
    ops.pattern('UniformExcitation', 1, 1, '-accel', 1)
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-8, 50)
    ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25)
    ops.analysis('Transient')
    pid = np.zeros(nst)
    pfa = np.zeros(nst + 1)
    pfa[0] = np.abs(acc_g).max()
    for n in range(len(t)):
        if ops.analyze(1, dt) != 0:
            ops.algorithm('ModifiedNewton', '-initial')
            if ops.analyze(1, dt) != 0:
                pid[:] = 0.10
                break
            ops.algorithm('Newton')
        u = [0.0] + [ops.nodeDisp(i, 1) for i in range(1, nst + 1)]
        pid = np.maximum(pid, np.abs(np.diff(u)) / h)
        for i in range(1, nst + 1):
            pfa[i] = max(pfa[i], abs(ops.nodeAccel(i, 1) / g + acc_g[n]))
    return pid, pfa


def write_demands(path, pid1, pfa1, pid2, pfa2):
    cols, units = {}, {}
    for d, pid, pfa in ((1, pid1, pfa1), (2, pid2, pfa2)):
        for f in range(nst + 1):
            cols[f'1-PFA-{f}-{d}'] = pfa[:, f]
            units[f'1-PFA-{f}-{d}'] = 'g'
        for s in range(1, nst + 1):
            cols[f'1-PID-{s}-{d}'] = pid[:, s - 1]
            units[f'1-PID-{s}-{d}'] = 'unitless'
    df = pd.DataFrame(cols)
    with open(path, 'w') as fh:
        fh.write(',' + ','.join(df.columns) + '\n')
        fh.write('Units,' + ','.join(units[c] for c in df.columns) + '\n')
        df.to_csv(fh, header=False)


def config():
    import pelicun
    c = json.load(open(os.path.join(os.path.dirname(pelicun.__file__), 'examples', '001', 'input.json')))
    dl = c['DL']
    dl['Asset'].update({'ComponentAssignmentFile': 'CMP_QNT.csv', 'NumberOfStories': str(nst),
                        'OccupancyType': 'COM1', 'PlanArea': str(round(area_ft2))})
    dl['Damage'].pop('CollapseFragility', None)
    dl['Damage']['IrreparableDamage'] = {'DriftCapacityMedian': '0.015', 'DriftCapacityLogStd': '0.3'}
    dl['Demands'].update({'DemandFilePath': 'demands.csv', 'SampleSize': '2000'})
    dl['Demands']['CollapseLimits'] = {'PID': '0.06'}
    dl['Demands']['Calibration']['PID']['TruncateUpper'] = '0.10'
    rep = dl['Losses']['BldgRepair']
    rep['ReplacementCost']['Median'] = str(round(cost_ft2 * area_ft2 * nst))
    rep['ReplacementTime']['Median'] = str(round(3.0 * area_ft2 * nst / 10))
    return c


# --- 1. simcenter-dlml: the FEMA P-58 data behind the assessment
frag = dlml.get_fragility(D)
meta = dlml.get_metadata(D, 'fragility')
print(f'RESULT DLML datasets available = {len(dlml.list_datasets())}, FEMA P-58 components = {len(frag)}')
for cid in ('B.10.35.022', 'B.20.22.031', 'C.10.11.001a', 'C.30.32.003b'):
    r = frag.loc[cid]
    ls = [f"{r[(f'LS{j}', 'Theta_0')]}" for j in (1, 2, 3) if (f'LS{j}', 'Theta_0') in r.index and pd.notna(r[(f'LS{j}', 'Theta_0')])]
    print(f'RESULT DLML {cid}: {meta[cid]["Description"][:60]} | demand {r[("Demand", "Type")]} | medians {", ".join(ls)}')

# --- 2. OpenSees analyses
print(f'RESULT periods T1, T2, T3 (s) = {Ts[0]:.3f}, {Ts[1]:.3f}, {Ts[2]:.3f}')
print(f'RESULT storey yield shears (kN) = {", ".join(f"{v:.0f}" for v in Vy)}  (Cy = {Cy})')
recs = [(record(s), record(s + 100)) for s in range(nrec)]
summary = {}
os.makedirs('pelicun_run', exist_ok=True)
open('pelicun_run/CMP_QNT.csv', 'w').write(CMP)
json.dump(config(), open('pelicun_run/config.json', 'w'), indent=1)
repl = float(config()['DL']['Losses']['BldgRepair']['ReplacementCost']['Median'])
for name, pga in levels.items():
    res1 = [tha(a1 * pga) for a1, _ in recs]
    res2 = [tha(a2 * pga) for _, a2 in recs]
    pid1, pfa1 = np.array([r[0] for r in res1]), np.array([r[1] for r in res1])
    pid2, pfa2 = np.array([r[0] for r in res2]), np.array([r[1] for r in res2])
    print(f'RESULT {name}: median max drift = {np.median(np.maximum(pid1, pid2).max(axis=1)) * 100:.2f}%, '
          f'median roof PFA = {np.median(np.maximum(pfa1, pfa2)[:, -1]):.2f} g')
    write_demands('pelicun_run/demands.csv', pid1, pfa1, pid2, pfa2)
    out = f'pelicun_run/out_{"DBE" if pga < 0.4 else "MCE"}'
    # --- 3. pelicun damage and loss
    r = subprocess.run([sys.executable, '-m', 'pelicun.tools.DL_calculation', '--filenameDL', 'config.json',
                        '--demandFile', 'demands.csv', '--dirnameOutput', os.path.basename(out)],
                       cwd='pelicun_run', capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-800:], r.stderr[-1500:])
        raise SystemExit('pelicun failed')
    s = pd.read_csv(f'{out}/DL_summary.csv', index_col=0)
    grp = pd.read_csv(f'{out}/DV_repair_grp_stats.csv', index_col=0)
    cost = pd.to_numeric(s['repair_cost-'], errors='coerce')
    tpar = pd.to_numeric(s['repair_time-parallel'], errors='coerce')
    summary[name] = cost.values
    print(f'RESULT {name}: mean repair cost = ${cost.mean() / 1e6:.2f}M, median = ${cost.median() / 1e6:.2f}M, '
          f'90th percentile = ${cost.quantile(.9) / 1e6:.2f}M')
    print(f'RESULT {name}: mean loss ratio = {cost.mean() / repl * 100:.1f}% of replacement cost (${repl / 1e6:.1f}M)')
    print(f'RESULT {name}: median repair time (parallel) = {tpar.median():.0f} worker-days')
    print(f'RESULT {name}: P(irreparable) = {pd.to_numeric(s["irreparable"], errors="coerce").mean() * 100:.1f}%, P(collapse) = {pd.to_numeric(s["collapse"], errors="coerce").mean() * 100:.1f}%')
    cc = pd.to_numeric(grp.loc['mean', [c for c in grp.columns if c.startswith('Cost-')]], errors='coerce').sort_values(ascending=False)
    top = ', '.join(f'{c.split("-")[1]} {v / cost.mean() * 100:.0f}%' for c, v in cc.head(4).items())
    print(f'RESULT {name}: largest contributors to mean cost = {top}')

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for name, v in summary.items():
    v = np.sort(v) / 1e6
    ax[0].plot(v, np.arange(1, len(v) + 1) / len(v), lw=2, label=name)
ax[0].axvline(repl / 1e6, color='k', ls='--', lw=1, label='replacement cost')
ax[0].set_xscale('log')
ax[0].set_xlabel('repair cost (million USD 2011)')
ax[0].set_ylabel('cumulative probability')
ax[0].set_title('Repair cost distribution (pelicun)')
ax[0].legend(fontsize=8)
grp = pd.read_csv('pelicun_run/out_DBE/DV_repair_grp_stats.csv', index_col=0)
cc = pd.to_numeric(grp.loc['mean', [c for c in grp.columns if c.startswith('Cost-')]], errors='coerce').sort_values(ascending=False).head(8)
ax[1].barh([c.split('-')[1] for c in cc.index][::-1], cc.values[::-1] / 1e3, color='teal')
ax[1].set_xlabel('mean repair cost at DBE (thousand USD)')
ax[1].set_title('Contribution by component')
plt.tight_layout()
plt.savefig('figs/ex_pelicun_loss.png', dpi=200)
