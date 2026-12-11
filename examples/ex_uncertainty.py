# Uncertainty: Monte Carlo simulation of a cantilever column top drift
# random E, random lateral load; probability that drift exceeds a limit
# units: kN, m
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

rng = np.random.default_rng(2026)
N = 500
H = 4.0                 # column height (m)
A, I = 0.02, 2.0e-4     # m2, m4
E_mean, E_cov = 200.0e6, 0.08
P_mean, P_cov = 60.0, 0.25
limit = H / 150         # allowable drift (m)


def top_disp(E, P):
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, 0.0, H)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf('Linear', 1)
    ops.element('elasticBeamColumn', 1, 1, 2, A, E, I, 1)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(2, P, 0.0, 0.0)
    ops.system('BandGeneral')
    ops.numberer('Plain')
    ops.constraints('Plain')
    ops.integrator('LoadControl', 1.0)
    ops.algorithm('Linear')
    ops.analysis('Static')
    ops.analyze(1)
    return ops.nodeDisp(2, 1)


# lognormal samples
def lognormal(mean, cov, n):
    s = np.sqrt(np.log(1 + cov ** 2))
    return rng.lognormal(np.log(mean) - s ** 2 / 2, s, n)


Es = lognormal(E_mean, E_cov, N)
Ps = lognormal(P_mean, P_cov, N)
d = np.array([top_disp(e, p) for e, p in zip(Es, Ps)])

pf = np.mean(d > limit)
print(f'RESULT samples = {N}')
print(f'RESULT mean drift (mm) = {d.mean() * 1000:.2f}')
print(f'RESULT std drift (mm) = {d.std() * 1000:.2f}')
print(f'RESULT drift limit H/150 (mm) = {limit * 1000:.2f}')
print(f'RESULT probability of exceedance = {pf:.3f}')
print(f'RESULT deterministic drift PH^3/3EI (mm) = {P_mean * H**3 / (3 * E_mean * I) * 1000:.2f}')

plt.figure(figsize=(7, 4))
plt.hist(d * 1000, bins=30, color='#2b6cb0', alpha=.8)
plt.axvline(limit * 1000, c='r', ls='--', label='limit H/150')
plt.xlabel('top drift (mm)')
plt.ylabel('count')
plt.title('Monte Carlo: distribution of top drift')
plt.legend()
plt.tight_layout()
plt.savefig('figs/ex_uncertainty.png', dpi=200)
