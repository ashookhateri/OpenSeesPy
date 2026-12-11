# Seismic fragility curve: incremental dynamic analysis (IDA) of an elastic-plastic SDOF
# 12 synthetic records, PGA scaled 0.05 - 1.5 g; damage state = ductility demand > 4
# lognormal fragility fitted from the IM at which each record reaches the damage state
# units: t, kN, m, s
import openseespy.opensees as ops
import numpy as np
from math import erf, sqrt, log
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

g = 9.81
m, T, zeta = 100.0, 0.5, 0.05
k = m * (2 * np.pi / T) ** 2
Fy = 0.25 * m * g                 # yield strength = 25% of weight
uy = Fy / k
dt, dur = 0.01, 15.0
t = np.arange(0, dur, dt)


def record(seed):
    r = np.random.default_rng(seed)
    a = np.zeros_like(t)
    for f in np.linspace(0.4, 10.0, 50):
        a += np.sin(2 * np.pi * f * t + r.uniform(0, 2 * np.pi)) * r.uniform(.5, 1.5) / f ** 0.5
    tp = r.uniform(1.5, 3.0)
    a *= (t / tp) ** 2 * np.exp(2 * (1 - t / tp))
    return a / np.abs(a).max()            # unit PGA (in g after scaling)


def ductility(acc_g, pga):
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.mass(2, m)
    ops.uniaxialMaterial('Steel01', 1, Fy, k, 0.02)
    ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)
    w = 2 * np.pi / T
    ops.rayleigh(2 * zeta * w, 0.0, 0.0, 0.0)
    ops.timeSeries('Path', 1, '-dt', dt, '-values', *(acc_g * pga * g).tolist())
    ops.pattern('UniformExcitation', 1, 1, '-accel', 1)
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-8, 30)
    ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25)
    ops.analysis('Transient')
    umax = 0.0
    for _ in range(len(t)):
        if ops.analyze(1, dt) != 0:
            return 99.0
        umax = max(umax, abs(ops.nodeDisp(2, 1)))
    return umax / uy


pgas = np.array([0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5])
recs = [record(s) for s in range(12)]
mu = np.array([[ductility(a, p) for p in pgas] for a in recs])
cap = []
for row in mu:
    i = np.argmax(row > 4.0)
    if row[i] <= 4.0:
        cap.append(pgas[-1])
        continue
    p0, p1, m0, m1 = pgas[i - 1], pgas[i], row[i - 1], row[i]
    cap.append(p0 + (4.0 - m0) * (p1 - p0) / (m1 - m0))   # interpolate the crossing
cap = np.array(cap)
theta = np.exp(np.mean(np.log(cap)))
beta = np.std(np.log(cap), ddof=1)
print(f'RESULT analyses run = {mu.size}')
print(f'RESULT yield displacement (mm) = {uy * 1000:.1f}')
print(f'RESULT median PGA capacity for ductility 4 (g) = {theta:.3f}')
print(f'RESULT lognormal dispersion beta = {beta:.3f}')
for p in (0.2, 0.35, 0.5):
    print(f'RESULT P(ductility > 4 | PGA = {p} g) = {0.5 * (1 + erf(log(p / theta) / (beta * sqrt(2)))):.3f}')

fig, ax = plt.subplots(1, 2, figsize=(9, 4))
for row in mu:
    ax[0].plot(np.minimum(row, 15), pgas, '-o', ms=2, lw=.7)
ax[0].axvline(4, color='k', ls='--')
ax[0].set_xlabel('ductility demand')
ax[0].set_ylabel('PGA (g)')
ax[0].set_title('IDA curves')
x = np.linspace(0.01, 1.5, 200)
ax[1].plot(x, [0.5 * (1 + erf(log(v / theta) / (beta * sqrt(2)))) for v in x], 'r', lw=2, label='lognormal fit')
ax[1].plot(np.sort(cap), (np.arange(len(cap)) + 0.5) / len(cap), 'ko', label='records')
ax[1].set_xlabel('PGA (g)')
ax[1].set_ylabel('P(ductility > 4)')
ax[1].set_title('Fragility curve')
ax[1].legend()
plt.tight_layout()
plt.savefig('figs/ex_fragility.png', dpi=200)
