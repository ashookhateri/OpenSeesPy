# Machine learning surrogate: OpenSees generates training data, a regression model learns it
# portal frame drift as a function of storey height, column I, beam I and lateral load
# the surrogate then predicts new designs thousands of times faster
# units: kN, m
import time
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

E, L = 2.0e8, 6.0
rng = np.random.default_rng(11)


def drift(H, Ic, Ib, P):
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.node(1, 0.0, 0.0)
    ops.node(2, L, 0.0)
    ops.node(3, 0.0, H)
    ops.node(4, L, H)
    ops.fix(1, 1, 1, 1)
    ops.fix(2, 1, 1, 1)
    ops.geomTransf('Linear', 1)
    ops.element('elasticBeamColumn', 1, 1, 3, 0.02, E, Ic, 1)
    ops.element('elasticBeamColumn', 2, 2, 4, 0.02, E, Ic, 1)
    ops.element('elasticBeamColumn', 3, 3, 4, 0.02, E, Ib, 1)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(3, P, 0.0, 0.0)
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('BandGeneral')
    ops.algorithm('Linear')
    ops.integrator('LoadControl', 1.0)
    ops.analysis('Static')
    ops.analyze(1)
    return ops.nodeDisp(3, 1) / H


def sample(n):
    H = rng.uniform(3.0, 5.0, n)
    Ic = rng.uniform(5e-5, 5e-4, n)
    Ib = rng.uniform(5e-5, 8e-4, n)
    P = rng.uniform(20, 200, n)
    return np.column_stack([H, Ic, Ib, P])


def features(X):
    lx = np.log(X)
    cols = [np.ones(len(X))] + [lx[:, i] for i in range(4)]
    cols += [lx[:, i] * lx[:, j] for i in range(4) for j in range(i, 4)]
    return np.column_stack(cols)


Xtr, Xte = sample(300), sample(100)
t0 = time.perf_counter()
ytr = np.array([drift(*x) for x in Xtr])
t_fem = (time.perf_counter() - t0) / len(Xtr)
yte = np.array([drift(*x) for x in Xte])
coef = np.linalg.lstsq(features(Xtr), np.log(ytr), rcond=None)[0]   # train
t0 = time.perf_counter()
pred = np.exp(features(Xte) @ coef)                                 # predict
t_ml = (time.perf_counter() - t0) / len(Xte)
r2 = 1 - np.sum((yte - pred) ** 2) / np.sum((yte - yte.mean()) ** 2)
err = np.abs(pred / yte - 1)
print(f'RESULT training samples (OpenSees runs) = {len(Xtr)}, test samples = {len(Xte)}')
print(f'RESULT surrogate R2 on test set = {r2:.4f}')
print(f'RESULT mean / max relative error (%) = {err.mean() * 100:.2f} / {err.max() * 100:.2f}')
print(f'RESULT time per prediction OpenSees / surrogate (ms) = {t_fem * 1000:.2f} / {t_ml * 1000:.4f}')
print(f'RESULT speed-up = {t_fem / max(t_ml, 1e-9):.0f}x')

plt.figure(figsize=(5, 5))
plt.loglog(yte * 100, pred * 100, 'o', ms=4, alpha=.7)
lim = [yte.min() * 80, yte.max() * 120]
plt.plot(lim, lim, 'k--')
plt.xlabel('OpenSees drift (%)')
plt.ylabel('surrogate drift (%)')
plt.title(f'ML surrogate, R2 = {r2:.3f}')
plt.tight_layout()
plt.savefig('figs/ex_ml_surrogate.png', dpi=200)
