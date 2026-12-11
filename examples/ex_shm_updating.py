# Structural health monitoring / digital twin: finding damage by model updating
# "measured" frequencies come from the real building (storey 2 lost 30% stiffness, +0.5% noise);
# the OpenSees model updates its storey stiffness factors (Gauss-Newton) until frequencies match
# units: t, kN, m, s
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

n = 4
m = 200.0
k0 = 2.5e5


def freqs(factors):
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.node(0, 0.0)
    ops.fix(0, 1)
    for i in range(1, n + 1):
        ops.node(i, 0.0)
        ops.mass(i, m)
        ops.uniaxialMaterial('Elastic', i, k0 * factors[i - 1])
        ops.element('zeroLength', i, i - 1, i, '-mat', i, '-dir', 1)
    lam = ops.eigen('-fullGenLapack', n)
    return np.sqrt(np.array(lam)) / (2 * np.pi)


true = np.array([1.0, 0.7, 1.0, 1.0])
rng = np.random.default_rng(3)
f_meas = freqs(true) * (1 + rng.normal(0, 0.005, n))

x = np.ones(n)                      # undamaged model as the starting point
hist = [x.copy()]
for it in range(15):
    f = freqs(x)
    r = (f_meas - f) / f_meas
    J = np.zeros((n, n))
    for j in range(n):
        dx = x.copy()
        dx[j] *= 1.001
        J[:, j] = (freqs(dx) - f) / f_meas / (0.001 * x[j])
    step = np.linalg.lstsq(J, r, rcond=None)[0]
    x = np.clip(x + step, 0.2, 1.5)
    hist.append(x.copy())
    if np.abs(step).max() < 1e-5:
        break
f_upd = freqs(x)
print(f'RESULT measured frequencies (Hz) = {", ".join(f"{v:.3f}" for v in f_meas)}')
print(f'RESULT undamaged model frequencies (Hz) = {", ".join(f"{v:.3f}" for v in freqs(np.ones(n)))}')
print(f'RESULT Gauss-Newton iterations = {len(hist) - 1}')
for i in range(n):
    print(f'RESULT storey {i + 1} stiffness factor identified = {x[i]:.3f} (true {true[i]:.2f}) -> damage {max(0, 1 - x[i]) * 100:.1f}%')
print(f'RESULT frequency error after updating (%) = {np.abs(f_upd / f_meas - 1).max() * 100:.3f}')

h = np.array(hist)
fig, ax = plt.subplots(1, 2, figsize=(9, 4))
for i in range(n):
    ax[0].plot(h[:, i], '-o', ms=3, label=f'storey {i + 1}')
ax[0].set_xlabel('iteration')
ax[0].set_ylabel('stiffness factor')
ax[0].set_title('Model updating')
ax[0].legend()
ax[1].bar(np.arange(1, n + 1), (1 - x) * 100, color='firebrick')
ax[1].set_xlabel('storey')
ax[1].set_ylabel('identified damage (%)')
ax[1].set_title('Damage map')
plt.tight_layout()
plt.savefig('figs/ex_shm_updating.png', dpi=200)
