# Base isolation: 3-storey building, fixed base vs lead-rubber bearings (bilinear)
# synthetic ground motion (random phases, Saragoni-Hart type envelope), PGA 0.35 g
# units: t, kN, m, s
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

g = 9.81
m_floor, k_storey = 300.0, 3.0e5
dt, dur = 0.01, 20.0
rng = np.random.default_rng(7)
t = np.arange(0, dur, dt)
acc = np.zeros_like(t)
for f in np.linspace(0.3, 8.0, 60):                    # broadband record
    acc += np.sin(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi)) / np.sqrt(f)
env = (t / 2.0) ** 2 * np.exp(2 * (1 - t / 2.0))         # envelope, peak at 2 s
acc = acc * env
acc *= 0.35 * g / np.abs(acc).max()

# lead-rubber bearing system: post-yield T = 2.5 s, yield force 5% of weight
W = 4 * m_floor * g
k2 = 4 * m_floor * (2 * np.pi / 2.5) ** 2
Qy = 0.05 * W
dy = 0.02
k1 = Qy / dy + k2


def run(isolated):
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.node(0, 0.0)
    ops.fix(0, 1)
    ops.node(1, 0.0)
    ops.mass(1, m_floor)                     # base slab
    if isolated:
        ops.uniaxialMaterial('Steel01', 1, Qy + k2 * dy, k1, k2 / k1)
    else:
        ops.uniaxialMaterial('Elastic', 1, 1.0e9)
    ops.element('zeroLength', 1, 0, 1, '-mat', 1, '-dir', 1)
    ops.uniaxialMaterial('Elastic', 2, k_storey)
    for i in range(2, 5):
        ops.node(i, 0.0)
        ops.mass(i, m_floor)
        ops.element('zeroLength', i, i - 1, i, '-mat', 2, '-dir', 1)
    lam = ops.eigen('-fullGenLapack', 1)[0]
    w = np.sqrt(lam)
    ops.rayleigh(2 * 0.05 * w, 0.0, 0.0, 0.0)                # 5% mass-proportional
    ops.timeSeries('Path', 1, '-dt', dt, '-values', *acc.tolist())
    ops.pattern('UniformExcitation', 1, 1, '-accel', 1)
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-8, 30)
    ops.algorithm('Newton')
    ops.integrator('Newmark', 0.5, 0.25)
    ops.analysis('Transient')
    drift, base, roof_a = [], [], []
    for _ in range(len(t)):
        ops.analyze(1, dt)
        u = [ops.nodeDisp(i, 1) for i in range(1, 5)]
        drift.append(max(abs(u[i] - u[i - 1]) for i in range(1, 4)))
        base.append(u[0])
        roof_a.append(ops.nodeAccel(4, 1))
    roof_abs = np.array(roof_a) + acc[:len(roof_a)]
    return 2 * np.pi / w, np.array(drift), np.array(base), roof_abs


Tf, df, bf, af = run(False)
Ti, di, bi, ai = run(True)
print(f'RESULT fixed-base period (s) = {Tf:.3f}')
print(f'RESULT isolated period (initial stiffness) (s) = {Ti:.3f}, post-yield target = 2.50')
print(f'RESULT max storey drift fixed / isolated (mm) = {df.max() * 1000:.1f} / {di.max() * 1000:.1f}')
print(f'RESULT max roof absolute acceleration fixed / isolated (g) = {np.abs(af).max() / g:.3f} / {np.abs(ai).max() / g:.3f}')
print(f'RESULT max isolator displacement (mm) = {np.abs(bi).max() * 1000:.1f}')
print(f'RESULT drift reduction (%) = {(1 - di.max() / df.max()) * 100:.1f}')

plt.figure(figsize=(7, 4))
plt.plot(t, af / g, lw=.7, label='fixed base')
plt.plot(t, ai / g, lw=.7, label='isolated')
plt.xlabel('time (s)')
plt.ylabel('roof absolute acceleration (g)')
plt.title('Base isolation: roof acceleration')
plt.legend()
plt.tight_layout()
plt.savefig('figs/ex_base_isolation.png', dpi=200)
