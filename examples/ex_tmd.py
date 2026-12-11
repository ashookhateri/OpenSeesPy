# Tuned mass damper (TMD): harmonic excitation at resonance, with and without TMD
# Den Hartog optimum tuning for mass ratio mu
# units: t, kN, m, s
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

M, K, zeta = 500.0, 2.0e5, 0.02     # primary structure (SDOF of a tall building mode)
mu = 0.05
wn = np.sqrt(K / M)
f_opt = 1 / (1 + mu)
z_opt = np.sqrt(3 * mu / (8 * (1 + mu) ** 3))
md = mu * M
kd = md * (f_opt * wn) ** 2
cd = 2 * z_opt * md * f_opt * wn
F0 = 100.0
dt, T_end = 0.01, 120.0


def run(with_tmd):
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.node(1, 0.0)
    ops.node(2, 0.0)
    ops.fix(1, 1)
    ops.mass(2, M)
    ops.uniaxialMaterial('Elastic', 1, K, 2 * zeta * M * wn)   # spring + dashpot (eta)
    ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1, '-doRayleigh', 0)
    if with_tmd:
        ops.node(3, 0.0)
        ops.mass(3, md)
        ops.uniaxialMaterial('Elastic', 2, kd, cd)
        ops.element('zeroLength', 2, 2, 3, '-mat', 2, '-dir', 1, '-doRayleigh', 0)
    ops.timeSeries('Trig', 1, 0.0, T_end, 2 * np.pi / wn)    # sine at resonance
    ops.pattern('Plain', 1, 1)
    ops.load(2, F0)
    ops.constraints('Plain')
    ops.numberer('Plain')
    ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-10, 20)
    ops.algorithm('Linear')
    ops.integrator('Newmark', 0.5, 0.25)
    ops.analysis('Transient')
    t, u = [], []
    for _ in range(int(T_end / dt)):
        ops.analyze(1, dt)
        t.append(ops.getTime())
        u.append(ops.nodeDisp(2, 1))
    return np.array(t), np.array(u)


t, u0 = run(False)
t, u1 = run(True)
a0, a1 = np.abs(u0[t > 60]).max(), np.abs(u1[t > 60]).max()
print(f'RESULT structure period (s) = {2 * np.pi / wn:.3f}')
print(f'RESULT TMD mass (t) = {md:.1f}, frequency ratio = {f_opt:.3f}, damping = {z_opt:.3f}')
print(f'RESULT steady amplitude without TMD (mm) = {a0 * 1000:.2f}')
print(f'RESULT steady amplitude with TMD (mm) = {a1 * 1000:.2f}')
print(f'RESULT reduction (%) = {(1 - a1 / a0) * 100:.1f}')
print(f'RESULT theory without TMD F0/(2 zeta K) (mm) = {F0 / (2 * zeta * K) * 1000:.2f}')

plt.figure(figsize=(7, 4))
plt.plot(t, u0 * 1000, lw=.8, label='without TMD')
plt.plot(t, u1 * 1000, lw=.8, label='with TMD (mu = 5%)')
plt.xlabel('time (s)')
plt.ylabel('displacement (mm)')
plt.title('Tuned mass damper at resonance')
plt.legend()
plt.tight_layout()
plt.savefig('figs/ex_tmd.png', dpi=200)
