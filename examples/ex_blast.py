# Blast loading on a steel column modelled as an elastic-plastic SDOF system
# units: kN, m, s, t
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

M = 2.0          # equivalent mass (t)
K = 8000.0       # equivalent stiffness (kN/m)
Ry = 120.0       # resistance at yield (kN)
P0 = 1000.0      # peak reflected blast force (kN)
td = 0.010       # positive phase duration (s), triangular pulse
dt = 1.0e-4
T_end = 0.30

ops.wipe()
ops.model('basic', '-ndm', 1, '-ndf', 1)
ops.node(1, 0.0)
ops.node(2, 0.0)
ops.fix(1, 1)
ops.mass(2, M)
ops.uniaxialMaterial('Steel01', 1, Ry, K, 0.02)
ops.element('zeroLength', 1, 1, 2, '-mat', 1, '-dir', 1)

# triangular blast pulse: P(t) = P0 (1 - t/td) for t < td
t_pts = [0.0, td, td + dt, T_end]
f_pts = [1.0, 0.0, 0.0, 0.0]
ops.timeSeries('Path', 1, '-time', *t_pts, '-values', *f_pts)
ops.pattern('Plain', 1, 1)
ops.load(2, P0)

w = np.sqrt(K / M)
ops.rayleigh(2 * 0.02 * w, 0.0, 0.0, 0.0)
ops.constraints('Plain')
ops.numberer('Plain')
ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-10, 50)
ops.algorithm('Newton')
ops.integrator('Newmark', 0.5, 0.25)
ops.analysis('Transient')

t, u = [0.0], [0.0]
while ops.getTime() < T_end - 1e-12:
    if ops.analyze(1, dt) != 0:
        print('analysis failed at t =', ops.getTime())
        break
    t.append(ops.getTime())
    u.append(ops.nodeDisp(2, 1))

u = np.array(u)
uy = Ry / K
umax = np.max(np.abs(u))
print(f'RESULT natural period T (s) = {2 * np.pi / w:.4f}')
print(f'RESULT td / T = {td / (2 * np.pi / w):.3f}')
print(f'RESULT yield displacement (mm) = {uy * 1000:.2f}')
print(f'RESULT max displacement (mm) = {umax * 1000:.2f}')
print(f'RESULT ductility demand = {umax / uy:.2f}')
print(f'RESULT residual displacement (mm) = {u[-1] * 1000:.2f}')

plt.figure(figsize=(7, 4))
plt.plot(np.array(t) * 1000, u * 1000)
plt.axhline(uy * 1000, ls='--', c='gray', label='yield')
plt.xlabel('time (ms)')
plt.ylabel('displacement (mm)')
plt.title('Blast response of elastic-plastic SDOF')
plt.legend()
plt.grid(alpha=.3)
plt.tight_layout()
plt.savefig('figs/ex_blast.png', dpi=200)
