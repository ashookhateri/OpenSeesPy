# Buckling-restrained brace (BRB) in a one-storey frame under cyclic drift
# the BRB core yields in tension AND compression (no buckling) -> full hysteresis
# units: kN, m
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Lb, H = 6.0, 3.5
Acore = 2.0e-3              # core area (m2)
fy, Es = 250.0e3, 200.0e6   # kPa

ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 3)
ops.node(1, 0.0, 0.0)
ops.node(2, Lb, 0.0)
ops.node(3, 0.0, H)
ops.node(4, Lb, H)
ops.fix(1, 1, 1, 1)
ops.fix(2, 1, 1, 1)

# pinned gravity frame (very flexible) so the BRB carries the lateral load
ops.geomTransf('Linear', 1)
ops.element('elasticBeamColumn', 1, 1, 3, 0.01, 2.0e8, 1.0e-6, 1)
ops.element('elasticBeamColumn', 2, 2, 4, 0.01, 2.0e8, 1.0e-6, 1)
ops.element('elasticBeamColumn', 3, 3, 4, 0.01, 2.0e8, 1.0e-3, 1)

# BRB core: Steel02 with kinematic + isotropic hardening (compression strength slightly higher)
ops.uniaxialMaterial('Steel02', 1, fy, Es, 0.02, 20.0, 0.925, 0.15, 0.04, 1.0, 0.04, 1.0)
ops.element('truss', 4, 1, 4, Acore, 1)

ops.timeSeries('Linear', 1)
ops.pattern('Plain', 1, 1)
ops.load(3, 1.0, 0.0, 0.0)
ops.system('BandGeneral')
ops.numberer('RCM')
ops.constraints('Plain')
ops.test('NormDispIncr', 1e-8, 50)
ops.algorithm('Newton')

drift_amps = [0.0025, 0.005, 0.01, 0.015, 0.02]   # drift ratio
du = 0.0005
d_hist, V_hist = [0.0], [0.0]
for a in drift_amps:
    for target in (a * H, -a * H, 0.0):
        cur = ops.nodeDisp(3, 1)
        nsteps = max(1, int(abs(target - cur) / du))
        ops.integrator('DisplacementControl', 3, 1, (target - cur) / nsteps)
        ops.analysis('Static')
        for _ in range(nsteps):
            if ops.analyze(1) != 0:
                break
            d_hist.append(ops.nodeDisp(3, 1))
            V_hist.append(ops.getLoadFactor(1))

d, V = np.array(d_hist), np.array(V_hist)
theta = np.arctan(H / Lb)
Py = Acore * fy
print(f'RESULT brace yield force (kN) = {Py:.0f}')
print(f'RESULT storey shear at yield ~ Py cos(theta) (kN) = {Py * np.cos(theta):.0f}')
print(f'RESULT max storey shear (kN) = {V.max():.0f}')
print(f'RESULT min storey shear (kN) = {V.min():.0f}')
print(f'RESULT compression/tension ratio = {abs(V.min()) / V.max():.2f}')
print(f'RESULT dissipated energy (kN.m) = {float(np.sum(0.5 * (V[1:] + V[:-1]) * np.diff(d))):.1f}')

plt.figure(figsize=(6, 4.5))
plt.plot(d / H * 100, V)
plt.xlabel('storey drift (%)')
plt.ylabel('storey shear (kN)')
plt.title('BRB frame cyclic hysteresis')
plt.grid(alpha=.3)
plt.tight_layout()
plt.savefig('figs/ex_brb.png', dpi=200)
