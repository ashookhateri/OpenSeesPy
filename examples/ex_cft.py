# Moment-curvature of a circular concrete-filled steel tube (CFT) section
# units: N, mm
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

D, t = 400.0, 10.0          # tube diameter and thickness (mm)
fc = 40.0                   # concrete strength (MPa)
fy, Es = 355.0, 200000.0    # steel tube
P = -0.2 * (np.pi * (D / 2 - t) ** 2 * fc)   # 20% of concrete capacity (N)

ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 3)
# confined core concrete (tube confinement gives higher strength and ductility)
fcc = 1.3 * fc
ops.uniaxialMaterial('Concrete02', 1, -fcc, -0.004, -0.6 * fcc, -0.03, 0.1, 0.1 * fc ** 0.5, 2000.0)
ops.uniaxialMaterial('Steel02', 2, fy, Es, 0.01, 18.0, 0.925, 0.15)

ops.section('Fiber', 1)
ops.patch('circ', 1, 24, 10, 0.0, 0.0, 0.0, D / 2 - t, 0.0, 360.0)
ops.patch('circ', 2, 36, 2, 0.0, 0.0, D / 2 - t, D / 2, 0.0, 360.0)

ops.node(1, 0.0, 0.0)
ops.node(2, 0.0, 0.0)
ops.fix(1, 1, 1, 1)
ops.fix(2, 0, 1, 0)
ops.element('zeroLengthSection', 1, 1, 2, 1)

ops.timeSeries('Constant', 1)
ops.pattern('Plain', 1, 1)
ops.load(2, P, 0.0, 0.0)
ops.system('BandGeneral')
ops.numberer('Plain')
ops.constraints('Plain')
ops.test('NormUnbalance', 1e-6, 50)
ops.algorithm('Newton')
ops.integrator('LoadControl', 0.0)
ops.analysis('Static')
ops.analyze(1)

ops.timeSeries('Linear', 2)
ops.pattern('Plain', 2, 2)
ops.load(2, 0.0, 0.0, 1.0)
phi_max = 1.5e-4            # 1/mm
n = 300
ops.integrator('DisplacementControl', 2, 3, phi_max / n)
phi, M = [0.0], [0.0]
for i in range(n):
    if ops.analyze(1) != 0:
        ops.algorithm('ModifiedNewton', '-initial')
        if ops.analyze(1) != 0:
            break
        ops.algorithm('Newton')
    phi.append(ops.nodeDisp(2, 3))
    M.append(ops.getLoadFactor(2))

phi, M = np.array(phi), np.array(M) / 1e6
print(f'RESULT axial load (kN) = {P / 1000:.0f}')
i1 = int(np.argmin(np.abs(phi - 0.01e-3)))
print(f'RESULT moment at curvature 0.01 1/m (kN.m) = {M[i1]:.1f}')
print(f'RESULT moment at curvature {phi[-1] * 1000:.3f} 1/m (end of analysis) (kN.m) = {M[-1]:.1f}')
print(f'RESULT steel tube plastic moment D^2 t fy (kN.m) = {D**2 * t * fy / 1e6:.1f}')

plt.figure(figsize=(7, 4))
plt.plot(phi * 1000, M)
plt.xlabel('curvature (1/m)')
plt.ylabel('moment (kN.m)')
plt.title('CFT section moment-curvature (P = 0.2 Pc)')
plt.grid(alpha=.3)
plt.tight_layout()
plt.savefig('figs/ex_cft.png', dpi=200)
