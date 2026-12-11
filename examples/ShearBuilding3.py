# Practical example: modal analysis of a 3-storey shear building
# units: t, kN, m, s
import openseespy.opensees as ops
from math import pi, sqrt

ops.wipe()
ops.model('basic', '-ndm', 1, '-ndf', 1)

m = [100.0, 100.0, 80.0]          # floor masses (t)
k = [40000.0, 30000.0, 20000.0]   # storey stiffness (kN/m)

ops.node(0, 0.0)
ops.fix(0, 1)
for i in range(3):
    ops.node(i + 1, 0.0)
    ops.mass(i + 1, m[i])
    ops.uniaxialMaterial('Elastic', i + 1, k[i])
    ops.element('zeroLength', i + 1, i, i + 1, '-mat', i + 1, '-dir', 1)

lam = ops.eigen('-fullGenLapack', 3)
for j, w2 in enumerate(lam, start=1):
    T = 2 * pi / sqrt(w2)
    print(f'Mode {j}: T = {T:.4f} s')
