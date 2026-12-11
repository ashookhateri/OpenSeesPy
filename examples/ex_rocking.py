# Rocking: rigid block / rocking wall on compression-only (no-tension) base springs
# lateral pushover shows uplift, a peak at the start of rocking and negative stiffness
# units: kN, m
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

B, H = 2.0, 6.0             # wall width and height
W = 600.0                   # weight (kN)
kv = 5.0e6                  # stiffness of each base spring (kN/m)

ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 3)
# base supports at the two toes
ops.node(1, -B / 2, 0.0)
ops.node(2, B / 2, 0.0)
ops.fix(1, 1, 1, 1)
ops.fix(2, 1, 1, 1)
# wall bottom corners and top
ops.node(3, -B / 2, 0.0)
ops.node(4, B / 2, 0.0)
ops.node(5, 0.0, 0.0)
ops.node(6, 0.0, H)

ops.uniaxialMaterial('ENT', 1, kv)          # elastic no-tension (compression only)
ops.uniaxialMaterial('Elastic', 2, 1.0e9)   # horizontal: no sliding
# heel (left): vertical contact only; toe (right, the pivot for a push to +x): contact + no sliding
ops.element('zeroLength', 1, 1, 3, '-mat', 1, '-dir', 2)
ops.element('zeroLength', 2, 2, 4, '-mat', 1, 2, '-dir', 2, 1)

ops.geomTransf('Corotational', 1)
big = 1.0e3
ops.element('elasticBeamColumn', 3, 3, 5, big, 2.0e8, big, 1)
ops.element('elasticBeamColumn', 4, 5, 4, big, 2.0e8, big, 1)
ops.element('elasticBeamColumn', 5, 5, 6, big, 2.0e8, big, 1)

# gravity at mid-height of wall (top node used for simplicity, centroid at H/2 via moment arm)
ops.node(7, 0.0, H / 2)
ops.element('elasticBeamColumn', 6, 5, 7, big, 2.0e8, big, 1)
ops.timeSeries('Linear', 1)
ops.pattern('Plain', 1, 1)
ops.load(7, 0.0, -W, 0.0)
ops.system('BandGeneral')
ops.numberer('RCM')
ops.constraints('Plain')
ops.test('NormDispIncr', 1e-10, 100)
ops.algorithm('Newton')
ops.integrator('LoadControl', 0.1)
ops.analysis('Static')
ops.analyze(10)
ops.loadConst('-time', 0.0)

# lateral push at the top
ops.timeSeries('Linear', 2)
ops.pattern('Plain', 2, 2)
ops.load(6, 1.0, 0.0, 0.0)
target = 0.6
n = 600
ops.integrator('DisplacementControl', 6, 1, target / n)
d, F, uplift = [0.0], [0.0], [0.0]
for i in range(n):
    if ops.analyze(1) != 0:
        ops.algorithm('NewtonLineSearch')
        if ops.analyze(1) != 0:
            break
        ops.algorithm('Newton')
    d.append(ops.nodeDisp(6, 1))
    F.append(ops.getLoadFactor(2))
    uplift.append(ops.nodeDisp(3, 2))

d, F = np.array(d), np.array(F)
print(f'RESULT rocking strength W*B/2/H (kN) = {W * B / 2 / H:.1f}')
print(f'RESULT peak lateral force (kN) = {F.max():.1f}')
print(f'RESULT top displacement at peak (mm) = {d[F.argmax()] * 1000:.2f}')
print(f'RESULT lateral force at end of push (kN) = {F[-1]:.1f}')
print(f'RESULT heel uplift at end (mm) = {uplift[-1] * 1000:.1f}')
th_c = np.arctan(B / H)
print(f'RESULT critical rotation for overturning atan(B/H) (rad) = {th_c:.3f}')

plt.figure(figsize=(7, 4))
plt.plot(d * 1000, F)
plt.xlabel('top displacement (mm)')
plt.ylabel('lateral force (kN)')
plt.title('Rocking wall pushover (uplift, negative stiffness)')
plt.grid(alpha=.3)
plt.tight_layout()
plt.savefig('figs/ex_rocking.png', dpi=200)
