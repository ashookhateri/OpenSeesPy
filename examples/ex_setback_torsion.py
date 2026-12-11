# 3D building with a setback and an asymmetric plan: modal analysis and torsion
# 3-storey, 2x2 bays; top storey only over half the plan (setback);
# floor masses lumped at the diaphragm master node at the floor mass centre
# units: kN, m, t, s
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Lx, Ly, H = 6.0, 5.0, 3.2
E, G = 2.5e7, 1.0e7
Ac, Ic, Jc = 0.16, 2.13e-3, 3.6e-3     # 400x400 column
Ab, Ib, Jb = 0.12, 1.6e-3, 2.0e-3      # beam
m_floor = 1.0                          # t per m2

ops.wipe()
ops.model('basic', '-ndm', 3, '-ndf', 6)
xs, ys = [0, Lx, 2 * Lx], [0, Ly, 2 * Ly]
tag = lambda i, j, k: 1000 * k + 10 * i + j


def in_plan(i, j, k):
    return k < 3 or i <= 1          # top storey only over x <= Lx (setback)


for k in range(4):
    for i in range(3):
        for j in range(3):
            if in_plan(i, j, k):
                ops.node(tag(i, j, k), xs[i], ys[j], k * H)
                if k == 0:
                    ops.fix(tag(i, j, k), 1, 1, 1, 1, 1, 1)

ops.geomTransf('Linear', 1, 1.0, 0.0, 0.0)    # columns
ops.geomTransf('Linear', 2, 0.0, 0.0, 1.0)    # beams
e = 1
for k in range(1, 4):
    for i in range(3):
        for j in range(3):
            if in_plan(i, j, k):
                ops.element('elasticBeamColumn', e, tag(i, j, k - 1), tag(i, j, k), Ac, E, G, Jc, Ic, Ic, 1)
                e += 1
                if i < 2 and in_plan(i + 1, j, k):
                    ops.element('elasticBeamColumn', e, tag(i, j, k), tag(i + 1, j, k), Ab, E, G, Jb, Ib, Ib, 2)
                    e += 1
                if j < 2 and in_plan(i, j + 1, k):
                    ops.element('elasticBeamColumn', e, tag(i, j, k), tag(i, j + 1, k), Ab, E, G, Jb, Ib, Ib, 2)
                    e += 1

# rigid diaphragms; extra heavy equipment at one corner of floor 2 -> mass eccentricity
periods = []
for k in range(1, 4):
    nodes = [tag(i, j, k) for i in range(3) for j in range(3) if in_plan(i, j, k)]
    X = np.array([ops.nodeCoord(n)[0] for n in nodes])
    Y = np.array([ops.nodeCoord(n)[1] for n in nodes])
    area = (X.max() - X.min()) * (Y.max() - Y.min())
    mass = m_floor * area
    xc, yc = X.mean(), Y.mean()
    if k == 2:                      # 40 t equipment at corner (2Lx, 2Ly)
        xc = (mass * xc + 40.0 * 2 * Lx) / (mass + 40.0)
        yc = (mass * yc + 40.0 * 2 * Ly) / (mass + 40.0)
        mass += 40.0
    Ir = mass * ((X.max() - X.min()) ** 2 + (Y.max() - Y.min()) ** 2) / 12.0
    m_tag = 9000 + k
    ops.node(m_tag, xc, yc, k * H)
    ops.fix(m_tag, 0, 0, 1, 1, 1, 0)
    ops.mass(m_tag, mass, mass, 0.0, 0.0, 0.0, Ir)
    ops.rigidDiaphragm(3, m_tag, *nodes)

ops.constraints('Transformation')
lam = ops.eigen('-fullGenLapack', 6)
T = [2 * np.pi / np.sqrt(l) for l in lam]

# torsion indicator for each mode at roof of floor 2 master node: rotation * radius / translation
ratios = []
for mode in range(1, 7):
    ux = ops.nodeEigenvector(9002, mode, 1)
    uy = ops.nodeEigenvector(9002, mode, 2)
    rz = ops.nodeEigenvector(9002, mode, 6)
    r = np.hypot(Lx, Ly)
    ratios.append(abs(rz) * r / max(np.hypot(ux, uy), 1e-12))

for m, (t, rr) in enumerate(zip(T, ratios), start=1):
    print(f'RESULT mode {m} period (s) = {t:.3f}   torsion/translation = {rr:.2f}')
print(f'RESULT T1/T2 = {T[0] / T[1]:.2f}')

plt.figure(figsize=(7, 4))
plt.bar(range(1, 7), T, color=['#c53030' if r > 1 else '#2b6cb0' for r in ratios])
plt.xlabel('mode')
plt.ylabel('period (s)')
plt.title('Setback + eccentric mass: periods (red = torsion dominant)')
plt.tight_layout()
plt.savefig('figs/ex_setback_torsion.png', dpi=200)
