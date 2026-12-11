# Mass irregularity: 5-storey shear building, heavy 3rd floor vs regular building
# code check (ASCE 7 / Iranian Standard 2800): floor mass > 150% of an adjacent floor
# units: t, kN, m, s
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

k = [60000.0] * 5


def modal(m):
    ops.wipe()
    ops.model('basic', '-ndm', 1, '-ndf', 1)
    ops.node(0, 0.0)
    ops.fix(0, 1)
    for i in range(5):
        ops.node(i + 1, 0.0)
        ops.mass(i + 1, m[i])
        ops.uniaxialMaterial('Elastic', i + 1, k[i])
        ops.element('zeroLength', i + 1, i, i + 1, '-mat', i + 1, '-dir', 1)
    lam = ops.eigen('-fullGenLapack', 5)
    T = [2 * np.pi / np.sqrt(l) for l in lam]
    phi = np.array([[ops.nodeEigenvector(n, j, 1) for n in range(1, 6)] for j in range(1, 6)])
    M = np.array(m)
    part = []
    for j in range(5):
        G = phi[j] @ M / (phi[j] @ (M * phi[j]))
        part.append(G ** 2 * (phi[j] @ (M * phi[j])) / M.sum())
    return T, phi, part


m_reg = [100.0, 100.0, 100.0, 100.0, 80.0]
m_irr = [100.0, 100.0, 180.0, 100.0, 80.0]      # heavy storage / pool on floor 3
for name, m in (('regular', m_reg), ('irregular', m_irr)):
    T, phi, part = modal(m)
    ratio = max(m[i] / min(m[i - 1] if i > 0 else 1e9, m[i + 1] if i < 4 else 1e9) for i in range(5))
    print(f'RESULT {name}: T1 = {T[0]:.3f} s, T2 = {T[1]:.3f} s, mass participation mode1 = {part[0] * 100:.1f}%, mode2 = {part[1] * 100:.1f}%')
    print(f'RESULT {name}: max floor-mass ratio to adjacent = {ratio:.2f} -> {"IRREGULAR (>1.5)" if ratio > 1.5 else "regular"}')
    if name == 'regular':
        phi_r = phi[0] / phi[0][-1]
    else:
        phi_i = phi[0] / phi[0][-1]

plt.figure(figsize=(4.5, 5))
z = range(0, 6)
plt.plot([0] + list(phi_r), z, 'o-', label='regular')
plt.plot([0] + list(phi_i), z, 's-', label='heavy floor 3')
plt.xlabel('mode 1 shape (normalised)')
plt.ylabel('floor')
plt.title('Mass irregularity: first mode')
plt.legend()
plt.grid(alpha=.3)
plt.tight_layout()
plt.savefig('figs/ex_mass_irregularity.png', dpi=200)
