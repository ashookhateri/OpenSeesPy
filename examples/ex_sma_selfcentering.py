# Self-centering brace (shape-memory alloy / post-tensioned) vs conventional yielding brace
# same strength and stiffness; compare residual drift after cyclic loading
# units: kN, m
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Lb, Hs = 6.0, 3.5
A = 2.0e-3
E = 2.0e8
fy = 250.0e3
protocol = [0.0025, 0.005, 0.01, 0.015, 0.02]


def run(kind):
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 2)
    ops.node(1, 0.0, 0.0)
    ops.node(2, Lb, 0.0)
    ops.node(3, 0.0, Hs)
    ops.node(4, Lb, Hs)
    ops.fix(1, 1, 1)
    ops.fix(2, 1, 1)
    ops.fix(4, 0, 1)
    ops.fix(3, 0, 1)
    ops.equalDOF(3, 4, 1)
    if kind == 'steel':
        ops.uniaxialMaterial('Steel02', 1, fy, E, 0.02, 20.0, 0.925, 0.15)
    else:
        # SelfCentering: k1, k2, activation stress, beta (energy dissipation ratio)
        ops.uniaxialMaterial('SelfCentering', 1, E, 0.02 * E, fy, 0.6)
    ops.element('truss', 1, 1, 4, A, 1)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(3, 1.0, 0.0)
    ops.constraints('Transformation')
    ops.numberer('RCM')
    ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-8, 50)
    ops.algorithm('Newton')
    ops.analysis('Static')
    d, V = [0.0], [0.0]
    du = 0.0005
    targets = []
    for a in protocol:
        targets += [a * Hs, -a * Hs]
    targets.append(protocol[-1] * Hs)          # end at a positive peak, then release the load
    for tg in targets:
        cur = ops.nodeDisp(3, 1)
        ns = max(1, int(abs(tg - cur) / du))
        ops.integrator('DisplacementControl', 3, 1, (tg - cur) / ns)
        for _ in range(ns):
            if ops.analyze(1) != 0:
                break
            d.append(ops.nodeDisp(3, 1))
            V.append(ops.getLoadFactor(1))
    # release: unload to zero force and read the residual displacement
    # release: step back in displacement until the storey shear reaches zero -> residual drift
    ops.integrator('DisplacementControl', 3, 1, -du / 2)
    prev_d, prev_V = ops.nodeDisp(3, 1), ops.getLoadFactor(1)
    resid = prev_d
    for _ in range(4000):
        if ops.analyze(1) != 0:
            break
        dd, VV = ops.nodeDisp(3, 1), ops.getLoadFactor(1)
        d.append(dd)
        V.append(VV)
        if VV <= 0.0:
            resid = prev_d + (dd - prev_d) * prev_V / (prev_V - VV)
            break
        prev_d, prev_V = dd, VV
    return np.array(d), np.array(V), resid


ds, Vs, rs = run('steel')
dc, Vc, rc = run('sc')
Es = float(np.sum(0.5 * (Vs[1:] + Vs[:-1]) * np.diff(ds)))
Ec = float(np.sum(0.5 * (Vc[1:] + Vc[:-1]) * np.diff(dc)))
print(f'RESULT max storey shear steel / self-centering (kN) = {np.abs(Vs).max():.0f} / {np.abs(Vc).max():.0f}')
print(f'RESULT residual drift steel brace (%) = {abs(rs) / Hs * 100:.3f}')
print(f'RESULT residual drift self-centering brace (%) = {abs(rc) / Hs * 100:.3f}')
print(f'RESULT dissipated energy steel / self-centering (kN.m) = {Es:.1f} / {Ec:.1f}')
print('RESULT note: 0.5% residual drift is a common repairability limit (FEMA P-58)')

plt.figure(figsize=(7, 4.5))
plt.plot(ds / Hs * 100, Vs, lw=1, label='yielding steel brace')
plt.plot(dc / Hs * 100, Vc, lw=1, label='self-centering brace')
plt.xlabel('drift (%)')
plt.ylabel('storey shear (kN)')
plt.title('Self-centering vs yielding brace')
plt.legend()
plt.grid(alpha=.3)
plt.tight_layout()
plt.savefig('figs/ex_sma_selfcentering.png', dpi=200)
