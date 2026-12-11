# Wind turbine tower: tapered steel tube, nacelle + rotor mass on top
# natural frequency vs the 1P / 3P rotor bands (soft-stiff design), thrust at hub
# units: t, kN, m, s
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

H, nseg = 80.0, 20
D_bot, D_top = 4.5, 3.0          # outer diameter (m)
t_bot, t_top = 0.030, 0.016      # wall thickness (m)
E, rho = 2.1e8, 7.85             # kN/m2, t/m3 (with 8% for flanges/paint)
m_rna = 110.0                    # rotor + nacelle (t)
thrust = 400.0                   # rated thrust at hub (kN), about 2 MW class
rpm = (8.0, 14.0)                # rotor speed range

def tower(D_bot):
    """build the tower for a given base diameter, return frequencies and nodal masses"""
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    dz = H / nseg
    for i in range(nseg + 1):
        ops.node(i + 1, 0.0, i * dz)
    ops.fix(1, 1, 1, 1)
    ops.geomTransf('PDelta', 1)
    mass = np.zeros(nseg + 1)
    for i in range(nseg):
        s = (i + 0.5) / nseg
        D = D_bot + (D_top - D_bot) * s
        tw = t_bot + (t_top - t_bot) * s
        A = np.pi / 4 * (D ** 2 - (D - 2 * tw) ** 2)
        I = np.pi / 64 * (D ** 4 - (D - 2 * tw) ** 4)
        ops.element('elasticBeamColumn', i + 1, i + 1, i + 2, A, E, I, 1)
        ms = 1.08 * rho * A * dz
        mass[i] += ms / 2
        mass[i + 1] += ms / 2
    mass[-1] += m_rna
    for i in range(1, nseg + 1):
        ops.mass(i + 1, mass[i], mass[i], 0.0)
    lam = ops.eigen(2)
    return [np.sqrt(l) / (2 * np.pi) for l in lam], mass


P1 = (rpm[0] / 60, rpm[1] / 60)
P3 = (3 * P1[0], 3 * P1[1])
lo, hi = P1[1] * 1.1, P3[0] * 0.9
# design iteration: reduce the base diameter until f1 sits in the soft-stiff window
f0, _ = tower(D_bot)
print(f'RESULT initial design D_bot = {D_bot:.2f} m: f1 = {f0[0]:.3f} Hz')
for Db in np.arange(D_bot, 2.99, -0.1):
    f, mass = tower(Db)
    if lo < f[0] < hi:
        break
print(f'RESULT redesigned base diameter = {Db:.2f} m (f1 = {f[0]:.3f} Hz)')
D_bot = Db
f, mass = tower(D_bot)
print(f'RESULT tower mass (t) = {mass[1:-1].sum() + mass[-1] - m_rna + mass[0]:.1f}')
print(f'RESULT 1st / 2nd natural frequency (Hz) = {f[0]:.3f} / {f[1]:.3f}')
print(f'RESULT 1P band (Hz) = {P1[0]:.3f} - {P1[1]:.3f}, 3P band (Hz) = {P3[0]:.3f} - {P3[1]:.3f}')
ok = P1[1] * 1.1 < f[0] < P3[0] * 0.9
print(f'RESULT soft-stiff check (10% margin from 1P and 3P) = {"OK" if ok else "NOT OK"}')

# gravity + thrust with P-Delta
ops.timeSeries('Linear', 1)
ops.pattern('Plain', 1, 1)
for i in range(1, nseg + 1):
    ops.load(i + 1, 0.0, -mass[i] * 9.81, 0.0)
ops.constraints('Plain')
ops.numberer('RCM')
ops.system('BandGeneral')
ops.test('NormDispIncr', 1e-8, 20)
ops.algorithm('Newton')
ops.integrator('LoadControl', 0.1)
ops.analysis('Static')
ops.analyze(10)
ops.loadConst('-time', 0.0)
ops.pattern('Plain', 2, 1)
ops.load(nseg + 1, thrust, 0.0, 0.0)
ops.analyze(10)
ops.reactions()
top = ops.nodeDisp(nseg + 1, 1)
Mb = abs(ops.nodeReaction(1, 3))
print(f'RESULT hub displacement under thrust (m) = {top:.3f}  (H/{H / top:.0f})')
print(f'RESULT base overturning moment (MN.m) = {Mb / 1000:.1f}')
I_b = np.pi / 64 * (D_bot ** 4 - (D_bot - 2 * t_bot) ** 4)
print(f'RESULT base bending stress (MPa) = {Mb * D_bot / 2 / I_b / 1000:.0f}')

print(f'RESULT soft-stiff window with 10% margins (Hz) = {lo:.3f} - {hi:.3f}')
z = np.array([ops.nodeCoord(i + 1, 2) for i in range(nseg + 1)])
u = np.array([ops.nodeDisp(i + 1, 1) for i in range(nseg + 1)])
fig, ax = plt.subplots(1, 2, figsize=(8, 4.5))
ax[0].plot(u, z, 'b-o', ms=3)
ax[0].set_xlabel('displacement (m)')
ax[0].set_ylabel('height (m)')
ax[0].set_title('Deflection under thrust')
ax[1].axvspan(*P1, color='orange', alpha=.4, label='1P')
ax[1].axvspan(*P3, color='red', alpha=.3, label='3P')
ax[1].axvline(f[0], color='b', lw=2, label=f'f1 = {f[0]:.3f} Hz')
ax[1].set_xlim(0, 0.8)
ax[1].set_xlabel('frequency (Hz)')
ax[1].set_yticks([])
ax[1].legend()
ax[1].set_title('Campbell check')
plt.tight_layout()
plt.savefig('figs/ex_wind_turbine.png', dpi=200)
