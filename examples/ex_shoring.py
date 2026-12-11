# Shoring / retaining structure: cantilever soldier-pile wall for a 5 m excavation
# beam on Winkler springs: active pressure behind, passive soil springs below dredge line
# units: kN, m
import openseespy.opensees as ops
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Hexc, Dembed = 5.0, 7.0          # excavation depth, embedment
s = 1.5                          # pile spacing (m)
gamma, phi = 18.0, 30.0          # soil unit weight (kN/m3), friction angle (deg)
Ka = np.tan(np.radians(45 - phi / 2)) ** 2
Kp = np.tan(np.radians(45 + phi / 2)) ** 2
q = 10.0                         # surcharge (kPa)
nh = 12000.0                     # coefficient of subgrade reaction growth (kN/m3 per m)
E, I, A = 2.0e8, 5.77e-4, 0.0198  # HEB 400 soldier pile
dz = 0.25
Ltot = Hexc + Dembed
n = int(round(Ltot / dz))

ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 3)
for i in range(n + 1):
    z = i * dz                   # depth from top
    ops.node(i + 1, 0.0, -z)
ops.geomTransf('Linear', 1)
for i in range(n):
    ops.element('elasticBeamColumn', i + 1, i + 1, i + 2, A, E, I, 1)
ops.fix(n + 1, 0, 1, 0)          # vertical support at toe
ops.fix(1, 0, 1, 0)

# passive soil springs below excavation (compression-only in front of the wall)
e = 1000
for i in range(n + 1):
    z = i * dz
    if z > Hexc + 1e-9:
        zp = z - Hexc
        trib = dz if i < n else dz / 2
        ks = nh * zp * trib * s
        p_lim = Kp * gamma * zp * trib * s
        ops.uniaxialMaterial('ElasticPP', e, ks, p_lim / ks)   # soil reaction capped at passive resistance
        ops.node(5000 + i, 0.0, -z)
        ops.fix(5000 + i, 1, 1, 1)
        ops.element('zeroLength', e, 5000 + i, i + 1, '-mat', e, '-dir', 1)
        e += 1

# active pressure (+ surcharge) acting towards the excavation (+x) on full retained height
ops.timeSeries('Linear', 1)
ops.pattern('Plain', 1, 1)
for i in range(n + 1):
    z = i * dz
    trib = dz if 0 < i < n else dz / 2
    zc = min(z, Hexc)
    pa = Ka * (gamma * zc + q) if z <= Hexc else Ka * (gamma * Hexc + q)
    ops.load(i + 1, pa * trib * s, 0.0, 0.0)

ops.system('BandGeneral')
ops.numberer('RCM')
ops.constraints('Plain')
ops.test('NormDispIncr', 1e-8, 100)
ops.algorithm('Newton')
ops.integrator('LoadControl', 0.05)
ops.analysis('Static')
ok = ops.analyze(20)

z = np.array([i * dz for i in range(n + 1)])
u = np.array([ops.nodeDisp(i + 1, 1) for i in range(n + 1)])
Mz = []
for i in range(n):
    f = ops.eleResponse(i + 1, 'localForce')
    Mz.append(abs(f[2]))
print(f'RESULT analysis ok = {ok == 0}')
print(f'RESULT Ka = {Ka:.3f}, Kp = {Kp:.3f}')
print(f'RESULT top displacement (mm) = {u[0] * 1000:.1f}')
print(f'RESULT displacement at dredge line (mm) = {u[int(Hexc / dz)] * 1000:.1f}')
print(f'RESULT max bending moment per pile (kN.m) = {max(Mz):.1f}')
print(f'RESULT depth of max moment (m) = {z[int(np.argmax(Mz))]:.2f}')
print(f'RESULT required section modulus for fy=235 MPa, ratio 0.66 (cm3) = {max(Mz) / (0.66 * 235e3) * 1e6:.0f}')

fig, ax = plt.subplots(1, 2, figsize=(7, 5), sharey=True)
ax[0].plot(u * 1000, -z)
ax[0].axhline(-Hexc, c='brown', ls='--')
ax[0].set_xlabel('displacement (mm)')
ax[0].set_ylabel('elevation (m)')
ax[1].plot(Mz, -z[:-1])
ax[1].axhline(-Hexc, c='brown', ls='--')
ax[1].set_xlabel('bending moment (kN.m)')
fig.suptitle('Cantilever soldier-pile shoring wall')
plt.tight_layout()
plt.savefig('figs/ex_shoring.png', dpi=200)
