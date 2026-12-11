# Practical example: simply supported beam under uniform load
# units: kN, m
import openseespy.opensees as ops

ops.wipe()
ops.model('basic', '-ndm', 2, '-ndf', 3)

L, n = 6.0, 10                    # span (m), number of elements
E, A, I = 200.0e6, 0.01, 8.0e-5   # kPa, m2, m4
w = 20.0                          # uniform load (kN/m)

for i in range(n + 1):
    ops.node(i + 1, i * L / n, 0.0)
ops.fix(1, 1, 1, 0)
ops.fix(n + 1, 0, 1, 0)

ops.geomTransf('Linear', 1)
for i in range(n):
    ops.element('elasticBeamColumn', i + 1, i + 1, i + 2, A, E, I, 1)

ops.timeSeries('Linear', 1)
ops.pattern('Plain', 1, 1)
for i in range(n):
    ops.eleLoad('-ele', i + 1, '-type', '-beamUniform', -w)

ops.system('BandGeneral')
ops.numberer('RCM')
ops.constraints('Plain')
ops.integrator('LoadControl', 1.0)
ops.algorithm('Linear')
ops.analysis('Static')
ops.analyze(1)

mid = n // 2 + 1
print('OpenSees midspan deflection (m):', ops.nodeDisp(mid, 2))
print('Hand formula 5wL^4/(384EI) (m): ', -5 * w * L**4 / (384 * E * I))
