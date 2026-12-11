# Parametric steel moment frame with an overhang (cantilevered bay) and a roof terrace
# Step 1: 2D frame (one interior frame line in X) -> modal + pushover
# Step 2: 3D building with rigid diaphragms -> modal (torsion check) + pushover in X and Y
# Every dimension is a parameter: change the block below and run again.
# units: t, kN, m, s
import numpy as np
import openseespy.opensees as ops
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ======================= PARAMETERS =======================
P = dict(
    nx=3, ny=3,            # bays in X and Y
    Lx=6.0, Ly=5.0,        # bay lengths (m)
    nst=5,                 # storeys
    h1=3.8, h=3.2,         # first / typical storey height (m)
    ov=2.0,                # overhang (cantilever) length beyond the last X line (m), floors 1..nst-1
    tb=1,                  # bays removed from the top storey on the +X side -> roof terrace below
    q_floor=0.85, q_roof=0.65, q_terrace=1.20,   # seismic mass (t/m2)
    col=(0.40, 0.020),     # box column: width, wall thickness (m)
    beam=(0.40, 0.18, 0.0135, 0.0086),           # I beam: depth, flange width, tf, tw (m)
    fy=355.0e3, E=2.0e8, b=0.01,                 # steel (kPa), strain hardening
    drift_target=0.03,     # pushover target roof drift
)
# ==========================================================
g = 9.81
nx, ny, nst, Lx, Ly, ov, tb = (P[k] for k in ('nx', 'ny', 'nst', 'Lx', 'Ly', 'ov', 'tb'))
z = np.concatenate([[0.0], P['h1'] + P['h'] * np.arange(nst)])
H = z[-1]
x_grid = [i * Lx for i in range(nx + 1)]
x_tip = nx * Lx + ov


def nx_at(k):             # number of X bays at level k (top storey is set back)
    return nx - tb if k == nst else nx


def has_ov(k):
    return ov > 0 and 1 <= k <= nst - 1


def cells(k):             # (x0, x1, y0, y1, q) floor cells at level k
    out = []
    for i in range(nx_at(k)):
        q = P['q_roof'] if k == nst else (P['q_terrace'] if (k == nst - 1 and i >= nx - tb) else P['q_floor'])
        for j in range(ny):
            out.append((i * Lx, (i + 1) * Lx, j * Ly, (j + 1) * Ly, q))
    if has_ov(k):
        q = P['q_terrace'] if k == nst - 1 else P['q_floor']
        for j in range(ny):
            out.append((nx * Lx, x_tip, j * Ly, (j + 1) * Ly, q))
    return out


def materials(ndm):
    E, fy, b = P['E'], P['fy'], P['b']
    ops.uniaxialMaterial('Steel02', 1, fy, E, b, 18.0, 0.925, 0.15)
    B, t = P['col']
    d, bf, tf, tw = P['beam']
    G = E / 2.6
    Jc, Jb = t * (B - t) ** 3, (2 * bf * tf ** 3 + (d - 2 * tf) * tw ** 3) / 3
    a = (B / 2, B / 2 - t)
    if ndm == 2:
        ops.section('Fiber', 1)
    else:
        ops.section('Fiber', 1, '-GJ', G * Jc)
    ops.patch('rect', 1, 2, 8, a[1], -a[0], a[0], a[0])       # flanges of the box
    ops.patch('rect', 1, 2, 8, -a[0], -a[0], -a[1], a[0])
    ops.patch('rect', 1, 8, 2, -a[1], -a[0], a[1], -a[1])     # webs
    ops.patch('rect', 1, 8, 2, -a[1], a[1], a[1], a[0])
    # I beam: depth along the section y axis (local y is vertical for beams in 2D and in 3D)
    if ndm == 2:
        ops.section('Fiber', 2)
    else:
        ops.section('Fiber', 2, '-GJ', G * Jb)
    # subdivide in both directions: in 3D a single fiber row across the width gives zero weak-axis stiffness
    ops.patch('rect', 1, 2, 6, d / 2 - tf, -bf / 2, d / 2, bf / 2)
    ops.patch('rect', 1, 2, 6, -d / 2, -bf / 2, -d / 2 + tf, bf / 2)
    ops.patch('rect', 1, 10, 2, -d / 2 + tf, -tw / 2, d / 2 - tf, tw / 2)
    ops.beamIntegration('Lobatto', 1, 1, 5)
    ops.beamIntegration('Lobatto', 2, 2, 5)


def solve_static(nsteps=10):
    ops.constraints('Transformation')
    ops.numberer('RCM')
    ops.system('UmfPack')
    ops.test('NormDispIncr', 1e-6, 50)
    ops.algorithm('Newton')
    ops.integrator('LoadControl', 1.0 / nsteps)
    ops.analysis('Static')
    ok = ops.analyze(nsteps)
    ops.loadConst('-time', 0.0)
    return ok


def pushover(ctrl, dof, loads, tag):
    ops.timeSeries('Linear', tag)
    ops.pattern('Plain', tag, tag)
    for n, f in loads:
        vals = [0.0] * ops.getNDF(n)[0]
        vals[dof - 1] = f
        ops.load(n, *vals)
    du, target = H / 1000, P['drift_target'] * H
    ops.integrator('DisplacementControl', ctrl, dof, du)
    ops.analysis('Static')
    d, V = [0.0], [0.0]
    algos = [('Newton',), ('ModifiedNewton', '-initial'), ('KrylovNewton',), ('NewtonLineSearch', 0.8)]
    while ops.nodeDisp(ctrl, dof) < target:
        ok = -1
        for alg in algos:
            ops.algorithm(*alg)
            ok = ops.analyze(1)
            if ok == 0:
                break
        if ok != 0:
            break
        d.append(ops.nodeDisp(ctrl, dof))
        V.append(ops.getLoadFactor(tag) * sum(f for _, f in loads))
    return np.array(d), np.array(V)


def bilinear(d, V):
    """ASCE 41 style equal-energy bilinear curve: initial stiffness, same area, same end point."""
    if len(d) < 3:
        return float('nan'), float('nan')
    ke = V[1] / d[1]
    E = float(np.sum(0.5 * (V[1:] + V[:-1]) * np.diff(d)))
    du, Vu = d[-1], V[-1]
    Vy = (2 * E - Vu * du) / (du - Vu / ke)
    return Vy, Vy / ke


def check_orientation():
    """verification: a 3D cantilever beam along X under a vertical tip load must bend about its strong axis"""
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    materials(3)
    ops.geomTransf('Linear', 2, 0, -1, 0)
    ops.node(1, 0.0, 0.0, 0.0)
    ops.node(2, 3.0, 0.0, 0.0)
    ops.fix(1, 1, 1, 1, 1, 1, 1)
    ops.element('forceBeamColumn', 1, 1, 2, 2, 2)
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    ops.load(2, 0.0, 0.0, -10.0, 0.0, 0.0, 0.0)
    ops.constraints('Plain'); ops.numberer('Plain'); ops.system('BandGeneral')
    ops.algorithm('Linear'); ops.integrator('LoadControl', 1.0); ops.analysis('Static'); ops.analyze(1)
    d, bf, tf, tw = P['beam']
    I = (bf * d ** 3 - (bf - tw) * (d - 2 * tf) ** 3) / 12
    return (10.0 * 3.0 ** 3 / (3 * P['E'] * I)) / max(abs(ops.nodeDisp(2, 3)), 1e-12)


# ======================= STEP 1: 2D frame =======================
def frame2d():
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    materials(2)
    ops.geomTransf('PDelta', 1)
    ops.geomTransf('Linear', 2)
    tag = lambda k, i: 100 * k + i
    for k in range(nst + 1):
        xs = x_grid[:nx_at(k) + 1] if k > 0 else x_grid
        for i, x in enumerate(xs):
            ops.node(tag(k, i), x, z[k])
        if has_ov(k):
            ops.node(tag(k, 50), x_tip, z[k])
    for i in range(nx + 1):
        ops.fix(tag(0, i), 1, 1, 1)
    e = 1
    for k in range(1, nst + 1):
        for i in range(nx_at(k) + 1):
            ops.element('forceBeamColumn', e, tag(k - 1, i), tag(k, i), 1, 1); e += 1
        for i in range(nx_at(k)):
            ops.element('forceBeamColumn', e, tag(k, i), tag(k, i + 1), 2, 2); e += 1
        if has_ov(k):
            ops.element('forceBeamColumn', e, tag(k, nx), tag(k, 50), 2, 2); e += 1
    # tributary width Ly (interior frame): each cell along X gives half to each end node
    mass = {}
    for k in range(1, nst + 1):
        for (x0, x1, y0, y1, q) in cells(k):
            if y0 != 0:
                continue
            w = q * (x1 - x0) * Ly / 2
            for x in (x0, x1):
                n = tag(k, 50) if abs(x - x_tip) < 1e-6 else tag(k, int(round(x / Lx)))
                mass[n] = mass.get(n, 0.0) + w
    for n, m in mass.items():
        ops.mass(n, m, m, 0.0)
    lam = ops.eigen('-fullGenLapack', 3)
    T = 2 * np.pi / np.sqrt(np.array(lam))
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n, m in mass.items():
        ops.load(n, 0.0, -m * g, 0.0)
    solve_static()
    lv = {}
    for n, m in mass.items():
        k = n // 100
        lv[k] = lv.get(k, 0.0) + m
    ctrl = tag(nst, 0)
    loads = []
    for k in range(1, nst + 1):
        loads.append((tag(k, 0), lv[k] * z[k]))
    s = sum(f for _, f in loads)
    loads = [(n, f / s) for n, f in loads]
    d, V = pushover(ctrl, 1, loads, 2)
    return T, d, V, sum(mass.values())


# ======================= STEP 2: 3D building =======================
def tag3(k, i, j):
    return 10000 * k + 100 * i + j


def master(k):
    return 10000 * k + 9999


def building3d(dof):
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 6)
    materials(3)
    ops.geomTransf('PDelta', 1, 0, 1, 0)       # columns: local x = Z
    ops.geomTransf('Linear', 2, 0, -1, 0)      # beams in X: local z = -Y, local y = +Z (vertical)
    ops.geomTransf('Linear', 3, 1, 0, 0)       # beams in Y: local z = +X, local y = +Z (vertical)
    floors = {}
    for k in range(nst + 1):
        ids = []
        for i in range(nx_at(k) + 1 if k > 0 else nx + 1):
            for j in range(ny + 1):
                ops.node(tag3(k, i, j), x_grid[i], j * Ly, z[k]); ids.append(tag3(k, i, j))
        if k > 0 and has_ov(k):
            for j in range(ny + 1):
                ops.node(tag3(k, 50, j), x_tip, j * Ly, z[k]); ids.append(tag3(k, 50, j))
        floors[k] = ids
    for n in floors[0]:
        ops.fix(n, 1, 1, 1, 1, 1, 1)
    e = 1
    for k in range(1, nst + 1):
        for i in range(nx_at(k) + 1):
            for j in range(ny + 1):
                ops.element('forceBeamColumn', e, tag3(k - 1, i, j), tag3(k, i, j), 1, 1); e += 1
        for j in range(ny + 1):
            for i in range(nx_at(k)):
                ops.element('forceBeamColumn', e, tag3(k, i, j), tag3(k, i + 1, j), 2, 2); e += 1
            if has_ov(k):
                ops.element('forceBeamColumn', e, tag3(k, nx, j), tag3(k, 50, j), 2, 2); e += 1
        for i in list(range(nx_at(k) + 1)) + ([50] if has_ov(k) else []):
            for j in range(ny):
                ops.element('forceBeamColumn', e, tag3(k, i, j), tag3(k, i, j + 1), 3, 2); e += 1
    nel = e - 1
    # masses and gravity: each cell gives a quarter to its 4 corners
    mass = {}
    for k in range(1, nst + 1):
        for (x0, x1, y0, y1, q) in cells(k):
            w = q * (x1 - x0) * (y1 - y0) / 4
            for x in (x0, x1):
                i = 50 if abs(x - x_tip) < 1e-6 else int(round(x / Lx))
                for y in (y0, y1):
                    n = tag3(k, i, int(round(y / Ly)))
                    mass[n] = mass.get(n, 0.0) + w
    for n, m in mass.items():
        ops.mass(n, m, m, 0.0, 0.0, 0.0, 0.0)
    # rigid diaphragms, master at the centre of mass of each floor
    cm = {}
    for k in range(1, nst + 1):
        ns = floors[k]
        mm = np.array([mass[n] for n in ns])
        xy = np.array([ops.nodeCoord(n)[:2] for n in ns])
        c = (mm[:, None] * xy).sum(0) / mm.sum()
        cm[k] = (c, mm.sum())
        ops.node(master(k), c[0], c[1], z[k])
        ops.fix(master(k), 0, 0, 1, 1, 1, 0)
        ops.rigidDiaphragm(3, master(k), *ns)
    lam = ops.eigen('-fullGenLapack', 6)
    T = 2 * np.pi / np.sqrt(np.array(lam))
    modes = []
    R = np.hypot(nx * Lx, ny * Ly) / np.sqrt(12)       # radius of gyration of the plan
    for md in range(1, 7):
        ux = sum(abs(ops.nodeEigenvector(master(k), md, 1)) for k in range(1, nst + 1))
        uy = sum(abs(ops.nodeEigenvector(master(k), md, 2)) for k in range(1, nst + 1))
        rz = sum(abs(ops.nodeEigenvector(master(k), md, 6)) for k in range(1, nst + 1)) * R
        tot = ux + uy + rz
        modes.append((ux / tot, uy / tot, rz / tot))
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for n, m in mass.items():
        ops.load(n, 0.0, 0.0, -m * g, 0.0, 0.0, 0.0)
    solve_static()
    ops.loadConst('-time', 0.0)
    loads = [(master(k), cm[k][1] * z[k]) for k in range(1, nst + 1)]
    s_ = sum(f for _, f in loads)
    loads = [(n, f / s_) for n, f in loads]
    d, V = pushover(master(nst), dof, loads, 2)
    rot = ops.nodeDisp(master(nst), 6)
    drifts = []
    for k in range(1, nst + 1):
        dk = ops.nodeDisp(master(k), dof) - (ops.nodeDisp(master(k - 1), dof) if k > 1 else 0.0)
        drifts.append(dk / (z[k] - z[k - 1]))
    return T, modes, cm, mass, nel, (d, V, rot, np.array(drifts))


ratio = check_orientation()
print(f'RESULT verification: hand deflection PL^3/3EI_strong / OpenSees 3D tip deflection = {ratio:.3f}  (1.00 means strong-axis bending is correct)')
T2, d2, V2, M2 = frame2d()
T3, modes, cm, mass3, nel, pushX = building3d(1)
_, _, _, _, _, pushY = building3d(2)
W3 = sum(mass3.values()) * g


def report_push(name, d, V, W):
    Vy, dy = bilinear(d, V)
    mu = d[-1] / dy if dy > 0 else 0
    print(f'RESULT {name}: max base shear = {V.max():.0f} kN (V/W = {V.max() / W:.3f}), '
          f'idealised yield Vy = {Vy:.0f} kN at roof disp {dy * 1000:.0f} mm, ductility to {P["drift_target"] * 100:.0f}% drift = {mu:.1f}')
    return Vy, dy


print(f'RESULT geometry: {nx}x{ny} bays ({Lx} x {Ly} m), {nst} storeys, H = {H:.1f} m, overhang {ov} m, terrace = {tb} bay(s) on the top storey')
print(f'RESULT 2D frame: T1, T2, T3 (s) = {", ".join(f"{v:.3f}" for v in T2)}; frame seismic weight = {M2 * g:.0f} kN')
Vy2, dy2 = report_push('2D pushover X', d2, V2, M2 * g)
print(f'RESULT 3D building: seismic weight = {W3:.0f} kN, elements = {nel}')
for i, (t_, (fx, fy_, fr)) in enumerate(zip(T3, modes), 1):
    kind = 'X' if fx > max(fy_, fr) else ('Y' if fy_ > max(fx, fr) else 'torsion')
    print(f'RESULT 3D mode {i}: T = {t_:.3f} s  ({kind}; X {fx * 100:.0f}%, Y {fy_ * 100:.0f}%, torsion {fr * 100:.0f}%)')
for k in (1, nst - 1, nst):
    e = cm[k][0] - np.array([(nx_at(k)) * Lx / 2, ny * Ly / 2])
    print(f'RESULT level {k}: centre of mass x = {cm[k][0][0]:.2f} m, y = {cm[k][0][1]:.2f} m (offset from plan centre {e[0]:.2f} m in X)')
dX, VX, rotX, drX = pushX
dY, VY, rotY, drY = pushY
VyX, dyX = report_push('3D pushover X', dX, VX, W3)
print(f'RESULT 3D pushover X: storey drift profile at target (%) = {", ".join(f"{v * 100:.2f}" for v in drX)}; '
      f'max/mean = {drX.max() / drX.mean():.2f}')
VyY, dyY = report_push('3D pushover Y', dY, VY, W3)
print(f'RESULT 3D pushover Y: storey drift profile at target (%) = {", ".join(f"{v * 100:.2f}" for v in drY)}')
edge = rotY * (nx * Lx / 2)
print(f'RESULT torsion under Y push: roof rotation = {rotY * 1000:.2f} mrad, extra edge displacement = {abs(edge) * 1000:.0f} mm '
      f'({abs(edge) / max(abs(dY[-1]), 1e-9) * 100:.0f}% of centre displacement); torsional irregularity if > 20% (ASCE 7 Type 1a)')
print(f'RESULT 2D vs 3D (X): {ny + 1} frame lines x 2D capacity = {V2.max() * (ny + 1):.0f} kN vs 3D {VX.max():.0f} kN '
      f'(edge frames carry half the mass of an interior frame, so the 2D model is conservative per unit weight)')

fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
ax[0].plot(d2 / H * 100, V2 / (M2 * g), lw=2, label='2D frame (X)')
ax[0].plot(dX / H * 100, VX / W3, lw=2, label='3D building (X)')
ax[0].plot(dY / H * 100, VY / W3, lw=2, ls='--', label='3D building (Y)')
ax[0].set_xlabel('roof drift (%)')
ax[0].set_ylabel('base shear / weight')
ax[0].set_title('Pushover curves')
ax[0].legend()
ax[0].grid(alpha=.3)
for k in range(nst + 1):
    xs = [0, nx_at(k) * Lx] if k > 0 else [0, nx * Lx]
    ax[1].plot(xs, [z[k]] * 2, 'k-', lw=1.5)
    if k > 0 and has_ov(k):
        ax[1].plot([nx * Lx, x_tip], [z[k]] * 2, 'r-', lw=2)
for i in range(nx + 1):
    top = nst if i <= nx - tb else nst - 1
    ax[1].plot([i * Lx] * 2, [0, z[top]], 'k-', lw=1.5)
ax[1].fill_between([(nx - tb) * Lx, x_tip], z[nst - 1], z[nst - 1] + 0.25, color='green', alpha=.5, label='roof terrace')
ax[1].plot([], [], 'r-', lw=2, label='overhang')
ax[1].set_aspect('equal')
ax[1].set_title('Elevation (X)')
ax[1].legend(loc='upper right', fontsize=8)
plt.tight_layout()
plt.savefig('figs/ex_frame3d_parametric.png', dpi=200)
