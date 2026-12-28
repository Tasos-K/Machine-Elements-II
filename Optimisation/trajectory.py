"""Trajectories of Project___V10.m, in SI units.

u = t/T, legs = RL, RR, FL, FR. The first two cases use the orthonormal
frame of the supporting plane. Cases 3 and 4 use the world frame.
omega and alpha are the first and second time derivatives of (phi, psi),
not components of the angular velocity vector.
"""
from functools import lru_cache

import numpy as np


PHASE = np.array([0., .5, .25, .75])
SIDE = np.array([1., -1., 1., -1.])
FRONT = np.array([-1., -1., 1., 1.])
CYCLES = {1: 1, 2: 1, 3: 10, 4: 15}
TERRAIN = {
    3: ((-1.50, 1., 2.80, 6.40), (0., .20, 0.)),
    4: ((-1.50, 1., 1.40, 1.80, 2.20, 3.60, 4., 4.40, 4.80, 9.),
        (0., .20, .40, .60, .80, .60, .40, .20, 0.)),
}
PAD, STEP, XC, SMOOTH = .03, .4, -.04, .22
KNOTS = np.array([0., .037890179, .075780358, .197592485, .223796243, .25, 1.])
CX = np.array([
    [0, -.019863015, .324921884, -6.858964925, -2.811440914, .75],
    [-.75, .822677848, -12.82669949, 96.24455593, 41.98729097, -.75],
    [0, -41.50621331, 138.611402, -413.3896281, -170.9491639, 0],
    [84.95832981, 450.1031995, -342.1760514, 589.0351893, 227.9322185, 0],
])
CZ = np.array([
    [0, .029384439, -.11048263, -5.199932299, 7.670240608, 0],
    [0, -2.32654791, 3.210522889, 80.48243425, -92.04288729, 0],
    [0, 61.4023999, -11.66496172, -402.732017, 368.1715492, 0],
    [216.3860701, -323.7926049, -2.392866033, 657.3269857, -490.8953989, 0],
])


def event_phases(case):
    """Normalized instants where a support or trajectory branch can change."""
    n = CYCLES[case]
    offsets = KNOTS[:-1] if case < 3 else np.array([0., PAD, .25-PAD])
    events = np.arange(4*n)[:, None] * .25 + offsets
    return np.unique(np.r_[events.ravel(), float(n)])


def sample_phases(case, per_cycle):
    """Uniform grid supplemented by both one-sided limits at transitions."""
    n = CYCLES[case]
    if per_cycle < 1 or int(per_cycle) != per_cycle:
        raise ValueError("per_cycle must be a positive integer")
    grid = np.linspace(0., n, n * int(per_cycle) + 1)
    events = event_phases(case)
    return np.unique(np.round(np.r_[grid, events, events[1:]-1e-8,
                                     events[:-1]+1e-8], 13))


def _poly(coeff, idx, u, scale, T):
    a, b, c, d = coeff[:, idx]
    return (scale * (a + u*(b + u*(c + u*d))),
            (scale/T) * (b + u*(2*c + 3*d*u)),
            (scale/T**2) * (2*c + 6*d*u))


def _plane(case, hips, h, T, u):
    if case == 1:
        S, zscale, trim, slope = .75, 1., -.00128, 0.
    else:
        S, zscale, trim, slope = .48, .65, -.00529, np.pi/12
    w = 2*np.pi/T
    sa = np.sin(2*np.pi*u)
    ca = np.cos(2*np.pi*u)
    zero = np.zeros_like(u)
    body = np.column_stack((S*u, -.05*sa, zero+h))
    vel = np.column_stack((zero + S/T, -.05*w*ca, zero))
    acc = np.column_stack((zero, .05*w*w*sa, zero))

    rel = np.mod(u[:, None] - PHASE + 1e-12, 1.)
    idx = np.searchsorted(KNOTS[1:-1], rel, side="right")
    foot = np.empty((len(u), 4, 3))
    dfoot = np.zeros_like(foot)
    ddfoot = np.zeros_like(foot)
    foot[..., 0], dfoot[..., 0], ddfoot[..., 0] = _poly(CX, idx, rel, S/.75, T)
    foot[..., 2], dfoot[..., 2], ddfoot[..., 2] = _poly(CZ, idx, rel, zscale, T)
    foot[..., 0] += (S*u[:, None] + hips[:, 0] - .375*S + trim - h*np.tan(slope))
    foot[..., 1] = hips[:, 1] + .1*SIDE
    dfoot[..., 0] += S/T
    return dict(body=body, vel=vel, acc=acc, angle=np.zeros((len(u), 2)),
                omega=np.zeros((len(u), 2)), alpha=np.zeros((len(u), 2)),
                foot=foot, dfoot=dfoot, ddfoot=ddfoot, stance=rel >= .25,
                hips=hips, edges=np.empty(0), levels=np.empty(0))


def _smooth(x, risers, dz, second=False):
    """Smoothed terrain and its spatial derivatives, V10 (77)-(79)."""
    t = np.tanh((x[:, None] - risers) / SMOOTH)
    z = ((1+t) * (.5*dz)).sum(axis=1)
    v = (1-t*t) * (.5*dz/SMOOTH)
    if second:
        return z, v.sum(axis=1), (-2/SMOOTH)*(v*t).sum(axis=1)
    return z, v.sum(axis=1)


def _body(u, L, h, T, edges, levels):
    x = STEP*u
    dx = STEP/T
    sa, ca = np.sin(2*np.pi*u), np.cos(2*np.pi*u)
    k, w = 2.3, 2*np.pi/T
    amp = .080 / np.tanh(k)
    th = np.tanh(k*sa)
    sc2 = 1-th*th
    y = -amp*th
    dy = -amp*k*w*sc2*ca
    ddy = amp*k*w*w*sc2*(2*k*th*ca*ca + sa)
    roll = np.deg2rad(1.5)
    phi, dphi, ddphi = roll*sa, roll*w*ca, -roll*w*w*sa

    # Independent Newton solves, avoiding any dependence on the grid ordering.
    risers, dz = edges[1:-1], np.diff(levels)
    psi = np.zeros_like(u)
    base = x + XC
    for _ in range(20):
        off = .5*L*np.cos(psi)
        zf, pf = _smooth(base+off, risers, dz)
        zr, pr = _smooth(base-off, risers, dz)
        step = (L*np.sin(psi) + zr - zf) / (2*off + .5*L*np.sin(psi)*(pr+pf))
        psi -= step
        if np.max(np.abs(step)) < 1e-12:
            break
    else:
        raise ValueError("Pitch equation did not converge")
    ls, lc = L*np.sin(psi), L*np.cos(psi)
    zf, pf, ff = _smooth(base+.5*lc, risers, dz, True)
    zr, pr, rr = _smooth(base-.5*lc, risers, dz, True)
    den = lc + .5*ls*(pf+pr)
    if np.min(den) < 1e-8 or np.max(np.abs(ls+zr-zf)) > 1e-10:
        raise ValueError("Invalid pitch on stairs")
    dpsi = dx * (pf-pr) / den
    dxf, dxr = dx-.5*ls*dpsi, dx+.5*ls*dpsi
    ddpsi = (ff*dxf*dxf - rr*dxr*dxr +
             dpsi*dpsi*(ls-.5*lc*(pf+pr))) / den
    ddxr = .5*(lc*dpsi*dpsi + ls*ddpsi)

    # Smooth body elevation on descent.
    r = np.sqrt(psi*psi + .08**2)
    b = .025 / (2*.45)
    bp = b*(psi/r-1)
    z = .5*(zf+zr) + h + b*(r-psi)
    vz = .5*(pf*dxf + pr*dxr) + bp*dpsi
    az = (.5*(ff*dxf*dxf + rr*dxr*dxr + (pr-pf)*ddxr) +
          b*.08**2/r**3*dpsi*dpsi + bp*ddpsi)
    return dict(body=np.column_stack((x, y, z)),
                vel=np.column_stack((np.full_like(u, dx), dy, vz)),
                acc=np.column_stack((np.zeros_like(u), ddy, az)),
                angle=np.column_stack((phi, psi)),
                omega=np.column_stack((dphi, dpsi)),
                alpha=np.column_stack((ddphi, ddpsi)))


def _snap(x, prev, risers, levels):
    # Apply the original guards in edge order. Comparisons at a decimal
    # boundary are rounded only at sub-picometre resolution.
    for i, xr in enumerate(risers):
        delta = round(x - xr, 13)
        if levels[i+1] > levels[i]+.01:
            if -.08 < delta < .09:
                before = delta < 0 and round(xr-.08-prev, 13) >= .22
                x = xr-.08 if before else xr+.09
        elif levels[i+1] < levels[i]-.01:
            near = i+1 < len(risers) and risers[i+1]-xr < .50
            guard = .34 if near else .38
            if -.06 < delta < guard:
                before = delta <= .16 and round(xr-.06-prev, 13) >= .20
                x = xr-.06 if before else xr+guard
    return x


def _control(x0, z0, x1, z1, risers):
    dx = x1-x0
    if z1 > z0+.01:
        return ((x0, x0, x0+.15*dx, x0+.55*dx, x0+.90*dx, x1),
                (z0, z1, z1+.09, z1+.09, z1+.035, z1))
    if z1 < z0-.01:
        xr = next((v for v in reversed(risers) if x0 < v < x1), .5*(x0+x1))
        mid = min(x1, max(xr+.08, x0+.72*dx))
        return ((x0, x0+.25*dx, mid, x1, x1, x1),
                (z0, z0+.065, z0+.065, z0+.4*.065, .5*(z0+z1), z1))
    return ((x0, x0+.15*dx, x0+.35*dx, x0+.65*dx, x0+.85*dx, x1),
            (z0, z0+.06, z0+.06, z0+.06, z0+.06, z1))


@lru_cache(maxsize=96)
def _landings(case, L):
    n = CYCLES[case]
    edges, levels = TERRAIN[case]
    risers = edges[1:-1]
    x = np.empty((n+1, 4))
    for i, phase in enumerate(PHASE):
        prev = -np.inf
        for m in range(-1, n):
            desired = STEP*(m+float(phase)+.25) + float(FRONT[i])*.5*L + XC + .375*STEP
            prev = _snap(desired, prev, risers, levels)
            x[m+1, i] = prev
    z = np.asarray(levels)[np.searchsorted(risers, x, side="right")]
    ctrl = np.empty((n, 4, 2, 6))
    for m in range(n):
        for i in range(4):
            ctrl[m, i] = _control(x[m, i], z[m, i], x[m+1, i], z[m+1, i], risers)
    return x, z, ctrl, 5*np.diff(ctrl, axis=-1), 20*np.diff(ctrl, n=2, axis=-1)


def _bezier(s, tsw, ctrl, dctrl, ddctrl):
    """Quintic Bézier with quintic phase law and analytic time derivatives."""
    t = s*s*s*(10 + s*(-15+6*s))
    v = 1-t
    dt = 30*s*s*(1-s)**2 / tsw
    ddt = 60*s*(1-s)*(1-2*s) / tsw**2
    b3 = np.array((v**3, 3*v*v*t, 3*v*t*t, t**3))
    b4 = np.array((v**4, 4*v**3*t, 6*v*v*t*t, 4*v*t**3, t**4))
    b5 = np.array((v**5, 5*v**4*t, 10*v**3*t*t, 10*v*v*t**3, 5*v*t**4, t**5))
    p = np.einsum("nik,kn->ni", ctrl, b5)
    dp = np.einsum("nik,kn->ni", dctrl, b4)
    ddp = np.einsum("nik,kn->ni", ddctrl, b3)
    return p, dp*dt[:, None], ddp*(dt*dt)[:, None] + dp*ddt[:, None]


def _stairs(case, hips, L, h, T, u):
    edges, levels = map(np.asarray, TERRAIN[case])
    out = _body(u, L, h, T, edges, levels)
    n = CYCLES[case]
    x, z, ctrl, dctrl, ddctrl = _landings(case, float(L))
    phase = u[:, None] - PHASE
    m = np.floor(phase).astype(int)
    rel = phase - m
    # Make the original half-open intervals stable at decimal boundaries.
    lo, hi = PAD, .25-PAD
    swing = (m >= 0) & (m < n) & (rel >= lo-1e-13) & (rel < hi-1e-13)
    idx = np.clip(m + (rel >= hi-1e-13), 0, n)
    leg = np.arange(4)
    foot = np.empty((len(u), 4, 3))
    foot[..., 0] = x[idx, leg]
    foot[..., 1] = hips[:, 1] + .1*SIDE
    foot[..., 2] = z[idx, leg]
    dfoot = np.zeros_like(foot)
    ddfoot = np.zeros_like(foot)
    j, i = np.nonzero(swing)
    cyc = m[j, i]
    s = np.clip((rel[j, i]-lo)/(hi-lo), 0, 1)
    path = _bezier(s, T*(hi-lo), ctrl[cyc, i], dctrl[cyc, i], ddctrl[cyc, i])
    for array, value in zip((foot, dfoot, ddfoot), path):
        array[j, i, 0] = value[:, 0]
        array[j, i, 2] = value[:, 1]
    out.update(foot=foot, dfoot=dfoot, ddfoot=ddfoot, stance=~swing,
               hips=hips, edges=edges, levels=levels)
    return out


def trajectory(case, L, W, h, T, u):
    """Evaluate the selected V10 motion for normalized times u = t/T."""
    u = np.asarray(u, dtype=float)
    if case not in CYCLES or not (np.all(np.isfinite([L, W, h, T])) and min(L, W, h, T) > 0):
        raise ValueError("Invalid case or geometry or period")
    if (u.ndim != 1 or not u.size or not np.isfinite(u).all()
            or u.min() < -1e-10 or u.max() > CYCLES[case]+1e-10):
        raise ValueError("u must be a finite vector in [0, number of cycles]")
    hips = np.column_stack((.5*L*FRONT, .5*W*SIDE, np.zeros(4)))
    if case < 3:
        return _plane(case, hips, h, T, u)
    return _stairs(case, hips, L, h, T, u)
