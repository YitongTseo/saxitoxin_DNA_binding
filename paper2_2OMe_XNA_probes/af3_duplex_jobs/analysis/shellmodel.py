"""Rigid-body hydrodynamics by the shell (bead) method -- a from-scratch HYDROPRO.

Garcia de la Torre & Bloomfield, Q. Rev. Biophys. 14:81 (1981);
Garcia de la Torre, Huertas & Carrasco, Biophys. J. 78:719 (2000).

Method
------
1. The hydrated molecular surface is tiled with N non-overlapping beads of radius s.
2. Bead-bead hydrodynamic interaction -> Rotne-Prager-Yamakawa mobility supermatrix M
   (3N x 3N). Inverting it gives the friction supermatrix zeta.
3. zeta is contracted with the rigid-body constraint u_i = v + omega x r_i to give the
   6x6 resistance tensor Xi; D = kT Xi^-1.
4. Transport properties are computed for several s and extrapolated linearly to s -> 0,
   which is where the shell model converges on the true smooth-surface answer.

validate() checks the whole pipeline against two analytic cases (sphere, cylinder).
"""
import math
import numpy as np

KB = 1.380649e-23


# ------------------------------------------------------------------ surface tiling
def _fib_sphere(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = math.pi * (1 + 5 ** 0.5) * i
    return np.column_stack([np.cos(theta) * np.sin(phi),
                            np.sin(theta) * np.sin(phi), np.cos(phi)])


def sas_points(xyz, radii, dots=300):
    """Solvent-accessible surface point cloud + area, by Shrake-Rupley."""
    u = _fib_sphere(dots)
    pts, area = [], 0.0
    for i, (c, r) in enumerate(zip(xyz, radii)):
        p = c + r * u
        d = np.linalg.norm(p[:, None, :] - xyz[None, :, :], axis=-1)
        d[:, i] = np.inf
        keep = (d >= radii[None, :] - 1e-12).all(axis=1)
        if keep.any():
            pts.append(p[keep])
        area += 4 * math.pi * r ** 2 * keep.sum() / dots
    return np.vstack(pts), area


def farthest_point_sample(pts, n, seed=0):
    """Evenly spread n points over a cloud (greedy farthest-point)."""
    if n >= len(pts):
        return pts
    rng = np.random.default_rng(seed)
    idx = [int(rng.integers(len(pts)))]
    d = np.linalg.norm(pts - pts[idx[0]], axis=1)
    for _ in range(n - 1):
        j = int(np.argmax(d))
        idx.append(j)
        d = np.minimum(d, np.linalg.norm(pts - pts[j], axis=1))
    return pts[idx]


# ---------------------------------------------------------------------- the solver
def rpy_mobility(pos, s, eta):
    """Rotne-Prager-Yamakawa mobility supermatrix, 3N x 3N."""
    N = len(pos)
    dvec = pos[:, None, :] - pos[None, :, :]
    r = np.linalg.norm(dvec, axis=-1)
    np.fill_diagonal(r, 1.0)
    rh = dvec / r[..., None]
    outer = rh[..., :, None] * rh[..., None, :]                      # (N,N,3,3)
    I3 = np.eye(3)

    far = r >= 2 * s
    A = np.where(far, 1.0 / (8 * math.pi * eta * r), 0.0)
    Tfar = A[..., None, None] * (I3 + outer + (2 * s ** 2 / (3 * r ** 2))[..., None, None]
                                 * (I3 - 3 * outer))
    B = 1.0 / (6 * math.pi * eta * s)
    Tnear = B * ((1 - 9 * r / (32 * s))[..., None, None] * I3
                 + (3 * r / (32 * s))[..., None, None] * outer)
    T = np.where(far[..., None, None], Tfar, Tnear)
    for i in range(N):
        T[i, i] = I3 / (6 * math.pi * eta * s)
    return T.transpose(0, 2, 1, 3).reshape(3 * N, 3 * N)


def _skew(v):
    x, y, z = v
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def resistance_tensor(pos, s, eta):
    """6x6 rigid-body resistance tensor about the bead centroid."""
    N = len(pos)
    pos = pos - pos.mean(0)
    zeta = np.linalg.inv(rpy_mobility(pos, s, eta)).reshape(N, 3, N, 3).transpose(0, 2, 1, 3)
    A = np.array([_skew(p) for p in pos])                            # A_i x = r_i x x

    Xtt = zeta.sum(axis=(0, 1))
    Xtr = -np.einsum('ijab,jbc->ac', zeta, A)
    Xrt = np.einsum('iab,ijbc->ac', A, zeta)
    Xrr = -np.einsum('iab,ijbc,jcd->ad', A, zeta, A)
    return np.block([[Xtt, Xtr], [Xrt, Xrr]])


def transport(pos, s, eta, T):
    """(D_trans m2/s, D_rot_mean 1/s, D_rot eigenvalues) about the centroid."""
    D = KB * T * np.linalg.inv(resistance_tensor(pos, s, eta))
    Dt = np.trace(D[:3, :3]) / 3.0
    Drr = D[3:, 3:]
    ev = np.sort(np.linalg.eigvalsh((Drr + Drr.T) / 2))
    return Dt, ev.mean(), ev


def shell_extrapolate(xyz, radii, eta, T, sigmas=(2.6, 2.1, 1.7, 1.4), dots=300,
                      nmax=1400, verbose=False):
    """Shell model at several bead radii, extrapolated to s -> 0.

    xyz/radii in METRES; sigmas in ANGSTROM (they are a numerical knob, not physics).
    """
    cloud, area = sas_points(xyz, radii, dots)
    rows = []
    for sA in sigmas:
        s = sA * 1e-10
        n = int(np.clip(round(area / (math.pi * s ** 2)), 60, nmax))
        pos = farthest_point_sample(cloud, n)
        Dt, Dr, ev = transport(pos, s, eta, T)
        rows.append((sA, n, Dt, Dr, ev))
        if verbose:
            print(f"    s={sA:.2f} A  N={n:5d}  Dt={Dt*1e10:.3f}  Dr={Dr/1e6:.2f}")
    S = np.array([r[0] for r in rows])
    fit = lambda y: np.polyfit(S, np.array(y), 1)[1]                 # intercept at s=0
    return dict(Dt=fit([r[2] for r in rows]), Dr=fit([r[3] for r in rows]),
                Dr_ev=[fit([r[4][k] for r in rows]) for k in range(3)],
                area=area, rows=rows)


# ---------------------------------------------------------------------- validation
def tirado_cylinder(L, d, eta, T):
    p = L / d
    nu = 0.312 + 0.565 / p - 0.100 / p ** 2
    dp = -0.662 + 0.917 / p - 0.050 / p ** 2
    return (KB * T / (3 * math.pi * eta * L) * (math.log(p) + nu),
            3 * KB * T / (math.pi * eta * L ** 3) * (math.log(p) + dp))


def cylinder_cloud(L, d, npts=20000):
    """Point cloud on the surface of a FLAT-ENDED cylinder (for validation)."""
    R = d / 2
    a_side = 2 * math.pi * R * L
    a_cap = 2 * math.pi * R ** 2
    n_side = int(npts * a_side / (a_side + a_cap))
    rng = np.random.default_rng(0)
    th = rng.uniform(0, 2 * math.pi, n_side)
    z = rng.uniform(-L / 2, L / 2, n_side)
    side = np.column_stack([R * np.cos(th), R * np.sin(th), z])
    n_cap = npts - n_side
    th = rng.uniform(0, 2 * math.pi, n_cap)
    rr = R * np.sqrt(rng.uniform(0, 1, n_cap))
    zz = np.where(rng.uniform(size=n_cap) < 0.5, -L / 2, L / 2)
    cap = np.column_stack([rr * np.cos(th), rr * np.sin(th), zz])
    return np.vstack([side, cap]), a_side + 2 * a_cap


def shell_from_cloud(cloud, area, eta, T, sigmas=(2.6, 2.1, 1.7, 1.4), nmax=1400):
    rows = []
    for sA in sigmas:
        s = sA * 1e-10
        n = int(np.clip(round(area / (math.pi * s ** 2)), 60, nmax))
        Dt, Dr, ev = transport(farthest_point_sample(cloud, n), s, eta, T)
        rows.append((sA, Dt, Dr, ev))
    S = np.array([r[0] for r in rows])
    fit = lambda y: np.polyfit(S, np.array(y), 1)[1]
    return dict(Dt=fit([r[1] for r in rows]),
                Dr_ev=[fit([r[3][k] for r in rows]) for k in range(3)])


def validate(eta=0.890e-3, T=298.15):
    print("shell-model validation (sigma -> 0 extrapolation)\n")

    # --- 1. sphere, R = 20 A. Exact: D = kT/(6 pi eta R)
    R = 20e-10
    xyz = np.zeros((1, 3)); radii = np.array([R])
    r = shell_extrapolate(xyz, radii, eta, T)
    exact_t = KB * T / (6 * math.pi * eta * R)
    exact_r = KB * T / (8 * math.pi * eta * R ** 3)
    print(f"  sphere R=20 A   Dt {r['Dt']*1e10:7.3f} vs exact {exact_t*1e10:7.3f}"
          f"   ({r['Dt']/exact_t-1:+.1%})")
    print(f"                  Dr {r['Dr']/1e6:7.2f} vs exact {exact_r/1e6:7.2f}"
          f"   ({r['Dr']/exact_r-1:+.1%})")

    # --- 2. cylinder L/d = 5, built from overlapping spheres along an axis
    L, d = 100e-10, 20e-10
    rad = d / 2
    nz = 60
    z = np.linspace(-(L / 2 - rad), (L / 2 - rad), nz)
    xyz = np.column_stack([np.zeros(nz), np.zeros(nz), z])
    radii = np.full(nz, rad)
    r = shell_extrapolate(xyz, radii, eta, T)
    tt, tr = tirado_cylinder(L, d, eta, T)
    print(f"\n  cylinder L/d=5  Dt {r['Dt']*1e10:7.3f} vs Tirado {tt*1e10:7.3f}"
          f"   ({r['Dt']/tt-1:+.1%})")
    print(f"                  Dr_perp {min(r['Dr_ev'][:2])/1e6:7.2f} vs Tirado "
          f"{tr/1e6:7.2f}   ({min(r['Dr_ev'][:2])/tr-1:+.1%})")
    # --- 3. flat-ended cylinders tiled directly -- the clean test against Tirado
    print("\n  flat-ended cylinders, shell tiled directly on the surface:")
    print(f"    {'L/d':>5} {'Dt shell':>9} {'Dt Tirado':>10} {'err':>7}"
          f"   {'Dr_perp shell':>13} {'Tirado':>8} {'err':>7}")
    for L_A, d_A in ((100, 20), (80, 20), (60, 24), (46, 30)):
        L, d = L_A * 1e-10, d_A * 1e-10
        cl, ar = cylinder_cloud(L, d)
        r = shell_from_cloud(cl, ar, eta, T)
        tt, tr = tirado_cylinder(L, d, eta, T)
        dp = min(r['Dr_ev'][:2])
        print(f"    {L/d:>5.2f} {r['Dt']*1e10:>9.3f} {tt*1e10:>10.3f} {r['Dt']/tt-1:>+7.1%}"
              f"   {dp/1e6:>13.2f} {tr/1e6:>8.2f} {dp/tr-1:>+7.1%}")

    print("\n  Dt in 1e-6 cm2/s, Dr in 1e6 s-1.")
    print("  (the spherocylinder is capped, so it is slightly longer than a flat-ended")
    print("   cylinder of the same L -- a few % low on Dt is expected here.)\n")


if __name__ == '__main__':
    validate()
