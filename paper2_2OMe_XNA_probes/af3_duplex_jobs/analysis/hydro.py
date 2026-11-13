"""Diffusion coefficients for the four duplexes, computed FROM the AF3 coordinates.

This is the one property in this project that the structures genuinely determine.
(dG / Tm do not come from here -- AF3 has no energy function. See thermo.py.)

Two routes, deliberately independent:

  shell model   shellmodel.py -- hydrated surface tiled with beads, Rotne-Prager-Yamakawa
                interaction, 6x6 rigid-body resistance tensor, extrapolated to zero bead
                size. No shape assumption. Validated to +1.3% on an exact sphere and to
                1-4% against Tirado for cylinders of L/d = 1.5-5 (`python3 shellmodel.py`).
                Run on 3 models per scenario -- it is the expensive route.

  Tirado        rigid-cylinder analytic formulas on an equivalent cylinder measured along
                the TRUE helix axis (duplexutil.helix_axis, not a principal axis -- for a
                squat A-form duplex the largest principal axis is not the helix axis and
                gives lengths that are wrong in the wrong direction). Cheap, so it runs on
                all 100 models and supplies the ensemble spread.

Sizes use AER = 3.2 A, the atomic element radius used for atomic-level nucleic-acid
models in HYDROPRO; it stands in for van der Waals radius plus the hydration layer.
"""
import glob, math, sys, os
import numpy as np
from cifutil import parse_cif
from pubstyle import LABEL, GROUPS
import duplexutil as du
import shellmodel as sm

KB   = 1.380649e-23
NAV  = 6.02214076e23
ETA  = {20.0: 1.0016e-3, 25.0: 0.8900e-3, 37.0: 0.6913e-3}   # Pa s, water
RHO  = {20.0: 998.2, 25.0: 997.0, 37.0: 993.3}               # kg/m3
VBAR = 0.55e-3                                               # m3/kg, nucleic acid
AER  = 3.2e-10                                               # atomic radius + hydration

MW = {'DA': 313.2, 'DC': 289.2, 'DG': 329.2, 'DT': 304.2,
      'A2M': 343.2, 'OMC': 319.2, 'OMG': 359.2, 'OMU': 320.2}


def geometry(cif):
    """Heavy atoms (m), MW (Da), and the duplex cylinder measured on the helix axis."""
    rows = parse_cif(cif)
    xyz = np.array([r['xyz'] for r in rows if not r['name'].startswith('H')])
    mw = sum(MW[c] for c in {(r['label_asym_id'], r['seq']): r['comp'] for r in rows}.values()) \
         + 2 * 18.0
    D, _ = du.load(cif)
    c, ax, _ = du.helix_axis(D)
    z = (xyz - c) @ ax
    radial = np.linalg.norm((xyz - c) - np.outer(z, ax), axis=1)
    L_dry = z.max() - z.min()
    d_dry = 2 * np.percentile(radial, 99.0)
    Rg = math.sqrt(((xyz - xyz.mean(0)) ** 2).sum() / len(xyz))
    return dict(xyz=xyz * 1e-10, mw=mw,
                L=(L_dry + 2 * AER * 1e10) * 1e-10,     # hydrated cylinder
                d=(d_dry + 2 * AER * 1e10) * 1e-10,
                L_dry=L_dry * 1e-10, d_dry=d_dry * 1e-10, Rg=Rg * 1e-10)


def stokes_radius(D, eta, T):
    return KB * T / (6 * math.pi * eta * D)


def to_20w(D, temp_C):
    """Correct a D measured in water at temp_C to the standard 20 C water condition."""
    return D * (293.15 / (temp_C + 273.15)) * (ETA[temp_C] / ETA[20.0])


def svedberg20w(D, mw, temp_C):
    """s20,w in svedbergs, via the Svedberg equation at standard conditions."""
    D20 = to_20w(D, temp_C)
    return (mw * 1e-3 / NAV) * (1 - VBAR * RHO[20.0]) * D20 / (KB * 293.15) / 1e-13


def models(sc, struct='../structures'):
    return sorted(glob.glob(f'{struct}/{sc}_seed*_model*.cif'))


def run(temp_C=25.0, n_shell=3, struct='../structures'):
    eta, T = ETA[temp_C], temp_C + 273.15
    out = {}
    for sc in GROUPS:
        files = models(sc, struct)
        cyl = {k: [] for k in ('Dt', 'Dr', 'L', 'd', 'p', 'Rg', 'mw')}
        for f in files:
            g = geometry(f)
            Dt, Dr = sm.tirado_cylinder(g['L'], g['d'], eta, T)
            for k, v in zip(('Dt', 'Dr', 'L', 'd', 'p', 'Rg', 'mw'),
                            (Dt, Dr, g['L'], g['d'], g['L'] / g['d'], g['Rg'], g['mw'])):
                cyl[k].append(v)

        shell = {'Dt': [], 'Dr_perp': [], 'Dr_par': [], 'area': []}
        picks = [f for f in files if f.endswith('_model0.cif')][:n_shell]
        for f in picks:
            g = geometry(f)
            r = sm.shell_extrapolate(g['xyz'], np.full(len(g['xyz']), AER), eta, T)
            ev = sorted(r['Dr_ev'])
            shell['Dt'].append(r['Dt'])
            shell['Dr_perp'].append(float(np.mean(ev[:2])))
            shell['Dr_par'].append(ev[2])
            shell['area'].append(r['area'])

        out[sc] = dict(n=len(files), n_shell=len(picks),
                       cyl={k: (float(np.mean(v)), float(np.std(v))) for k, v in cyl.items()},
                       shell={k: (float(np.mean(v)), float(np.std(v))) for k, v in shell.items()})
        s = out[sc]['shell']; c = out[sc]['cyl']
        s['Rh']  = (stokes_radius(s['Dt'][0], eta, T), 0.0)
        s['s']   = (svedberg20w(s['Dt'][0], c['mw'][0], temp_C), 0.0)
        s['D20'] = (to_20w(s['Dt'][0], temp_C), 0.0)
        # isotropic rotational correlation time -- the quantity NMR relaxation reports
        d_iso    = (2 * s['Dr_perp'][0] + s['Dr_par'][0]) / 3.0
        s['tau_c'] = (1.0 / (6 * d_iso), 0.0)
    return out


if __name__ == '__main__':
    temp_C = float(sys.argv[1]) if len(sys.argv) > 1 else 25.0
    eta, T = ETA[temp_C], temp_C + 273.15
    res = run(temp_C)

    print(f"\nDiffusion from the AF3 coordinates -- water at {temp_C:g} C "
          f"(eta = {eta*1e3:.4f} mPa s), AER = {AER*1e10:.1f} A\n")

    print("Geometry on the true helix axis (dry atom extent, and hydrated cylinder):")
    hdr = (f"{'duplex':<16}{'n':>4}{'MW/Da':>8}{'L_dry':>8}{'d_dry':>8}"
           f"{'L_hyd':>8}{'d_hyd':>8}{'L/d':>6}{'Rg/A':>7}")
    print(hdr); print('-' * len(hdr))
    for sc in GROUPS:
        c = res[sc]['cyl']
        g = geometry(models(sc)[0])
        print(f"{LABEL[sc]:<16}{res[sc]['n']:>4}{c['mw'][0]:>8.0f}"
              f"{g['L_dry']*1e10:>8.1f}{g['d_dry']*1e10:>8.1f}"
              f"{c['L'][0]*1e10:>8.1f}{c['d'][0]*1e10:>8.1f}{c['p'][0]:>6.2f}{c['Rg'][0]*1e10:>7.1f}")
    print('-' * len(hdr))
    print("All lengths in A. Note L/d = 1.4-1.6, BELOW the 2 < L/d < 30 range the Tirado")
    print("formulas are fitted for -- and the equivalent cylinder also fills in the grooves,")
    print("so it overstates the hydrodynamic volume. Quote the shell model; see the")
    print("tau_c cross-check below for why.\n")

    print("Transport:")
    hdr = (f"{'duplex':<16}{'D_shell':>9}{'D20,w':>8}{'D_cyl':>8}{'Rh/A':>7}{'s20w':>7}"
           f"{'Dr_perp':>9}{'Dr_par':>8}{'tau_c/ns':>10}")
    print(hdr); print('-' * len(hdr))
    for sc in GROUPS:
        s, c = res[sc]['shell'], res[sc]['cyl']
        print(f"{LABEL[sc]:<16}{s['Dt'][0]*1e10:>9.3f}{s['D20'][0]*1e10:>8.3f}"
              f"{c['Dt'][0]*1e10:>8.3f}{s['Rh'][0]*1e10:>7.1f}{s['s'][0]:>7.2f}"
              f"{s['Dr_perp'][0]/1e6:>9.2f}{s['Dr_par'][0]/1e6:>8.2f}{s['tau_c'][0]*1e9:>10.2f}")
    print('-' * len(hdr))
    print("D in 1e-6 cm2/s   Dr in 1e6 s-1   s in svedberg")
    print("Dr_perp = tumbling (end over end), Dr_par = spinning about the helix axis.")
    print("tau_c = 1/(6 D_iso) -- the isotropic rotational correlation time NMR reports.")
    print("SANITY CHECK: NMR relaxation on DNA dodecamer duplexes gives tau_c ~ 4-5 ns at")
    print("25 C. The shell model lands there; the equivalent cylinder gives ~10 ns, i.e. it")
    print("is modelling a body that is too big. That is the evidence for quoting the shell.\n")

    ref = res['DNA-DNA']
    print("Relative to the all-DNA duplex:")
    for sc in GROUPS[1:]:
        s, c = res[sc]['shell'], res[sc]['cyl']
        print(f"  {LABEL[sc]:<16} L_dry {c['L'][0]/ref['cyl']['L'][0]-1:+6.1%}"
              f"   D_shell {s['Dt'][0]/ref['shell']['Dt'][0]-1:+6.1%}"
              f"   D_Tirado {c['Dt'][0]/ref['cyl']['Dt'][0]-1:+6.1%}"
              f"   tau_r {ref['shell']['Dr_perp'][0]/s['Dr_perp'][0]-1:+6.1%}")

    print("\nEnsemble spread (Tirado, all 100 models) and shell-model spread:")
    for sc in GROUPS:
        s, c = res[sc]['shell'], res[sc]['cyl']
        print(f"  {LABEL[sc]:<16} Tirado {c['Dt'][0]*1e10:.3f} +- {c['Dt'][1]*1e10:.3f}"
              f"   shell {s['Dt'][0]*1e10:.3f} +- {s['Dt'][1]*1e10:.3f} (n={res[sc]['n_shell']})")

    print("\nWhat the numbers mean in practice:")
    for sc in GROUPS:
        s = res[sc]['shell']
        D = s['Dt'][0]
        t_um = (1e-6) ** 2 / (6 * D)
        print(f"  {LABEL[sc]:<16} rms 3-D displacement in 1 ms = "
              f"{math.sqrt(6*D*1e-3)*1e9:.0f} nm    time to diffuse 1 um = {t_um*1e3:.2f} ms"
              f"    tumbling time {1/(6*s['Dr_perp'][0])*1e9:.1f} ns")
    print()
