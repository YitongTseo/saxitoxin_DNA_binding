"""Nearest-neighbour thermodynamics for the four ON1:ON2 duplexes.

IMPORTANT — this does NOT use the AF3 structures. AlphaFold 3 has no energy function;
pLDDT is a geometric confidence, not a stability. Everything here comes from published
nearest-neighbour (NN) parameter sets applied to the SEQUENCE. The structures enter only
in hydro.py (diffusion), where geometry really is the input.

Parameter provenance
--------------------
DNA:DNA        SantaLucia (1998) PNAS 95:1460 -- unified NN set. Well established,
               +-1-2 C on Tm for a well-behaved 12-mer. TRUST THIS ONE.
2'-OMe:DNA     No complete published NN set exists. Modelled as an RNA:DNA hybrid
               (Sugimoto et al. 1995 Biochemistry 34:11211) plus a per-substitution
               2'-OMe increment. ESTIMATE, +-3-5 C.
2'-OMe:2'-OMe  Modelled as RNA:RNA (Xia et al. 1998 Biochemistry 37:14719) plus a
               2'-OMe increment. ESTIMATE, +-3-5 C.

The 2'-OMe and T->U increments below are the tunable, arguable part of this calculation.
They are collected in one place on purpose -- edit them, and rerun.
"""
import math, itertools, numpy as np

R = 1.98720425864083e-3          # kcal / (mol K)

# ---------------------------------------------------------------- NN parameter sets
# (dH kcal/mol, dS cal/mol/K) at 1 M NaCl, per 5'-XY-3' step of the named strand.

# SantaLucia 1998 unified DNA/DNA. Key = 5'-XY-3' of either strand (self-consistent set).
DNA_NN = {
    'AA': (-7.9, -22.2), 'TT': (-7.9, -22.2),
    'AT': (-7.2, -20.4), 'TA': (-7.2, -21.3),
    'CA': (-8.5, -22.7), 'TG': (-8.5, -22.7),
    'GT': (-8.4, -22.4), 'AC': (-8.4, -22.4),
    'CT': (-7.8, -21.0), 'AG': (-7.8, -21.0),
    'GA': (-8.2, -22.2), 'TC': (-8.2, -22.2),
    'CG': (-10.6, -27.2),
    'GC': (-9.8, -24.4),
    'GG': (-8.0, -19.9), 'CC': (-8.0, -19.9),
}
DNA_INIT = {'G': (0.1, -2.8), 'C': (0.1, -2.8), 'A': (2.3, 4.1), 'T': (2.3, 4.1)}

# Sugimoto 1995 RNA/DNA hybrid. Key = 5'-XY-3' of the RNA strand (U, not T).
HYB_NN = {
    'AA': (-7.8, -21.9), 'AC': (-5.9, -12.3), 'AG': (-9.1, -23.5), 'AU': (-8.3, -23.9),
    'CA': (-9.0, -26.1), 'CC': (-9.3, -23.2), 'CG': (-16.3, -47.1), 'CU': (-7.0, -19.7),
    'GA': (-5.5, -13.5), 'GC': (-8.0, -17.1), 'GG': (-12.8, -31.9), 'GU': (-7.8, -21.6),
    'UA': (-7.8, -23.2), 'UC': (-8.6, -22.9), 'UG': (-10.4, -28.4), 'UU': (-11.5, -36.4),
}
HYB_INIT = (1.9, -3.9)           # single initiation term, no terminal-base distinction

# Xia 1998 RNA/RNA. Key = 5'-XY-3' of either strand (self-consistent).
RNA_NN = {
    'AA': (-6.82, -19.0), 'UU': (-6.82, -19.0),
    'AU': (-9.38, -26.7), 'UA': (-7.69, -20.5),
    'CU': (-10.48, -27.1), 'AG': (-10.48, -27.1),
    'CA': (-10.44, -26.9), 'UG': (-10.44, -26.9),
    'GU': (-11.40, -29.5), 'AC': (-11.40, -29.5),
    'GA': (-12.44, -32.5), 'UC': (-12.44, -32.5),
    'CG': (-10.64, -26.7),
    'GC': (-14.88, -36.9),
    'GG': (-13.39, -32.7), 'CC': (-13.39, -32.7),
}
RNA_INIT   = (3.61, -1.5)        # dG37_init = 4.09
RNA_TERMAU = (3.72, 10.5)        # terminal A-U penalty, dG37 = +0.45

# ------------------------------------------------------- the arguable increments
# dTm per modified residue, as (low, best, high). Edit these.
OME_DTM = {
    'vs_DNA': (-0.6, -0.1, +0.4),   # 2'-OMe strand paired to a DNA strand: ~neutral
    'vs_OME': (+0.1, +0.5, +1.0),   # 2'-OMe paired to 2'-OMe / RNA: stabilising
}
T2U_DTM = (-1.0, -0.5, -0.2)        # per T->U: loss of the base 5-methyl, destabilising

# ---------------------------------------------------------------------- sequences
ON1 = 'GTTTCCACGGGA'
ON2 = 'TCCCGTGGAAAC'
COMP = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'U': 'A'}

SCENARIOS = [                       # (key, ON1 chemistry, ON2 chemistry)
    ('DNA-DNA', 'DNA', 'DNA'),
    ('XNA-DNA', "2'-OMe", 'DNA'),
    ('DNA-XNA', 'DNA', "2'-OMe"),
    ('XNA-XNA', "2'-OMe", "2'-OMe"),
]


def to_u(s):
    return s.replace('T', 'U')


def nn_sum(seq, table, init, term_au=None):
    """Sum NN terms along seq (5'->3'). Returns (dH kcal/mol, dS cal/mol/K)."""
    dH = dS = 0.0
    for a, b in zip(seq, seq[1:]):
        h, s = table[a + b]
        dH += h; dS += s
    if isinstance(init, dict):                       # DNA: per-end, base dependent
        for end in (seq[0], seq[-1]):
            h, s = init[end]; dH += h; dS += s
    else:
        dH += init[0]; dS += init[1]
        if term_au:
            for end in (seq[0], seq[-1]):
                if end in 'AU':
                    dH += term_au[0]; dS += term_au[1]
    return dH, dS


def base_thermo(key):
    """Unmodified-backbone reference dH/dS for a scenario, 1 M NaCl."""
    n_ome = 0
    if key == 'DNA-DNA':
        dH, dS = nn_sum(ON1, DNA_NN, DNA_INIT)
        n_t2u = 0
        mode = None
    elif key == 'XNA-XNA':
        dH, dS = nn_sum(to_u(ON1), RNA_NN, RNA_INIT, RNA_TERMAU)
        n_t2u = ON1.count('T') + ON2.count('T')
        n_ome = 24
        mode = 'vs_OME'
    else:
        # hybrid: the 2'-OMe strand plays the RNA role
        rna_strand = ON1 if key == 'XNA-DNA' else ON2
        dH, dS = nn_sum(to_u(rna_strand), HYB_NN, HYB_INIT)
        n_t2u = rna_strand.count('T')
        n_ome = 12
        mode = 'vs_DNA'
    return dH, dS, n_ome, n_t2u, mode


# ------------------------------------------------------------------- corrections
def salt_dS(dS, n_bp, na_M):
    """SantaLucia 1998 entropic salt correction to dS (cal/mol/K)."""
    return dS + 0.368 * (n_bp - 1) * math.log(na_M)


def owczarzy_tm(tm_1M_K, fgc, n_bp, na_M):
    """Owczarzy 2004 Tm salt correction for DNA duplexes. Kelvin in, Kelvin out."""
    lna = math.log(na_M)
    inv = 1.0 / tm_1M_K + (4.29 * fgc - 3.95) * 1e-5 * lna + 9.40e-6 * lna ** 2
    return 1.0 / inv


def tm_from(dH, dS, ct_M, self_comp=False):
    """Tm in K. ct = total strand concentration; /4 for non-self-complementary."""
    denom = dS / 1000.0 + R * math.log(ct_M if self_comp else ct_M / 4.0)
    return dH / denom


def dS_from_tm(dH, tm_K, ct_M, self_comp=False):
    """Invert tm_from: the dS that reproduces a target Tm at fixed dH."""
    return 1000.0 * (dH / tm_K - R * math.log(ct_M if self_comp else ct_M / 4.0))


def dG(dH, dS, T_K):
    return dH - T_K * dS / 1000.0


def fraction_duplex(dH, dS, T_K, ct_M):
    """Fraction of strands in duplex, equimolar non-self-complementary A + B <-> AB."""
    dg = dG(dH, dS, T_K)
    K = math.exp(-dg / (R * T_K))                    # 1/M
    c = ct_M / 2.0                                   # each strand
    # K = x/(c-x)^2  ->  Kx^2 - (2Kc+1)x + Kc^2 = 0.  The discriminant simplifies
    # exactly to 4Kc + 1, which avoids the catastrophic cancellation of b^2 - 4K^2c^2
    # (that subtraction goes negative in floating point once K exceeds ~1e12).
    x = (2 * K * c + 1 - math.sqrt(4 * K * c + 1)) / (2 * K)
    return 2 * x / ct_M


# ------------------------------------------------------------------------ driver
def analyse(key, na_M=0.150, ct_M=2e-6, T_assay_C=25.0, band='best'):
    dH, dS_1M, n_ome, n_t2u, mode = base_thermo(key)
    n_bp = len(ON1)
    idx = {'low': 0, 'best': 1, 'high': 2}[band]

    # 1 M NaCl reference Tm, then the chemistry increments as a Tm shift at fixed dH
    tm_1M = tm_from(dH, dS_1M, ct_M)
    d_tm = 0.0
    if n_ome:
        d_tm += n_ome * OME_DTM[mode][idx]
        d_tm += n_t2u * T2U_DTM[idx]
    tm_1M_corr = tm_1M + d_tm
    dS_1M_corr = dS_from_tm(dH, tm_1M_corr, ct_M)

    # salt
    if key == 'DNA-DNA':
        fgc = sum(c in 'GC' for c in ON1) / n_bp
        tm_salt = owczarzy_tm(tm_1M_corr, fgc, n_bp, na_M)
        dS_salt = dS_from_tm(dH, tm_salt, ct_M)
        salt_method = 'Owczarzy 2004'
    else:
        dS_salt = salt_dS(dS_1M_corr, n_bp, na_M)
        tm_salt = tm_from(dH, dS_salt, ct_M)
        salt_method = 'SantaLucia 1998 (entropic)'

    T = T_assay_C + 273.15
    return dict(
        key=key, dH=dH, dS=dS_salt, dS_1M=dS_1M_corr,
        tm_C=tm_salt - 273.15, tm_1M_C=tm_1M_corr - 273.15, d_tm_applied=d_tm,
        dG37=dG(dH, dS_salt, 310.15), dG_assay=dG(dH, dS_salt, T),
        Kd_assay=math.exp(dG(dH, dS_salt, T) / (R * T)),
        f_duplex=fraction_duplex(dH, dS_salt, T, ct_M),
        n_ome=n_ome, n_t2u=n_t2u, salt_method=salt_method,
        trusted=(key == 'DNA-DNA'),
    )


def melting_curve(res, ct_M, T_C):
    return np.array([fraction_duplex(res['dH'], res['dS'], t + 273.15, ct_M) for t in T_C])


def _ratio(v):
    return f'{v:.2f}x' if 0.01 <= v < 1000 else f'{v:.1e}x'


def fmt_Kd(k):
    if k < 1e-16:
        return f'{k:.1e} M'
    for unit, scale in (('M', 1), ('mM', 1e-3), ('uM', 1e-6),
                        ('nM', 1e-9), ('pM', 1e-12), ('fM', 1e-15)):
        if k >= scale:
            return f'{k/scale:.2f} {unit}'


if __name__ == '__main__':
    import sys
    NA = float(sys.argv[1]) if len(sys.argv) > 1 else 0.150
    CT = float(sys.argv[2]) if len(sys.argv) > 2 else 2e-6
    TA = float(sys.argv[3]) if len(sys.argv) > 3 else 25.0

    print(f"\nON1 5'-{ON1}-3'   /   ON2 5'-{ON2}-3'   (12/12 Watson-Crick)")
    print(f"[Na+] = {NA*1000:.0f} mM   C_T = {CT*1e6:g} uM   assay T = {TA:g} C\n")

    hdr = f"{'duplex':<16}{'dH':>8}{'dS':>9}{'dG37':>8}{'dG@T':>8}{'Tm/C':>8}{'Kd@T':>12}{'f_dup':>8}  source"
    print(hdr); print('-' * len(hdr))
    rows = {}
    for key, c1, c2 in SCENARIOS:
        r = analyse(key, NA, CT, TA); rows[key] = r
        lo = analyse(key, NA, CT, TA, 'low')['tm_C']
        hi = analyse(key, NA, CT, TA, 'high')['tm_C']
        tag = 'SantaLucia98  [solid]' if r['trusted'] else f"est. Tm range {lo:.1f}-{hi:.1f}"
        lab = f"{c1}:{c2}".replace("2'-OMe", "2OMe")
        print(f"{lab:<16}{r['dH']:>8.1f}{r['dS']:>9.1f}{r['dG37']:>8.2f}{r['dG_assay']:>8.2f}"
              f"{r['tm_C']:>8.1f}{fmt_Kd(r['Kd_assay']):>12}{r['f_duplex']:>8.3f}  {tag}")
    print('-' * len(hdr))
    print('dH kcal/mol, dS cal/mol/K, dG kcal/mol.  f_dup = fraction of strands hybridised at assay T.\n')

    ref = rows['DNA-DNA']
    print('Relative to the all-DNA duplex:')
    for key, c1, c2 in SCENARIOS[1:]:
        r = rows[key]
        print(f"  {f'{c1}:{c2}':<20} dTm = {r['tm_C']-ref['tm_C']:+6.1f} C    "
              f"ddG37 = {r['dG37']-ref['dG37']:+6.2f} kcal/mol    "
              f"Kd ratio = {_ratio(r['Kd_assay']/ref['Kd_assay']):>9}")
    print()
