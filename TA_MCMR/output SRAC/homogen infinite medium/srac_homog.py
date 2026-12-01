"""Homogeneous infinite medium, PIJ eigenvalue, 107 groups (62 fast + 45 thermal).

2-D square cell (IGT=4) with mirror boundary; all 7 regions hold the same material.
Importable: run(tag, nuclides, T, dilute=...) -> dict(k, macro p=4, converged, dir).
dilute=True : IRES=2, Dancoff C=0 and a tiny mean chord -> sigma0 -> infinity (no self-shielding)
dilute=False: IRES=0 -> SRAC's own homogeneous self-shielding (NR f-table)
nuclides: list of (SRAC id 'zzmc', atom density in atoms/(barn cm)).
PDS are written below WORK (short path: SRAC limits PDS names to 72 characters).
"""
import os, re, shutil, struct, subprocess

ROOT = r"C:\SRACW\SRAC"
LIB = "C:/SRACW/SRACLIB-EDF70/pds"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, "work")
NG = 107

INPUT = """HOMO : homogeneous infinite medium
PIJ eigenvalue, infinite homogeneous medium
1 0 0 1 0   0 0 0 0 0   0 1 0 0 1   {ic16} 1 0 0 0 / SRAC CONTROL
1.000E-20 / Geometrical buckling
*- PDS files ------2---------3---------4---------5---------6---------7--
{lib}/pfast   Old  File
{lib}/pthml   O    F
{lib}/pmcrs   O    F
./UFAST      New  File
./UTHERMAL   N    F
./UMCROSS    N    F
./MACROWRK   N    F
./MACRO      N    F
./FLUX       N    F
./MICREF     N    F
************************************************************************
62 45  0 0 /  107 group, no collapse
62(1)      /
45(1)      /

***** PIJ, IGT=4 square cell, mirror boundary, one material everywhere
4 7 7 7 1   1 7 0 0 0   5 0 {quad} 0   0 {betm} 0         / Pij Control
0 0 200 5 5 5 -1  0.00001 0.000001 0.001 1.0 10. 0.5  /
7(1)           /  X-region by R-region
7(1)           /  Material by R-region
0.0  0.238  0.336  0.412  0.476  0.528  0.580  0.6325    / RX
1 / NMAT
MIXTX01X  0 {n}  {T:.2f}  {xl:.3E}    0.0  / homogeneous material
{cards}

"""

def read_member(path):
    b = open(path, "rb").read()
    n = struct.unpack("<i", b[4:8])[0]
    d = b[8:8 + 4 * n]
    return struct.unpack(f"<{n}i", d), struct.unpack(f"<{n}f", d)

def read_macro(path):
    """MACROWRK member (manual 3.1.5) -> dict of lists; scatter[g_from][g_to], 1/cm."""
    I, F = read_member(path)
    r = {k: [] for k in ("fission", "nufis", "total", "chi", "absorb", "scatter")}
    p = 0
    for g in range(NG):
        lss, lgv = I[p], I[p + 1]
        for k, j in (("fission", 3), ("nufis", 4), ("total", 5), ("chi", 6), ("absorb", 9)):
            r[k].append(F[p + j])
        row = [0.0] * NG
        for j in range(lgv):
            row[g - lss + 1 + j] = F[p + 10 + j]
        r["scatter"].append(row)
        p += 10 + lgv
    assert p == len(I)
    return r

def run(tag, nuclides, T, dilute=True, quad="6 15", betm=45, ic16=0, xl=1e-12, timeout=120):
    d = os.path.join(WORK, tag)
    shutil.rmtree(d, ignore_errors=True)
    for x in "UFAST UTHERMAL UMCROSS MACROWRK MACRO FLUX MICREF".split():
        os.makedirs(os.path.join(d, x))
    cards = "\n".join(f"X{z}000  {2 if dilute else 0} 1  {n:.5E}      /{i+1}" for i, (z, n) in enumerate(nuclides))
    text = INPUT.format(lib=LIB, n=len(nuclides), T=T, xl=xl if dilute else 0.0, cards=cards,
                        quad=quad, betm=betm, ic16=ic16)
    open(os.path.join(d, "input.txt"), "w").write(text)
    env = dict(os.environ, fu50=ROOT + "/lib/burnlibT/u4cm6fp50bp16T", fu85=ROOT + "/lib/kintab.dat", fu98="sft98", fu99="sft99")
    p = subprocess.run([ROOT + r"\bin\SRAC.exe"], input=text.encode(), cwd=d, env=env, capture_output=True, timeout=timeout)
    out = p.stdout.decode(errors="replace")
    open(os.path.join(d, "sft06"), "w").write(out)
    f99 = os.path.join(d, "sft99")
    t = open(f99, errors="replace").read() if os.path.exists(f99) else ""
    k = re.findall(r"FINAL FISSION SOURCE NORMALIZATION\s+(\S+)", t)
    res = re.findall(r"RESIDUE IN FINAL FISSION RATE\s+(\S+)", t)
    m = os.path.join(d, "MACROWRK", "MIXTA014")
    return dict(k=float(k[-1]) if k else None, residue=float(res[-1]) if res else None, end="END OF SRAC" in t + out, dir=d,
                macro=read_macro(m) if os.path.exists(m) else None, tail=(out + t)[-600:])
