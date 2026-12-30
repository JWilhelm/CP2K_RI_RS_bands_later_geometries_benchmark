"""Inputs of the benchmark: band energies of RI-RS Hartree-Fock at the second geometry of a run.
Unit cells of fifteen crystals, fixed before the first run, and the eight cubic ones of them also in the cubic cell of eight atoms. PBE0, aug-DZVP-MOLOPT-GTH tier 1, two k meshes each (five for the cubic cells); five crystals as supercells of 64 atoms with one k point.
Geometry 1: ideal crystal; geometry 2: every atom displaced (normal distribution, 0.05 Angstrom per
coordinate, fixed seed). usage: real.py <file with a PBE input of folder 0202 for the tie-free crystals>/..."""
import numpy as np, os, re, sys
src = sys.argv[1]
wz = lambda a, c, u, A, B: ([(a,0,0),(-a/2,a*3**.5/2,0),(0,0,c)], [(A,1/3,2/3,0),(A,2/3,1/3,.5),(B,1/3,2/3,u),(B,2/3,1/3,.5+u)])
ru = lambda a, c, u, A, B: ([(a,0,0),(0,a,0),(0,0,c)], [(A,0,0,0),(A,.5,.5,.5),(B,u,u,0),(B,-u,-u,0),(B,.5+u,.5-u,.5),(B,.5-u,.5+u,.5)])
a = 3.905
C = {"BeO": wz(2.698,4.377,.378,"Be","O"), "AlN": wz(3.112,4.982,.382,"Al","N"), "GaN": wz(3.189,5.185,.377,"Ga","N"),
     "ZnO": wz(3.250,5.207,.382,"Zn","O"), "MgF2": ru(4.621,3.052,.303,"Mg","F"), "TiO2": ru(4.594,2.959,.305,"Ti","O"),
     "SrTiO3": ([(a,0,0),(0,a,0),(0,0,a)], [("Sr",0,0,0),("Ti",.5,.5,.5),("O",.5,.5,0),("O",.5,0,.5),("O",0,.5,.5)])}
kind = dict.fromkeys(("BeO","AlN","GaN","ZnO"), "wz"); kind.update(MgF2="ru", TiO2="ru", SrTiO3="sc")
M = {"wz": ((4,4,2),(5,5,3)), "ru": ((2,2,4),(3,3,5)), "sc": ((3,3,3),(4,4,4)), "fcc": ((4,4,4),(5,5,5)), "cub": ((2,2,2),(3,3,3),(4,4,4),(1,1,1),(2,2,1)), "sup": ((1,1,1),)}
G = ("GAMMA",0,0,0)
PATH = {"sup": [G,("X",0,.5,0),("M",.5,.5,0),G,("R",.5,.5,.5)], "wz": [G,("M",.5,0,0),("K",1/3,1/3,0),G,("A",0,0,.5)], "ru": [G,("X",0,.5,0),("M",.5,.5,0),G,("Z",0,0,.5)],
        "sc": [G,("X",0,.5,0),("M",.5,.5,0),G,("R",.5,.5,.5)], "fcc": [("L",.5,.5,.5),G,("X",.5,0,.5)], "cub": [G,("X",0,.5,0),("M",.5,.5,0),G,("R",.5,.5,.5)]}
KINDS = {}
for x in "MgO MgS LiF LiCl NaCl Si SiC BN".split():
    t = open(f"{src}/{x}/k7/pbe.inp").read(); kind[x] = "fcc"
    cell = [tuple(map(float, re.search(rf"\n +{v} +(.*)", t).group(1).split())) for v in "ABC"]
    at = [l.split() for l in t[t.index("&COORD")+6:t.index("&END COORD")].strip().split("\n")]
    inv = np.linalg.inv(np.array(cell))
    C[x] = (cell, [(l[0], *(np.array(l[1:4], float)@inv)) for l in at])
# the same eight crystals in the cubic cell of eight atoms: every element has four atoms half a lattice vector apart
for x in "MgO MgS LiF LiCl NaCl Si SiC BN".split():
    cell, at = C[x]; a = 2*max(cell[0]); kind[x+"_cubic"] = "cub"
    C[x+"_cubic"] = ([(a,0,0),(0,a,0),(0,0,a)], [(p[0], *((np.array(p[1:])@np.array(cell)/a + t) % 1)) for p in at
                                                 for t in np.array([(0,0,0),(0,.5,.5),(.5,0,.5),(.5,.5,0)])])
# supercells of 64 atoms with one k point, as in an MD run: the five crystals whose 8-atom run took less than 10 minutes
for x in "MgO MgS LiCl NaCl Si".split():
    cell, at = C[x+"_cubic"]; a = 2*cell[0][0]; kind[x+"_64atoms"] = "sup"
    C[x+"_64atoms"] = ([(a,0,0),(0,a,0),(0,0,a)], [(p[0], *((np.array(p[1:]) + t)/2)) for p in at for t in np.ndindex(2,2,2)])
Q = dict(Be=4,O=6,Al=3,N=5,Mg=10,F=7,Ga=13,Zn=12,Ti=12,Sr=10,S=6,Li=3,Cl=7,Na=9,Si=4,C=4,B=3)
HF = """      &HF
        FRACTION 0.25
        &RI_RS
          D_LP_COMPUTATION ANALYTIC
          EPS_FILTER 1.0E-5
          &AUTO_RI
            RI_AO_RATIO 2
          &END AUTO_RI
          &GRID_OPTIMIZATION
            MAX_ITER 20
            RS_AO_RATIO 6
          &END GRID_OPTIMIZATION
        &END RI_RS
      &END HF
      &XC_FUNCTIONAL
        &PBE
          SCALE_X 0.75
        &END PBE
      &END XC_FUNCTIONAL
"""
def inp(project, x, n, coord, hybrid, traj):
    cell, at = C[x]; m = [[(2*i-k-1)/(2*k) for i in range(1,k+1)] for k in n]
    path = "".join(f"          SPECIAL_POINT {p[0]} {p[1]:.10f} {p[2]:.10f} {p[3]:.10f}\n" for p in PATH[kind[x]])
    mesh = "".join(f"          SPECIAL_POINT M {p:.10f} {q:.10f} {r:.10f}\n" for p in m[0] for q in m[1] for r in m[2])
    bands = f"""    &PRINT
      &MO
        EIGENVALUES T
        OCCUPATION_NUMBERS T
        &EACH
          QS_SCF 0
        &END EACH
      &END MO
      &BAND_STRUCTURE
        ADDED_MOS 4
        &KPOINT_SET
          NPOINTS 1
          UNITS B_VECTOR
{mesh}        &END KPOINT_SET
        &KPOINT_SET
          NPOINTS 10
          UNITS B_VECTOR
{path}        &END KPOINT_SET
      &END BAND_STRUCTURE
    &END PRINT
""" if hybrid else ""
    sub = "".join(f"      {v} {c[0]:.10f} {c[1]:.10f} {c[2]:.10f}\n" for v, c in zip("ABC", cell))
    xyz = "".join(f"      {p[0]} {y[0]:.10f} {y[1]:.10f} {y[2]:.10f}\n" for p, y in zip(at, coord))
    kinds = "".join(f"    &KIND {e}\n      BASIS_SET aug-DZVP-MOLOPT-GTH-q{Q[e]}-tier-1\n      POTENTIAL GTH-PBE0-q{Q[e]}\n    &END KIND\n" for e in dict.fromkeys(p[0] for p in at))
    return f"""&GLOBAL
  PRINT_LEVEL MEDIUM
  PROJECT {project}
  RUN_TYPE {"MD" if traj else "ENERGY"}
&END GLOBAL
{'''&MOTION
  &MD
    ENSEMBLE REFTRAJ
    STEPS 2
    &REFTRAJ
      EVAL ENERGY
      TRAJ_FILE_NAME two_geometries.xyz
    &END REFTRAJ
  &END MD
&END MOTION
''' if traj else ''}&FORCE_EVAL
  METHOD Quickstep
  &DFT
    BASIS_SET_FILE_NAME BASIS_AUG_MOLOPT_GTH
    POTENTIAL_FILE_NAME POTENTIAL_UZH
    SORT_BASIS EXP
{'    WFN_RESTART_FILE_NAME pbe-RESTART.kp' + chr(10) if hybrid else ''}    &KPOINTS
      SCHEME MONKHORST-PACK {n[0]} {n[1]} {n[2]}
      SYMMETRY F
    &END KPOINTS
    &MGRID
      CUTOFF 500
      REL_CUTOFF 50
    &END MGRID
{bands}    &QS
      EPS_DEFAULT 1.0E-12
    &END QS
    &SCF
      EPS_EIGVAL 1.0E-11
      EPS_SCF {"1.0E-7" if hybrid else "1.0E-6"}
      MAX_SCF 100
      SCF_GUESS {"RESTART" if hybrid else "ATOMIC"}
      &MIXING
        ALPHA 0.2
        BETA 0.5
        METHOD BROYDEN_MIXING
      &END MIXING
      &PRINT
        &RESTART {"OFF" if hybrid else "ON"}
        &END RESTART
      &END PRINT
    &END SCF
    &XC
{HF if hybrid else "      &XC_FUNCTIONAL PBE" + chr(10) + "      &END XC_FUNCTIONAL" + chr(10)}    &END XC
  &END DFT
  &SUBSYS
    &CELL
{sub}    &END CELL
    &COORD
{xyz}    &END COORD
{kinds}  &END SUBSYS
&END FORCE_EVAL
"""
for i, x in enumerate(C):
    cell, at = C[x]; x1 = np.array([p[1:] for p in at])@np.array(cell)
    x2 = x1 + np.random.default_rng(i).normal(0, .05, x1.shape)
    for n in M[kind[x]]:
        d = f"inputs_real/{x}/{''.join(map(str, n))}"; os.makedirs(d, exist_ok=True)
        open(d+"/pbe.inp","w").write(inp("pbe", x, n, x1, False, False))
        open(d+"/two.inp","w").write(inp("two", x, n, x1, True, True))
        open(d+"/own.inp","w").write(inp("own", x, n, x2, True, False))
        open(d+"/two_geometries.xyz","w").write("".join(f"{len(at)}\n i = {g}, time = {g}.0, E = 0.0\n"+"".join(f"{p[0]} {y[0]:.10f} {y[1]:.10f} {y[2]:.10f}\n" for p, y in zip(at, z)) for g, z in ((1,x1),(2,x2))))
