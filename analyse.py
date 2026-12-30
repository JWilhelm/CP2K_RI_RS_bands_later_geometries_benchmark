"""Table of all test cases. usage: analyse.py <folder real> > results.csv
error at the k points of the SCF mesh: largest |band energy - SCF eigenvalue| of the occupied bands (meV);
change of the bands: largest |current CP2K master - fix| of the occupied bands and the lowest empty band (meV), all k points printed."""
import glob, re, sys, os
def read(f):
    mo, bs, cur = [], [], None
    text = open(f, errors="replace").read()
    text = text[text.rfind("PROGRAM STARTED AT"):]  # CP2K appends to an existing output: only the last run counts
    for l in text.splitlines():
        if "OCCUPATION NUMBERS FOR K POINT" in l:
            if int(l.split()[-1]) == 1: mo.append([])
            mo[-1].append([]); cur = None
        elif re.match(r" MO\| +\d+ +-?\d", l): mo[-1][-1].append(float(l.split()[3]))
        elif l.startswith("#  Point"):
            m = re.match(r"#  Point (\d+)\s+Spin 1:\s+(\S+)\s+(\S+)\s+(\S+)", l); cur = []
            bs.append((tuple(map(float, m.groups()[1:])), cur))
        elif cur is not None and re.match(r"^ +\d+ +-?\d+\.\d{8} ", l): cur.append((float(l.split()[1]), float(l.split()[2])))
    n = len(bs)//2
    return mo, [bs[:n], bs[n:]], "PROGRAM ENDED AT" in text
time = lambda f: re.findall(r"^ CP2K  .* (\S+)$", open(f, errors="replace").read(), re.M)[-1]
print("crystal,k mesh,geometry,error master (meV),error this change (meV),largest change of the bands (meV),gap master (eV),gap this change (eV),run time master (s),run time this change (s)")
for d in sorted(glob.glob(sys.argv[1]+"/*/*")):
    x, k = d.split("/")[-2:]; r = {}
    for v in ("master", "fix"):
        f = f"{d}/{v}/two.out"
        if not os.path.exists(f) or not (q := read(f))[2]: print(f"{x},{k},not finished"); break
        r[v] = q
    else:
        for g in (0, 1):
            e = {}; gap = {}
            for v, (mo, bs, _) in r.items():
                e[v] = max(abs(b[0]-m)*1000 for ms, (_, bb) in zip(mo[g], bs[g]) for m, b in zip(ms, bb))
                gap[v] = min(b[0] for _, bb in bs[g] for b in bb if b[1] < 1) - max(b[0] for _, bb in bs[g] for b in bb if b[1] > 1)
            nb = sum(b[1] > 1 for b in r["fix"][1][g][0][1]) + 1
            c = max(abs(p[0]-q[0])*1000 for (_, a), (_, b) in zip(r["master"][1][g], r["fix"][1][g]) for p, q in zip(a[:nb], b[:nb]))
            print(f"{x},{k},{g+1},{e['master']:.3f},{e['fix']:.3f},{c:.3f},{gap['master']:.4f},{gap['fix']:.4f},{time(d+'/master/two.out')},{time(d+'/fix/two.out')}")
