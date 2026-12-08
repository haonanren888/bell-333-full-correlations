"""Verify the integer transformations and local bounds of the literature crosswalk."""
import csv
import importlib.util
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("classical_checks", ROOT / "checks/classical/check.py")
classical = importlib.util.module_from_spec(spec)
spec.loader.exec_module(classical)
VERTICES, XYZ, check, modrank = classical.VERTICES, classical.XYZ, classical.check, classical.modrank


def main():
    data = ROOT / "data" / "literature"
    rows = json.loads((data / "witnesses.json").read_text())
    with (data / "matches.csv").open(newline="") as f:
        csv_rows = list(csv.DictReader(f))
    reps = {}
    for ln in (ROOT / "data" / "classical" / "reps.txt").read_text().splitlines():
        orbit, bound, _, *v = map(int, ln.split())
        reps[orbit] = (bound, v)
    expected = {"BGP":33, "WBZ_print":9, "WBZ_factored":1, "WBZ_coordinate":1,
                "WZ_print":34, "WZ_from_Sliwa":46, "WBBZ_2009":1, "CD_2009":1, "DVP_sup":2}
    check({k:sum(r["family"]==k for r in rows) for k in {r["family"] for r in rows}} == expected,
          "source record counts")
    check(len(reps)==1191 and len(rows)==len(csv_rows)==128 and
          len({(r["family"],r["label"]) for r in rows})==128, "coverage")
    for r, row in zip(rows, csv_rows):
        label = r["family"] + "/" + r["label"]
        v, b = r["coeff_xyz"], r["source_bound"]
        check(all((str(r[k]) if r.get(k) is not None else "")==s for k,s in row.items()),
              label+" CSV row")
        maxima = r["maximizing_signs"]
        check(len(v)==27 and len(maxima)==3 and all(len(k)==3 and set(k)<=set((-1,1)) for k in maxima),
              label+" assignments")
        det = [maxima[0][x]*maxima[1][y]*maxima[2][z] for x,y,z in XYZ]
        vs = [sum(x*y for x,y in zip(t,v)) for t in VERTICES]
        sats = [t for t,s in zip(VERTICES,vs) if s==b]
        check(sum(x*y for x,y in zip(det,v))==r["local_max"]==max(vs) and
              len(sats)==r["saturated"], label+" local maximum")
        rank = modrank(([1,*x] for x in sats))-1 if sats else None
        check(rank==r["affine_rank_at_source_bound"], label+" equality rank")
        check(r["gcd"]==math.gcd(b,*v), label+" normalization")
        g = r["gcd"]
        if r["orbit"] is None:
            check(r["source_to_rep"] is None,label+" unexpected transformation")
            if r["status"]=="invalid_local_bound":
                check(max(vs)>b,label+" counterexample")
            else:
                check(r["status"]=="valid_nonfacet" and max(vs)==b and len(sats)==10 and rank==9,
                      label+" strict subfacet")
            continue
        check(r["status"]=="matched" and rank==26 and max(vs)==b,label+" facet")
        beta,u = reps[r["orbit"]]
        w = r["source_to_rep"]
        axes,settings,signs = (w[k] for k in ("axes","settings","output_signs"))
        check(sorted(axes)==[0,1,2] and len(settings)==len(signs)==3 and
              all(sorted(a)==[0,1,2] for a in settings) and
              all(len(s)==3 and set(s)<=set((-1,1)) for s in signs), label+" invalid relabeling")
        check(g*beta==b,label+" bound")
        for i,xyz in enumerate(XYZ):
            old = [0,0,0]
            sign = 1
            for j, k in enumerate(xyz):
                old[axes[j]] = settings[j][k]
                sign *= signs[j][k]
            check(sign*v[9*old[0]+3*old[1]+old[2]] == g*u[i], label+" coefficient")
    direct = [r for r in rows if r["family"]!="WZ_from_Sliwa"]
    dset = {r["orbit"] for r in direct if r["orbit"]}
    ores = {r["orbit"] for r in rows if r["orbit"]}
    check(len(direct)==82 and sum(bool(r["orbit"]) for r in direct)==77 and len(dset)==62 and
          sum(bool(r["orbit"]) for r in rows)==123 and ores-dset=={29}, "coverage summary")
    print("PASS: 128 records, 123 matched, 63 distinct orbits, 4 counterexamples, 1 valid nonfacet.")


if __name__=="__main__":
    main()
