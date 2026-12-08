"""Verify facet ranks and orbit sizes using only Python's standard library."""
import csv
import itertools
import math
import operator
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "classical"
XYZ = tuple(itertools.product(range(3), repeat=3))
PERMS = tuple(itertools.permutations(range(3)))
SIGNS = tuple(itertools.product((-1, 1), repeat=3))
VERTICES = sorted({tuple(a[x]*b[y]*c[z] for x, y, z in XYZ)
                   for a, b, c in itertools.product(SIGNS, repeat=3)})
MASKS = tuple(sum((e < 0) << i for i, e in enumerate(v)) for v in VERTICES)


def index_maps():
    for p in PERMS:
        for u, v, w in itertools.product(PERMS, repeat=3):
            yield operator.itemgetter(*(9*u[t[p[0]]] + 3*v[t[p[1]]] + w[t[p[2]]] for t in XYZ))


MAPS = tuple(index_maps())


def check(test, message):
    if not test:
        raise ValueError(message)


def canonical(bound, coeff):
    """Use a two-part order, first absolute values and then the sign mask."""
    absolutes = tuple(map(abs, coeff))
    least = None
    maps = []
    for perm in MAPS:
        v = perm(absolutes)
        if least is None or v < least:
            least = v
            maps = [perm]
        elif v == least:
            maps.append(perm)
    support = sum((x != 0) << i for i, x in enumerate(least))
    best = 1 << 27
    stabilizer = 0
    for perm in maps:
        sign_bits = sum((x < 0) << i for i, x in enumerate(perm(coeff)))
        for mask in MASKS:
            key = (sign_bits ^ mask) & support
            if key == best:
                stabilizer += 1
            elif key < best:
                best, stabilizer = key, 1
    return (bound, least, best), stabilizer


def modrank(rows, prime=65537):
    pivots = {}
    for raw in rows:
        r = [x % prime for x in raw]
        for k in range(len(r)):
            v = r[k]
            if not v:
                continue
            if k not in pivots:
                inv = pow(v, -1, prime)
                pivots[k] = [0]*k + [x*inv % prime for x in r[k:]]
                break
            q = pivots[k]
            r[k:] = [(x-v*y) % prime for x, y in zip(r[k:], q[k:])]
    return len(pivots)


def main():
    if len(sys.argv) not in (1, 4) or (len(sys.argv) == 4 and sys.argv[1] != "--sample"):
        sys.exit("Usage: python3 check.py [--sample PATH_TO_BINARY ORBIT]")
    group = len(MAPS) * len(MASKS)
    check(group == 165888 and len(VERTICES) == 128, "group/vertex enumeration")
    check(modrank(([1,*x] for x in VERTICES)) == 28, "ambient affine dimension")
    reps_file = DATA / "reps.txt"
    reps = [list(map(int, line.split())) for line in reps_file.read_text().splitlines()]
    with (DATA / "orbit_checks.csv").open(newline="") as f:
        evidence = [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]
    check(len(reps) == len(evidence) == 1191, "row count")
    by_key = {}
    for i, (row, record) in enumerate(zip(reps, evidence), 1):
        rid,bound,size,*coeff = row
        label = "orbit " + str(i)
        check(i == rid == record["orbit"] and len(coeff) == 27 and bound > 0 and
              math.gcd(bound, *coeff) == 1, label + " format")
        vals = [sum(x*y for x,y in zip(v,coeff)) for v in VERTICES]
        sats = [v for v,s in zip(VERTICES,vals) if s == bound]
        check(max(vals) == bound and len(sats) == record["saturated_vertices"], label+" local bound")
        check(modrank(([1,*x] for x in sats)) == 27, label+" facet rank")
        key, stabilizer = canonical(bound, coeff)
        check(key not in by_key and size * stabilizer == group, label+" orbit")
        by_key[key] = rid
        check(record["ridges"] == record["adjacent_found"] > 0 and
              record["anomalies"] == record["adjacent_missing"] == 0, label+" recorded counts")
    check(sum(row[2] for row in reps) == 166693086, "expanded count")
    check(sum(r["ridges"] for r in evidence) == 1002796, "recorded ridge count")
    print("PASS: 1191 inequivalent facets, 166693086 distinct relabelings, ambient dimension 27.")
    if len(sys.argv) == 4:
        rid = int(sys.argv[3])
        check(1 <= rid <= len(reps), "sample range")
        check(evidence[rid-1]["ridges"] <= 2000, "sample larger than 2000 ridges; use the full C verifier")
        run = subprocess.run([str(Path(sys.argv[2]).resolve()),str(reps_file),"--sample",str(rid)],
                             capture_output=True, text=True, check=True)
        seen = set()
        expected = evidence[rid-1]["ridges"]
        for line in run.stdout.splitlines():
            if line.startswith("NEIGHBOUR "):
                bound,*v = map(int,line.split()[1:])
                normal = (bound,*v)
                check(len(v) == 27 and normal not in seen, "invalid or repeated adjacent facet")
                check(canonical(bound,v)[0] in by_key, "adjacent facet outside catalogue")
                seen.add(normal)
        check(len(seen) == expected and f"SAMPLE {rid} {expected} 0" in run.stdout.splitlines(),
              "sample ridge count")
        print(f"PASS: all {expected} ridges for orbit {rid} give distinct adjacent facets in the catalogue.")


if __name__ == "__main__":
    main()
