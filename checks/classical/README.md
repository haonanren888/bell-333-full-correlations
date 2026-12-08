# Verify the classical catalogue

Run from the repository root. Python 3.9 or later suffices for the small check.

```sh
python3 checks/classical/check.py
```

This enumerates the 128 distinct deterministic vertices, checks affine dimension 27, maximizes
each linear functional and verifies each saturation count. For all 1,191 representatives the
homogeneous rank of saturating rows reaches 27 modulo 65,537. The defining nonzero facet equation
bounds the rational rank by 27, giving equality. The program also computes a canonical normal
for each orbit and counts its stabilizer under 165,888 distinct effective relabelings.
It verifies the orbit sizes, excludes equivalences across rows, and sums the orbit sizes.
It reads the stored ridge totals. The following commands regenerate ridges.

## One representative

A POSIX system with a 64-bit `long`, Clang or GCC with signed 128-bit arithmetic and POSIX
threads is required. Use a temporary directory for the binary and generated reports.

```sh
root=$PWD
work=$(mktemp -d)
cc -O3 -std=c11 -pthread -ftrapv checks/classical/verify.c -o "$work/verify"
python3 checks/classical/check.py --sample "$work/verify" 7
```

This runs double description for representative 7, rotates across each of its 34 ridges,
validates the new facets and checks their catalogue membership independently in Python.
The sample command accepts representatives with up to 2,000 recorded ridges.

## Full closure

```sh
(cd "$work" && ./verify "$root/data/classical/reps.txt" 4)
```

The final argument sets the worker count (1–64). Run this in a new scratch directory.
Allow at least 12 GiB of free RAM for a four-worker run. A complete run of the independent
implementation took about 16 minutes on the original machine; CPU speed and memory bandwidth
affect the runtime. It writes `orbit_results.csv` in its working directory and emits a line
per representative to standard error. Success requires exit status zero, 1,191 representatives
processed, 166,693,086 distinct facets, 1,002,796 ridges with known neighbours, and zero
missing neighbours or anomalies. The per-row counts can also be compared against the data file.

```sh
python3 - "$root/data/classical/orbit_checks.csv" "$work/orbit_results.csv" <<'PY'
import csv, sys
with open(sys.argv[1]) as a, open(sys.argv[2]) as b:
    x, y = list(csv.DictReader(a)), list(csv.DictReader(b))
    if len(x) != 1191 or len(y) != 1191 or any(any(u[k] != v[k] for k in u) for u,v in zip(x,y)):
        raise SystemExit("Row mismatch")
    print("All 1191 rows agree")
PY
```

The full check expands all input orbits using exact byte keys after primitive normalization.
For each representative it builds the dual cone of its saturating vertices by incremental
double description. The starting simplicial cone uses 27 linearly independent rows.
Adjacency for a candidate pair tests whether its common active rows have rank 25.
The two rank-test primes are 2,147,483,647 and 1,000,000,007. For a 25-by-25
submatrix of these sign rows, Hadamard's bound is `25^(25/2)`, below the product of
the primes. Any nonzero such minor survives in at least one field. The terminal rays
are checked against the constraints and must have a rank-26 zero set. Rotating across
each ridge gives the other adjacent facet, which must be tight, have homogeneous rank
27, and have a primitive normal in the full catalogue. Relabeling invariance and
connectivity of the facet adjacency graph imply completeness.

To reproduce the omission control, run the following in a separate scratch directory.
It omits orbit 1,191 from the membership table and processes the 298 representatives
with at most 30 saturated vertices. The expected result is four missing neighbours
out of 10,233 and exit status one. The smaller sample command above does not run this control.

```sh
negative=$(mktemp -d)
(cd "$negative" && "$work/verify" "$root/data/classical/reps.txt" 4 1191 30)
```
