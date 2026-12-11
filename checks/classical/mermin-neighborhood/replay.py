"""Build and replay the fixed Mermin face calculation; no external inputs."""
from fractions import Fraction
from hashlib import sha256
from math import lcm
from pathlib import Path
import argparse
import os
import subprocess
import tempfile

COUNT = 135678
SHA = "03121988e32971b27fb27158d9f072bcc36770e59e22af138b7beead8a7fe90a"


def generate():
    # t specifies which parties use setting 2; x fixes the other base bits.
    # Sign indices use lexicographic (-1,+1); the character uses negated
    # setting-2 signs, so its sign is (-1)^popcount(h & t).
    columns = [(t, x) for t in range(8) for x in range(8) if not t & x]
    rows = []
    for b in range(8):
        a, c, e = (1 if b & bit else -1 for bit in (4, 2, 1))
        s = (a + c + e - a*c*e) // 2
        for h in range(8):
            rows.append([
                s * (-1)**((h & t).bit_count()) if b & ~t == x else 0
                for t, x in columns
            ])
    core = [i for i in range(64) if not (i >> 3) & i]
    order = core + [i for i in range(64) if i not in core]
    n = len(columns)
    assert len(core) == n == 27
    aug = [[Fraction(x) for x in rows[k]] +
           [Fraction(i == j) for j in range(n)] for i, k in enumerate(core)]
    for k in range(n):
        j = next(j for j in range(k, n) if aug[j][k])
        aug[k], aug[j] = aug[j], aug[k]
        c = aug[k][k]
        aug[k] = [x/c for x in aug[k]]
        for j in range(n):
            if j != k and (c := aug[j][k]):
                aug[j] = [x-c*y for x, y in zip(aug[j], aug[k])]
    rays = []
    for k in range(n):
        v = [row[n+k] for row in aug]
        den = lcm(*(x.denominator for x in v))
        rays.append([int(x*den) for x in v])
    return "\n".join(" ".join(map(str, r)) for r in
                     [[64, n]] + [rows[i] for i in order] + rays + [order]) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Optional path to the verified mask list")
    args = parser.parse_args()
    source = Path(__file__).resolve().with_name("dd.cpp")
    with tempfile.TemporaryDirectory(prefix="mermin-replay-") as tmp:
        exe = Path(tmp) / "dd"
        subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17",
                        source, "-o", exe], check=True)
        run = subprocess.run(["nice", "-n", "19", exe], input=generate().encode("ascii"),
                             stdout=subprocess.PIPE, check=True, cwd=tmp)
    count = run.stdout.count(b"\n")
    digest = sha256(run.stdout).hexdigest()
    if (count, digest) != (COUNT, SHA):
        raise SystemExit(f"Mismatch: {count} masks, SHA-256 {digest}")
    if args.output:
        with args.output.open("xb") as out:
            out.write(run.stdout)
    print(f"{count} masks; SHA-256 {digest}")


if __name__ == "__main__":
    main()
