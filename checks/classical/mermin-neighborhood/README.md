# Exact replay: one fixed Mermin face

Requires Python 3.10+, POSIX `nice`, and GCC or Clang with C++17 and 128-bit integer support. Run:

```sh
python3 replay.py
# Optionally retain the mask list (the target must not already exist):
python3 replay.py --output masks.txt
```

The single-threaded program takes roughly a minute on the test machine and
creates no persistent build artifacts. It regenerates every input from signs,
without any facet catalogue. Expected result: 135,678 distinct masks.

## What is being enumerated

Let the three parties' outcomes at setting 0 be absorbed into a common
sign, so the deterministic coordinates have the form
`x[i,j,k] = s A[i] B[j] C[k]`, where `A[0]=B[0]=C[0]=1`. Write the
three setting-1 signs as `a,b,c`; then the fixed equality
`x[0,0,1] + x[0,1,0] + x[1,0,0] - x[1,1,1] = 2` fixes
`s = (a+b+c-a*b*c)/2`. The 64 vertices arise from the six free signs
at settings 1 and 2. The constant function on the face is already
a linear combination of the coordinate functions by the equality.

The 27 columns represent, for each subset of parties using setting 2,
the product of their negated setting-2 signs, multiplied by the indicator for each
assignment of base signs on the complementary parties and by `s`.
This is an invertible change from the monomial basis: expanding the
indicators is the tensor product of the invertible change between
`1,u` and `(1-u)/2,(1+u)/2` on each complementary party. The nonsingular
27-row subsystem used to initialize the run also establishes rank 27.
Thus all affine slack functions on the 26-dimensional face are covered.
The parent is 27-dimensional: the local vectors `(1, ±1, ±1)` span
three dimensions, their tensor products span 27, and both overall signs
occur. The fixed face is therefore a parent facet.

Each row imposes nonnegative slack. Exact double description starts with
the positive inverse-column rays of 27 independent rows. At each cut it
keeps the nonnegative rays and adds the cut intersections of crossing
adjacent pairs. A crossing pair is adjacent precisely when its common
active rows identify a face containing no other current extreme ray.
Fewer than 25 common active rows cannot identify a two-dimensional face
in dimension 27. Coefficients are primitive integers after normalization;
the arithmetic bounds produce a failure, not an approximate answer.
All 64 constraints are processed, and the final masks are checked against
fresh evaluations on all rows.

Bit `8*b+h` (LSB = bit 0) is set exactly when the slack is positive.
Here the integer `b` indexes the three setting-1 signs and `h` indexes the setting-2 sign triple,
each in lexicographic order over `(-1,+1)` with the first party as the
most significant bit. The serialization is masks sorted by unsigned
numeric value, each written as 16-digit zero-padded lowercase hex followed by LF,
including the last line. Expected SHA-256:
`03121988e32971b27fb27158d9f072bcc36770e59e22af138b7beead8a7fe90a`.

The cone is the cone of nonnegative affine slacks on the fixed face.
Its extreme rays correspond to the facets of that face, i.e. ridges of
the parent polytope. Each ridge lies in exactly one other facet of the
parent, so the result enumerates the complete neighborhood of this one
fixed Mermin face. It does **not** establish completeness of the global
catalogue, or claim discovery of any new parent-polytope facet.

## Comparison with the catalogue

Two independent integer implementations enumerated the exact neighborhood directly from the vertices. They agreed on all 135,678 positive-slack masks. After aligning the vertex orders, these masks also agreed one for one with those obtained from the published catalogue: neither list contained a mask absent from the other. The comparison used [the pinned catalogue](https://github.com/haonanren888/bell-333-full-correlations/blob/e5bfef8b55a1b76ad743e3a6c6d4c55b766a6c87/data/classical/reps.txt) (SHA-256 `d7bdfe9a390eb3516e010f3e2795b1e4c7cb5bfd24d7c7f74a441251af27e0fb`).

This replay needs only the two source files in this directory. It does not check every facet class, certify quantum optima, or announce previously unlisted facets. See the [repository citation and licenses](../../../README.md#contributions-and-citation).
