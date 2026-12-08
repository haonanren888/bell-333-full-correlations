# Classical facet data

The polytope is the convex hull of the 27-component tensors with entries
`E_xyz = A_x B_y C_z` for deterministic signs −1 or +1 and settings 0, 1, 2.
The 512 assignments give 128 distinct vertices and the affine dimension is 27.

Each line in [reps.txt](reps.txt) contains 30 space-separated integers, with no header.
The first three are the one-based orbit ID, local upper bound and orbit size. The following
27 are the primitive coefficients of the oriented inequality
`sum(c_xyz E_xyz) <= bound`, with index `9*x + 3*y + z`.
The two orientations of a pair of opposite facets count as distinct facets.
IDs are specific to this catalogue. Row order has no physical meaning.

The group permits party permutations, setting permutations within each party and
independent output reversals for each setting. There are 663,552 relabeling tuples.
The four global party-sign choices with product +1 act trivially on full correlators,
so the effective group order is 165,888. The 1,191 orbits contain 166,693,086
distinct facets in total. These counts concern the full-correlation polytope.
A Bell polytope with one- and two-party correlators has different dimension and facets.

[orbit_checks.csv](orbit_checks.csv) contains one row per input representative.
`saturated_vertices` counts distinct deterministic correlation vertices attaining the bound.
`ridges` counts the codimension-two faces of the full polytope contained in that representative.
The three following fields count adjacent facets found in the catalogue, missing adjacent
facets and anomalies in an independent full check. `peak_dd_rays` records the implementation's
peak after insertion of a new constraint, and can be zero when the initial cone needs no
more constraints. The sum 1,002,796 counts ridges examined over representatives only.
A symmetry-reduced traversal from a coordinate facet and an independently written checker
agreed on the ridge count for every representative. [Verification instructions](../../checks/classical/README.md)
describe which quantities can be recomputed.
