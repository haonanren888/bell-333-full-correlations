# Quantum witnesses and certificates

Every value uses the representative with the indicated one-based orbit ID in [the classical table](../classical/reps.txt). Within that row, coefficient number `9*x + 3*y + z` (zero-based) multiplies the full correlator for settings `x, y, z`. The ratio is the expectation of this Bell expression divided by its positive local bound.

Run the following commands from the repository root with Python 3.8 or newer. Both use only the standard library. Neither runs an optimization.

```sh
python3 -I -B checks/quantum/verify.py
python3 -I -B checks/quantum/negative_controls.py
```

## Equatorial GHZ witnesses for all 1,191 orbits

[ghz-witnesses.csv](ghz-witnesses.csv) gives nine equatorial measurement angles per orbit. The triple of settings for each party is ordered 0, 1, 2 and measured in radians. Use the state `(|000> + |111>)/sqrt(2)` and the observable `cos(t) X + sin(t) Y`. Its full correlator is `cos(a[x] + b[y] + c[z])`. Multiplying by the 27 coefficients and summing recovers the value.

The original numerical search used SciPy L-BFGS-B with the analytic gradient and 60 uniform random initial phase vectors on [0, 2π) per representative, using a NumPy default random generator seeded with 1905. The archived scores, ratios and angles were separately rounded to six decimal places. Both reported columns agree with direct floating-point evaluation of the stored phases to within 5.1 × 10⁻⁷ on replay. Because each column was rounded separately, the published decimal is an approximation to an achievable value and can round upward. This file alone does not establish an exact optimum.

The coordinate facet (orbit 1) gives ratio 1 to the recorded precision. All 1,190 remaining rows violate their local bound in numerical replay. The smallest nontrivial ratio is approximately 1.398574, the median across all rows is approximately 1.766001, and 19 witnesses give a ratio within 10⁻⁶ of 2.

## Orbit 2 has exact normalized optimum √3

The local bound is 4. Write the Bell operator as

```
F = U(C1+C2) + V(C1−C2)
U = B1(A0+A2) + B2(A2−A0)
V = −2 A1 B0.
```

The replay program expands this expression and checks all 27 coefficients. For self-adjoint local contractions and a unit vector ψ, the triangle and parallelogram inequalities give

```
||Uψ|| ≤ ||(A0+A2)ψ|| + ||(A2−A0)ψ|| ≤ 2√2
||Vψ|| ≤ 2
||(C1+C2)ψ||² + ||(C1−C2)ψ||² ≤ 4.
```

Apply Cauchy–Schwarz to the two inner products in the expectation of F. This gives an absolute upper bound of `sqrt(8+4) * 2 = 4 sqrt(3)`, independent of local dimension. Linearity extends it to mixed states. The following GHZ measurement phases attain the bound, as checked by exact integer arithmetic using [orbit2-ghz.json](orbit2-ghz.json).

```
A = (1, i, i)
B = (1, (1−i)/√2, (−1−i)/√2)
C = (1, (√2+i)/√3, (√2−i)/√3).
```

## Orbit 3 has a certified normalized interval

The local bound is 8. The two endpoints, rounded outward to 27 places, are

```
1.527390257656240630812168142 ≤ quantum supremum ≤ 1.527390257656240630812465375.
```

[orbit3-bounds.json](orbit3-bounds.json) stores exact fractions. The unrounded interval has strictly positive width less than 3 × 10⁻²². This result leaves open the exact optimum and whether a GHZ strategy is optimal.

**Lower bound.** [orbit3-ghz.json](orbit3-ghz.json) records nine rational half-angle tangents. For each one, t, the pair `((1−t²)/(1+t²), 2t/(1+t²))` gives the real and imaginary parts of a unit phase. Computing the real part of the product of one phase from each party gives the correlator exactly. This constructs the stated bound using three qubits.

**Upper bound.** [orbit3-sos.json](orbit3-sos.json) contains one positive common denominator D and three symmetric integer matrices N. For each site h, form a vector v of twelve self-adjoint monomials. Its first three entries are the three observables at h. The other nine are the products of one observable from each remaining party, with those parties in increasing order and their settings in lexicographic order.

The checker first verifies positive definiteness of each N using rational elimination. It then expands every ordered product to verify

```
Σ_h v_h† N_h v_h / D = γ I − F.
```

At each site the only reduction is cancellation of adjacent identical settings, using the involution relation. Operators on distinct sites commute. Different settings on the same site retain their order, including in words of length two. The constant coefficient in the expansion gives γ. Its ratio to 8 is the certified upper endpoint. Reversing all outcomes of one party negates the expression, so the same bound controls its absolute value.

For a local binary POVM, the difference M between the two effects is a self-adjoint contraction. On the same doubled local space for all settings, each M has a self-adjoint involution dilation with diagonal blocks M and −M and off-diagonal blocks √(I−M²). Under the embedding into the first copy, its compression is M. Each full correlator has one operator per party, so all correlators survive the simultaneous local dilations. The upper bound thus covers arbitrary local dimensions and binary POVMs in the tensor-product model.

The replay enumerates all 512 deterministic assignments to verify the local bounds for both special cases. The negative controls check that the proof tests reject a changed coefficient, a broken positive pivot and an altered SOS denominator, and that a corrupted measurement no longer reaches the published lower bound.
