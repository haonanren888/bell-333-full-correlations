# Crosswalk to selected published inequalities

[matches.csv](matches.csv) contains 128 source records. Equation and table labels are
version-specific. [witnesses.json](witnesses.json) adds the 27 integer coefficients for
each record, a deterministic assignment attaining the computed maximum, and the explicit
relabeling when the expression matches a facet. The CSV and JSON are keyed by `family`
and `label`. The paper sources themselves are available from the authors through the
versioned links below.

| Family | Version and location | Records | Matched |
|---|---|---:|---:|
| BGP | [Bancal, Gisin and Pironio](https://arxiv.org/abs/1004.4146v3), ancillary website archive, `sc_3_3_2.txt` | 33 | 33 |
| WZ_print | [Wu and Żukowski](https://arxiv.org/abs/1112.2827v1), printed appendix H rows | 34 | 33 |
| WZ_from_Sliwa | [Śliwa](https://arxiv.org/abs/quant-ph/0305190v1), 46 two-setting inequalities, reconstructed using [Wu and Żukowski](https://arxiv.org/abs/1112.2827v1), Sec. III | 46 | 46 |
| WBZ_print, WBZ_factored, WBZ_coordinate | [Wieśniak, Badziąg and Żukowski](https://arxiv.org/abs/quant-ph/0611083v3), nine explicit formulas, factored Eq. (27) and the coordinate bound | 11 | 8 |
| WBBZ_2009 | [Wu et al.](https://arxiv.org/abs/0810.1169v1), Eq. (18) | 1 | 1 |
| CD_2009 | [Chen and Deng](https://arxiv.org/abs/0808.2287v2), Eq. (5) | 1 | 1 |
| DVP_sup | [Designolle, Vértesi and Pokutta](https://arxiv.org/abs/2310.20677v3), supplemental seeds GHZ3_2 and GHZ3_3 | 2 | 1 |

Of the 82 source records taken from explicit expressions or coefficients, 77 match
62 orbits. The 46 reconstructions add orbit 29. In all, 123 matches cover 63 different
orbits. The other 1,128 catalogue entries remain outside this comparison. Their priority
status is undetermined. The 33 BGP records comprise 18 symmetric inequalities using
all settings, 13 supplementary inequalities and two symmetric lower-setting examples.

Four expressions transcribed literally from the cited preprint versions permit a local
assignment above the printed bound. The three WBZ Eqs. (28), (30) and (32) give maxima
6, 8 and 8 against 4. WZ_print H35 gives 12 against 8 when the consecutive “−+2” is
read as −2. The witness for each appears in the JSON. The calculation leaves later
versions, editorial corrections and journal typography open. The DVP GHZ3_3 seed gives a
valid bound of 36. The ten saturating vertices have affine dimension 9 in the full
27-dimensional space.

## Fields and conventions

`source_line` is the physical line in the specific source TeX or ancillary text file.
`source_bound` (with the denominator cleared) and `coeff_xyz` use the original source
normalization after conversion to correlation coordinates. `gcd` is their common
positive divisor. `local_max` is the maximum on the 128 distinct deterministic vertices.
`saturated` counts vertices satisfying equality at the stated source bound, and
`affine_rank_at_source_bound` is their affine dimension (null for an empty set).
`bgp_group` records the BGP author's symmetric/supplementary grouping with a separate
label for the two lower-setting examples. For such records `source_scenario` reproduces
the heading of the relevant block in the author's table. Blank orbit IDs indicate a
counterexample or a valid nonfacet.

For a match, let the three output indices be `t`. Set
`old[axes[j]] = settings[j][t[j]]` and multiply the three
`output_signs[j][t[j]]`. Multiplying the source coefficient at `old` by this product
gives `gcd` times the catalogue coefficient at `t`.
[Run the checks](../../checks/literature/README.md) to verify every sign and index.
