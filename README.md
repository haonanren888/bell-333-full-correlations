# Facet orbits of the three-party, three-setting full-correlation Bell polytope

**haonanren** · Technical report and research data · December 2026

[Read the report (PDF)](paper/paper.pdf) · [Facet representatives](data/classical/reps.txt) · [Literature matches](data/literature/matches.csv) · [Quantum witnesses](data/quantum/ghz-witnesses.csv)

Three parties each choose one of three binary measurements. Keeping only the 27 three-party correlators gives a local polytope with 128 distinct deterministic vertices. We find **166,693,086 facets in 1,191 orbits** under permutations of parties and local settings, and local outcome flips. Each row of the catalogue gives one inequality, its local bound and the number of facets it represents.

The classical enumeration and the evaluation of quantum violations answer different questions. The classical completeness check follows every ridge of each facet representative and checks that the adjacent facet belongs to the catalogue. On the quantum side, the nine GHZ measurement settings per row give attainable values up to the precision of the numerical replay. They do not establish the quantum optimum for all 1,191 rows.

## Two certified quantum bounds

| Orbit | Quantum value divided by the local bound | What is established |
|---|---|---|
| 2 | √3 | An analytic upper bound and an explicit strategy attain the same value. |
| 3 | Between 1.527390257656240630812168142 and 1.527390257656240630812465375 | An explicit GHZ lower bound and a dimension-independent upper bound differ by less than 3 × 10⁻²². Exact equality remains open in this work. |

Orbit 3 is H21 in [Wu and Żukowski’s paper](https://doi.org/10.1103/PhysRevA.85.022119), which reported 1.52739. The [coefficient crosswalk](data/literature/matches.csv) links 63 orbits to previously published expressions or reconstructions. It makes no priority claim for the remaining 1,128.

## Reproduce the results

From the repository root, run the following Python checks. They need no network access or numerical optimizer.

```sh
python3 -B checks/classical/check.py
python3 -B checks/literature/check.py
python3 -I -B checks/quantum/verify.py
python3 -I -B checks/quantum/negative_controls.py
```

The first command checks ranks, symmetry classes and orbit sizes. The full adjacency closure has its own [C verifier](checks/classical/verify.c). See the [classical instructions](checks/classical/README.md) for the full run and the shorter single-orbit check. The [quantum notes](data/quantum/README.md) specify the measurement convention, the certificate identities and how rounding enters the numerical table.

A separate [exact replay for the fixed Mermin facet](checks/classical/mermin-neighborhood/) regenerates its 64 vertices and enumerates all 135,678 ridges without reading the catalogue. The resulting masks match the catalogue-derived neighborhood one for one. This checks one facet, not the global catalogue.

## Contributions and citation

haonanren directed the project and made research and publication decisions. AI assistants developed code, ran calculations and cross-checks, and helped draft the report and documentation. AI assistants are not listed as authors. This release is a public technical report with companion data and code. It has not undergone journal peer review.

Cite the archived version as haonanren (2026), *Facet orbits of the three-party, three-setting full-correlation Bell polytope*, version 1.0.0, Zenodo. [Version DOI](https://doi.org/10.5281/zenodo.24965972) · [Citation metadata](CITATION.cff)

## Licenses

The original report and research data use CC BY 4.0. The original verification code uses MIT. Third-party expressions and other cited material retain their applicable rights and source attributions. [License scope and texts](LICENSE)
