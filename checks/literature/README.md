# Verify the crosswalk

From the repository root, run the Python standard-library check.

```sh
python3 -B checks/literature/check.py
```

It checks the CSV against the JSON, the deterministic local maxima and assignments, the
equality sets and affine ranks, and every coefficient of the 123 explicit relabelings.
The one valid nonfacet has ten equality vertices, which independently cap its affine
dimension at nine. This check begins with the released coefficient tensors.

## Regenerate the tensors from the cited versions

[rebuild.py](rebuild.py) uses Python and NumPy. Supply the seven following inputs from the
authors' public source files in a separate directory. A SHA-256 check in the program
protects against version or format changes. Third-party source bundles are not redistributed
here. An unpacker supporting 7z is needed for the BGP ancillary archive.

| Input file supplied by the reader | Versioned source |
|---|---|
| `sc_3_3_2.txt` | [1004.4146v3 source](https://arxiv.org/src/1004.4146v3), unpack `anc/website.7z`, then extract this file |
| `wbz.raw` | [quant-ph/0611083v3 source](https://arxiv.org/src/quant-ph/0611083v3), keep the original gzip bytes |
| `wz.raw` | [1112.2827v1 source](https://arxiv.org/src/1112.2827v1), keep the original gzip bytes |
| `sliwa.raw` | [quant-ph/0305190v1 source](https://arxiv.org/src/quant-ph/0305190v1), keep the original gzip bytes |
| `wbz2009.raw` | [0810.1169v1 source](https://arxiv.org/src/0810.1169v1), keep the original gzip bytes |
| `chen.raw` | [0808.2287v2 source](https://arxiv.org/src/0808.2287v2), keep the original gzip bytes |
| `dvp_sup.txt` | [2310.20677v3 source](https://arxiv.org/src/2310.20677v3), extract and rename `DVP24_sup.txt` |

The source directory is read-only. Set the shell variable `source_dir` to its location.

```sh
out=$(mktemp -d)
python3 checks/literature/rebuild.py "$source_dir" "$out"
cmp "$out/matches.csv" data/literature/matches.csv
cmp "$out/witnesses.json" data/literature/witnesses.json
```

For the BGP table the rebuild expands the Collins–Gisin probability expression with
`P(0|x) = (1 + A_x)/2` and compares both evaluations on all 512 deterministic
assignments. It parses the Wu–Żukowski, Śliwa and WBZ printed tables, and uses the
authors' antiperiodic extension for the DVP seeds. The WBBZ and Chen–Deng equations
and WBZ factored form are manual transcriptions recorded directly in the rebuild code.
A digest verifies the corresponding source version. Readers can compare those
transcriptions with the cited equation numbers.
