# zhyd

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![PyPI](https://img.shields.io/pypi/v/zhyd.svg)](https://pypi.org/project/zhyd/)

Fast hydrogen placement, H-orientation optimization, and pKa prediction for
macromolecular structures (mmCIF and PDB), written in Zig as an independent
from-scratch implementation of [reduce](https://github.com/rlabduke/reduce).

## Install

### Python & CLI (PyPI)

```bash
pip install zhyd
# or with uv
uv pip install zhyd
```

Optional structural-biology integrations:

```bash
pip install "zhyd[gemmi]"      # gemmi
pip install "zhyd[biotite]"    # biotite
pip install "zhyd[biopython]"  # biopython
```

The PyPI wheel bundles both the `libzhyd` shared library and the native `zhyd`
CLI binary. Prebuilt standalone CLI binaries are also attached to
[GitHub Releases](https://github.com/N283T/zhyd/releases).

### From source (Zig 0.17+)

```bash
zig build -Doptimize=ReleaseFast
zig build test --summary all
```

Outputs are written to `zig-out/bin/zhyd` and `zig-out/lib/libzhyd.*`.

To enable the optional LGPL-2.1 PROPKA 3.5.1 engine via
[zpropka](https://github.com/N283T/zpropka) (the default build is MIT-only and
fetches nothing):

```bash
zig build -Dpropka=true -Doptimize=ReleaseFast
```

## CLI quickstart

```bash
# Single structure (mmCIF or PDB, plain or .gz)
zhyd run input.cif -o output.cif
zhyd run input.cif.gz -d components.zccd -o output.cif.gz

# Common placement controls
zhyd run input.cif -o output.cif --ph 7.4 --strip-h --water
zhyd run input.cif -o output.cif --no-flip --bond-mode xray --state-json states.json

# Parallel batch processing
zhyd batch input_dir/ -o output_dir/ -j 4 --gz --timing

# Precompile a CCD dictionary for fast repeated loads
zhyd compile-dict components.cif.gz -o components.zccd

# Experimental pKa prediction (single file or parallel directory batch)
zhyd pka input.cif -o pka.json --determinants
zhyd pka input_dir/ -o pka_dir/ -j 8 --jsonl pka.jsonl
```

Run `zhyd <run|batch|pka|compile-dict> --help` for the full option list.

## Python API

See [python/README.md](python/README.md) for full examples.

```python
import zhyd

# Place & optimize hydrogens (file path, mmCIF/PDB string, or plain/gzip bytes)
res = zhyd.add_hydrogens("protein.cif", ph=7.4, include_state_report=True)
print(res.stats.n_placed, res.stats.n_residues)

# Reuse a compiled CCD dictionary across calls
with zhyd.ComponentDict.from_file("components.zccd") as ccd:
    res = zhyd.add_hydrogens("complex.cif", ccd_dict=ccd)

# Predict pKa values
pka = zhyd.predict_pka("protein.cif", determinants=True)
for site in pka.sites:
    print(f"{site.id.chain_auth}:{site.id.auth_seq_id} {site.id.comp_id} {site.predicted:.2f}")
```

Library integrations (`zhyd.integrations.{gemmi,biotite,biopython}`):

```python
import gemmi
from zhyd.integrations.gemmi import add_hydrogens, predict_pka

st = gemmi.read_structure("protein.cif")
st_h = add_hydrogens(st, ph=7.4)
pka = predict_pka(st)
```

## Protonation, pKa & control files

- **`--ph VALUE`** chooses macrostates from the MIT empirical pKa engine
  (`zhyd-empirical`, with `--empirical-mode parity` for PROPKA 3 parity or
  `-Dpropka=true` for PROPKA 3.5.1); explicit `--protonation` entries always
  win. Details and benchmarks live in
  [docs/specs/zhyd-protonation-pka.md](docs/specs/zhyd-protonation-pka.md),
  [docs/specs/zhyd-pka-empirical-engine.md](docs/specs/zhyd-pka-empirical-engine.md),
  and [docs/schema/](docs/schema/).
- **Protonation overrides** (`--protonation`):
  `chain:auth_seq[:ins] COMP STATE` — e.g. `A:57 HIS HIE`, `A:102 ASP PROTONATED`,
  `C:88 LYS NEUTRAL`, `D:5 CYS THIOLATE`.
- **Mover fixes** (`--fix`):
  `chain:auth_seq[:ins] COMP target value` — e.g. `A:57 ASN amide FLIP`,
  `A:88 HIS his HID_FLIP`, `B:14 SER OG 6`.

## Changelog

See [CHANGELOG.md](CHANGELOG.md).

## License & Citation

Released under the [MIT License](LICENSE). No source code from the original
[reduce](https://github.com/rlabduke/reduce) tool is used; please cite
[CITATION.cff](CITATION.cff) together with Word et al. (1999), *J. Mol. Biol.*
285, 1735–1747 ([doi:10.1006/jmbi.1998.2401](https://doi.org/10.1006/jmbi.1998.2401)).
