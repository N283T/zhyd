# zhyd (Python)

Python bindings for [zhyd](https://github.com/N283T/zhyd) — fast hydrogen placement, H-orientation optimization, and pKa prediction for mmCIF and PDB structures powered by Zig.

## Installation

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

From a local source checkout (requires Zig 0.17.1+):

```bash
zig build -Doptimize=ReleaseFast
uv pip install -e ./python
```

## Quickstart

### Add and optimize hydrogens (in-memory or file-to-file)

```python
import zhyd

# From a file path (supports .cif, .cif.gz, .pdb, .pdb.gz)
res = zhyd.add_hydrogens("protein.cif", ph=7.4)
print(res.stats.n_placed, res.stats.n_residues)
protonated_cif = res.text

# Directly from an in-memory mmCIF or PDB string / bytes
res = zhyd.add_hydrogens(cif_string, strip_h=True, include_state_report=True)

# Direct file-to-file (supports .gz output)
stats = zhyd.add_hydrogens_file("protein.cif.gz", "protein_h.cif.gz", ph=7.4)
```

### Reuse a CCD / SDF dictionary across many calls

```python
with zhyd.ComponentDict.from_file("components.zccd") as ccd:
    res = zhyd.add_hydrogens("complex.cif", ccd_dict=ccd)
```

### Batch directory processing

```python
batch = zhyd.batch_add_hydrogens("structures/", "structures_h/", n_threads=4)
print(f"{batch.successful}/{batch.total_files} in {batch.total_time_ms:.1f} ms")
```

### Predict protein pKa values

```python
pka = zhyd.predict_pka("protein.cif", determinants=True)
for site in pka.sites:
    print(f"{site.id.chain_auth}:{site.id.auth_seq_id} {site.id.comp_id} {site.id.site} = {site.predicted:.2f}")
```

### Library integrations

```python
import gemmi
from zhyd.integrations.gemmi import add_hydrogens, predict_pka

st = gemmi.read_structure("protein.cif")
st_h = add_hydrogens(st, ph=7.4)
pka = predict_pka(st)
```
