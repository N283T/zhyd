# zhyd — hydrogen placement and H-orientation optimization for mmCIF/PDB structures (Zig port of [reduce](https://github.com/rlabduke/reduce); cctbx reduce2 and ChimeraX `addh` as oracles)

## Checks

```bash
zig build test --summary all        # all unit + integration tests; pass = no failures
zig build -Doptimize=ReleaseFast    # use for any timing or batch run
zig build -Dpropka=true             # optional PROPKA 3.5.1 engine (see Invariants)
```

Usage: `zhyd run|batch|pka ...` (see `README.md`). `--validate` on `run` prints post-placement diagnostics.

H placement vs. oracles (scripts are `uv run --script`; inputs in `examples/data/`, outputs under `examples/result/`):

```bash
./scripts/chimerax_addh.py                          # ChimeraX addh reference -> examples/result/chimerax_addh/
(cd scripts/reduce2 && pixi run python run_reduce2_batch.py)  # reduce2 reference; setup in scripts/reduce2/README.md
./scripts/compare_h_3way.py [--detail AF-P0A9J6]    # zhyd vs reduce2 vs ChimeraX
./scripts/compare_h.py zhyd.cif other.cif           # pairwise, equivalent-H aware
```

reduce2 uses different default bond lengths, giving a systematic ~0.12 Å offset: judge agreement by the ≥1.0 Å column (orientation/flip differences), not <0.1 Å.

pKa (`zhyd pka`, `run --ph`): PROPKA oracle, engine parity (`compare_engines.py`, exit 1 = parity gate failed), PKAD-R evaluation, the external set and calibration are all in `scripts/pka/README.md`; the literature set is in `scripts/pka/eval/`.

## Reference & data

- PKAD-R, PKAD-3, KaML-ESM sets: download yourself; never commit them (licensing). Only the literature CSV and fitted params (`scripts/pka/params/`) are in the repo.
- The external pKa set is a final check: every look makes it less independent, so use it sparingly. SNase and external rows are reported only as `stress:*`.
- pKa specs: `docs/specs/zhyd-protonation-pka.md`, `docs/specs/zhyd-pka-empirical-engine.md`.

## Invariants

- Default build is MIT-only. zpropka (LGPL-2.1) is a lazy dependency fetched by URL+hash in `build.zig.zon` only with `-Dpropka=true`; never import it, PROPKA source or PROPKA parameters into the default build. The pKa harness talks to PROPKA only as a subprocess.
- `zhyd pka <dir>` reports are byte-identical to running each file alone with the same options.
- Carboxylic/sulfonic acid H from the CCD is not placed (deprotonated).
- Bond topology precedence: `place/topology.zig` for the 20 AAs, then CCD, then SDF, then distance-based inference.
- Chemistry flags: `place/chemistry.zig` for the 20 AAs + 8 standard nucleotides; other atoms get element defaults, and CCD-described residues add charged acid O and lone-pair N acceptors (`ccd_derive.heavyAtomFlags`).
- Terminal detection: chain boundary + `is_chain_break_before` from `_pdbx_poly_seq_scheme`.

## Gotchas

- Atom names are PDB 4-char space-padded `[4]u8`; compare via `nameSlice()`.
- Altloc `' '` means blank/shared. Placement is conformer-aware: `findAtomPos(mdl, res, name, target_altloc)`.
- `MoverHint` is stored on the Atom from the PlacementPlan and drives mover generation; `ParentMeta` copies altloc/occupancy/b_factor from the parent heavy atom to the placed H.
- Flippers mark an absent H with the sentinel `ABSENT_H_POS = (1000,1000,1000)`; test with `isAbsentH()`, never treat it as a coordinate.
- The optimizer runs singleton and fine search sequentially; `n_threads` is reserved and internal parallelism is a TODO (`optimize/optimizer.zig`). Batch parallelism is per file. `--engine propka` always runs on one thread.
- Known limits: distance-based bond inference cannot detect aromatic rings (bond order promotion uses valence heuristics only); state-dependent chemistry for flip movers is per-orientation flags only.
