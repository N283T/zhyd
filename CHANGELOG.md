# Changelog

All notable changes to zhyd will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [0.6.0] - 2026-12-23

### Added
- **Python API and `libzhyd` C ABI shared library**: `build.zig` now builds
  `libzhyd.{dylib,so,dll}` (`src/c_api.zig`), and `python/` provides the `zhyd`
  CFFI package (`add_hydrogens`, `add_hydrogens_file`, `batch_add_hydrogens`,
  `predict_pka`, reusable `ComponentDict`, `compile_dict`, bundled native CLI)
  plus optional `gemmi`, `biotite`, and `biopython` integrations
- In-memory pipeline helpers (`run.processSourceToBuffer`,
  `pka_run.processSourceToBuffer`, `gzip.decompressSlice*`,
  `batch.runWithResult`)
- GitHub Actions CI (`ci.yml`) and multi-platform wheel / PyPI / CLI release
  automation (`publish.yml`)

### Changed
- **Optimizer parallelism and performance**: restored intra-structure
  parallelism over multi-mover cliques, singletons, and fine search via
  `ThreadPool` with per-worker arenas; lowered `brute_force_limit` from
  1,000,000 to 4,096; reordered static scorer arrays into a 3.5 Å
  cell-contiguous SoA layout; replaced $O(R \cdot N)$ mover lookup with an
  $O(N_H)$ CSR index; added LPT (largest-file-first) batch scheduling,
  `splatByteAll` CIF writer padding, and faster CCD loop skipping (~1.5–2.5×
  faster end-to-end on representative structures)
- **pKa performance**: replaced $O(G \cdot N)$ desolvation scan with a
  cell-sorted heavy-atom grid and sqrt-free $d^4$ distance evaluation, plus a
  3D group grid and prefilters in the empirical engine (~1.9× faster)

### Fixed
- **Optimizer correctness**: `his_flip` now moves `HD2`/`HE1` with ring flips
  and uses `CG` for `HD1` geometry (~18° fix) while keeping 2-state `HIE`/`HID`
  under `--no-flip`; carboxyl protonation uses syn tetrahedral geometry with
  `donor+acceptor` flags; propagated `orientation.flags` into singletons and
  fine search without mutating `model.atoms` during table construction; fixed
  monovalent H bonding, absent mover H resolution, `altloc` compatibility
  filtering, `pairDotScore` near-zero/engulfed edge cases, `CellList` overflow
  guards, and numeric `0|1` HIP entries in `--fix`
- **Placement, parsers & writers**: fixed nucleotide `H5'`/`H5''` prochirality,
  `sugar_h2xr2` dihedrals (±120°), implicit phosphodiester `O3'`/`P` links
  (eliminating spurious mid-chain `HO3'` on `PSU`/`OMG`), N-terminal `PRO`
  mover hint, `PCA` lactam amide H, CCD/distance element and valence handling
  (`Hg`/`Ho`/`Hf`/`He`, `CL`/`BR`/`SE`, `Si`, aromatic `.Har`, triple bonds,
  phosphodiester deprotonation, benzene allene prevention), single-row CIF
  `.pair` records, PDB v3 4-char H vs `HG` inference and `--strip-h`
  `header_links` preservation, CIF quoting / formal charge handling, PDB
  serial/resSeq wrapping, and thread-local `std.Io.Threaded` usage
- **pKa & `--ph`**: handled `entity_type == .unknown` standard polymer residues
  and `"H2O"`, fixed `HIS–AMD` sequence-order asymmetry, C-terminal cap virtual
  atom guard, halogen ion charges (`F, Cl, Br, I => -1`), `_struct_conn`
  loading in `zhyd pka`, exact `residue_idx` matching in `ph_states` (no
  cross-chain override leakage), and neutral `LYS` `NZ` `nh2_rotator` + `DA`
  flags
- **Build & gzip**: verified CRC32/ISIZE trailers, streaming size caps, and
  multi-member gzip support; fixed `SSBOND`/`LINK`, `hxr2_planar`,
  `ABSENT_IDX`, phosphorus radius, and bond-length gating; fetched optional
  `zpropka` (`-Dpropka=true`) by URL and hash instead of a local checkout

## [0.5.0] - 2026-11-26

### Added
- `run --ph` and `batch --ph` take `--empirical-mode parity` to choose
  protonation states from the PROPKA 3 model instead of the recalibrated
  zhyd mode (the default). The applied state report (`--state-json`) now
  records the pKa parameter version behind the states in
  `parameter_version` (null without `--ph`)
- `zhyd pka --determinants` (empirical engine): each site's report lists its
  per-partner side-chain, backbone and Coulomb contributions (partner
  residue, group type, term, value), as PROPKA's determinants do. They add up
  to the `hydrogen_bond` and `electrostatic` terms; other values are unchanged
- Q10 for the empirical engine (opt-in, `--empirical-fixes Q1,...,Q10`):
  exact coupled microstates for each connected component of up to 12 groups
  joined by iterative pairs, instead of iterated pair assignments. The shift
  is reported as the `coupling` term. It is not in the default set: it
  changes MAE by under 0.01 and protonation states not at all
- `scripts/pka/score_states.py`: per-kind agreement of the default and the
  `run --ph` states with experiment, changed sites right/wrong and a
  bootstrap interval for the net gain. Phase 4 in the protonation spec now
  reports it on the fitting rows, the SNase stress set and the literature set

### Changed
- Requires Zig 0.17 (was 0.16). Output is byte-identical to the 0.16 build
- Carboxylic and sulfonic/sulfuric acids on CCD ligands are deprotonated:
  their acidic H is no longer placed and the terminal oxygens are charged
  acceptors, as for Asp/Glu and the C-terminus. Phosphates are unchanged
- Lone-pair N on CCD/inline/SDF residues (pyridine-like and imine N,
  nitriles, non-conjugated tertiary amines) and the ring N of standard
  nucleotides are scored as H-bond acceptors; nucleotide OP1/OP2 are charged

### Fixed
- Amide and urea N-H on CCD ligands are placed in plane (sp2) instead of
  tetrahedrally
- Oxygens and other atoms outside the 20 standard amino acids (ligands,
  water, nucleic acids) got no acceptor flag or element radius during rotor
  scoring, so OH rotors never turned toward them

## [0.4.0] - 2026-11-13

### Changed
- Cliques beyond the brute-force limit are solved exactly by variable
  elimination over their score tables instead of iterative greedy search,
  which stays only as a fallback when an elimination table would exceed
  4,000,000 entries. All 19 such cliques in the 100-structure set are now
  solved exactly. The run summary reports an "elimination" count
- **Atom-pair scores are reduce's dot score, integrated in closed form**
  (`scorer.pairDotScore`). The old pair score judged the whole pair by its
  center distance: an H-bond whose center overlap passed the 0.6 A allowance
  (H...O below about 1.85 A, the usual OH H-bond) became a full bump of -3.5.
  reduce scores dots on the H surface and only penalizes the overlap beyond
  the allowance. Scores are now in reduce's units (square Angstroms), which
  the flip penalties already assumed. On the 100-structure set H-bonds go
  from 143,750 to 152,174 (reduce -NUClear: 151,794); Ser OG H-bonds go from
  2,203 to 4,783 (4,828) and Thr OG1 from 3,021 to 5,515 (5,034)
- Atoms within three bonds of a mover atom are no longer scored against it,
  as in reduce. Bonds are inferred from covalent radii. The 1-4 terms changed
  with the torsion and pushed OH groups away from orientations eclipsing CA
- Two charged atoms only H-bond when their charges are opposite, as in reduce
- **Methyl groups are no longer optimized.** They stay staggered as placed.
  The score has no torsion term, so optimization turned 21 % of methyls
  eclipsed (24,425 of 116,224 on the 100-structure benchmark set), and their
  movers (about 65 % of all movers) joined most of a large protein into one
  clique that only got the greedy search. `methyl_rotator` and
  `aromatic_methyl` mover kinds are gone; fix-file entries for methyl groups
  now match no mover
- The interaction graph joins two movers only when some atom of one, in any
  orientation, is within scoring range (radius sum + 0.5 A) of some atom of
  the other, instead of within 6 A at the current positions. Components are
  therefore independent and are optimized exactly; the brute-force limit is
  raised from 100,000 to 1,000,000 states. On the 100-structure set, greedy
  cliques drop to 19 and 9qr3 goes from one 8,933-mover clique to 588
  brute-force cliques and 1,706 singletons
- NH3+ rotators use 0/30/60/90 degree orientations (fine search +-15 degrees
  in 5 degree steps). The old 0/+60/-60 set had two identical orientations
  under the group's 3-fold symmetry. NH3+ fix-file indices change meaning
- **Renamed from zreduce to zhyd** (repository, executable, Zig module and
  package). The scope now covers protonation states and pKa, not only
  reduce-style hydrogen placement. No `zreduce` alias is kept. The mmCIF
  output's log category is now `_zhyd_log` (was `_zreduce_log`) and its
  data block `data_ZHYD`; `scripts/pka` options `--zreduce` are now `--zhyd`

### Added
- `evaluate.py` reports error by experimental-shift bin, a fixed reference
  null model, protonation-state accuracy at pH 7 and how many state flips
  (sites whose state differs from the reference pKa) are predicted
- `CITATION.cff` and `THIRD_PARTY_NOTICES.md`
- `zhyd pka <dir>` batch mode: one `<stem>.json` per structure file,
  byte-identical to single-file runs, in parallel (`-j N`; PROPKA engine on one
  thread), with a per-file `--jsonl` log; failed files do not stop the batch
- `--timing` for `run`, `batch` and `pka`: per-stage timing breakdown (read,
  parse, chemistry, place, optimize, validate, pKa, write), wall time, and file
  count/throughput in batch modes, on stderr
- Generic `ThreadPool` (`src/thread_pool.zig`, adapted from zsasa); `batch`
  now runs its workers on it
- `zhyd-empirical-v1.2`: CYS, TYR and HIS parameters refitted on PKAD-R merged
  with the external set (`scripts/pka/merge_sets.py`,
  `calibrate_empirical.py --rows all --nested-folds`), kept by nested
  cluster CV; fit record `scripts/pka/params/zhyd-empirical-v1.2.json`
- `scripts/pka/external_set.py` builds an external pKa test set from PKAD-3_V2
  and the KaML time-stamped set with no PKAD-R structure or 30 % sequence
  homolog; results for all engines are in the empirical-engine spec
- `zhyd pka` without PROPKA now defaults to the empirical engine in zhyd
  mode (now `zhyd-empirical-v1.4`); `--engine builtin` keeps the v0.2 model,
  which `--model-only` selects implicitly
- `run --ph VALUE` (also `batch`): protonation states from the empirical
  engine's predicted pKa at that pH (HIS → HIP, ASP/GLU → protonated,
  LYS → neutral, CYS → thiolate; TYR, ARG and termini keep their defaults).
  The optimizer still picks tautomers and orientations: a pKa-derived HIP
  keeps a two-orientation ring flip, and a protonated Asp/Glu gets a new
  `carboxyl_flip` mover that picks the oxygen. `--protonation` entries win.
  `PROTONATED` is a new ASP/GLU override state and `carboxyl` a new fix-file
  target. Output without `--ph` is unchanged (#276)
- Q9 correction in zhyd mode: an acid–base pair interaction is weighted by
  the ion-pair population of the proton-transfer equilibrium instead of
  being switched fully on or off, which removes a threshold jump in the
  coupled pKa (HCA II His107: 10.87 → 6.80, experiment < 3.5) (#277)
- `zhyd-empirical-v1.4`: CYS, TYR and HIS refitted with Q9 and a desolvation
  scale floor of 0.5 (fit-row MAE 0.7612, best so far; literature set pH 7
  state agreement 36/38); fit record `scripts/pka/params/zhyd-empirical-v1.4.json`
  (#277). `zhyd-empirical-v1.3` (#275) recalibrated the table from the parity
  values
- Literature pKa evaluation set `scripts/pka/eval/literature-2026-11.csv`
  (47 rows with upper bounds) and `scripts/pka/score_literature.py`, which
  scores point MAE, upper bounds and protonation state at a pH (#275)
- Experimental, independently implemented staged protein pKa predictor for
  ASP/GLU/HIS/LYS/CYS/TYR and peptide termini (`zhyd pka`), with explicit
  model, burial, hydrogen-bond, electrostatic, and mean-field coupling terms
- Versioned `zhyd.protonation.v1` JSON schema and `run --state-json` sidecar for
  applied residue states, formal charges, and provenance
  - Disulfide-bonded cysteines are excluded from pKa sites and reported as
    `disulfide_bonded` (source `covalent_bond`) in the state report
  - Disulfide and metal-coordinated residues are listed in `excluded_sites`
    with a reason; `run --state-json` warns on metal ligands
  - Crystal waters no longer count toward burial or hydrogen-bond terms
  - Parameter set `zhyd-pka-protein-v0.2`, fitted on the PKAD-R training split
    (`scripts/pka/params/`); `pka --parameters PATH` loads a custom set
  - PKAD-R normalization, structure fetch, prediction join, and calibration
    scripts (`scripts/pka/pkadr.py`, `scripts/pka/calibrate.py`)
- Optional PROPKA 3.5.1 engine for `zhyd pka` via the LGPL-2.1 zpropka
  package (`zig build -Dpropka=true`, `--engine propka|builtin`,
  `--propka-keep-waters`); output matches `propka3` on 185 PKAD-R structures
  (14,291 sites, max |Δ| 0.005 = PROPKA's print rounding). The report records
  the engine; ARG sites are reported by this engine
- CYS bonded to a non-cysteine heavy atom is excluded as `covalently_bonded`;
  metal ligands are classified before disulfides, so `_struct_conn` metalc
  flags no longer make a metal-bound CYS look like a cystine
- Values outside -5..20 are kept but flagged `pka_outside_physical_range`
- External PROPKA oracle and cluster-split PKAD-R evaluation harness under
  `scripts/pka/`
- Specification for an MIT empirical pKa engine that reproduces the PROPKA 3
  protein model from a written description (clean-room protocol, parity
  quirks, acceptance gates): `docs/specs/zhyd-pka-empirical-engine.md`;
  `scripts/pka/compare_engines.py` compares two zhyd pKa reports site by site
- Experimental MIT empirical pKa engine, parity mode (`zhyd pka --engine
  empirical`, `src/pka_empirical/`), implemented from that specification
  with PROPKA used only as a black-box oracle; 99.84 % of 19,598 protein
  sites on 185 PKAD-R structures within 0.02 of PROPKA (spec r2 records the
  inferred rules and remaining deviations)
- zhyd mode of the empirical engine (`--empirical-mode zhyd`): corrections
  Q1–Q8 of the parity quirks, each behind its own switch
  (`--empirical-fixes Q1,..|none` for ablation), all adopted (spec r4), and
  a recalibrated table `zhyd-empirical-v1.1` (CYS and TYR model pKa and
  desolvation scale, fitted on the PKAD-R train split with
  leave-one-cluster-out CV; test MAE 1.170 → 0.712). Parity remains the
  default and its output is unchanged
- `zhyd pka --engine empirical --empirical-mode zhyd --parameters PATH`:
  per-site model pKa and desolvation scale overrides (JSON with its own
  version; unknown keys rejected)
- `scripts/pka/calibrate_empirical.py`: grid fit with leave-one-cluster-out
  CV for one site kind of the empirical engine
- `pkadr.py predict --extra-arg ARG` (repeatable) passes extra options to
  `zhyd pka`
- SDF/MOL V2000 parser (`src/sdf.zig`) for providing ligand topology for compounds not in the CCD (#257)
  - `-s, --sdf PATH` flag on `run` and `batch` subcommands
  - Multiple molecules per file (separated by `$$$$`), molecule name used as comp_id
  - `M  CHG` charge parsing, V2000 atom/bond blocks
- Distance-based bond inference fallback (`src/place/distance_derive.zig`) for residues with no dictionary entry (#257)
  - Automatic last-resort when no CCD, SDF, or inline dict entry exists
  - Bond detection via covalent radii (1.3× tolerance, 2.5 Å cap)
  - Valence-rule bond order promotion (C=O > C=N > C=C priority)
  - Synthetic hydrogen generation for `ccd_derive.derivePlans()` consumption
  - Diagnostic output: `note: N residues used distance-based bond inference`
- Placement fallback chain: hardcoded → inline dict → SDF dict → CCD → distance-based inference (#257)
- `--nterm MODE` flag on `run` and `batch` to control N-terminal protonation (#251)
  - `auto` (default): NH3+/NH2+ on chain-first residues only, break-amide on gaps (matches ChimeraX addh, unchanged from prior behavior)
  - `aggressive`: NH3+/NH2+ on both chain-first and chain-break residues (matches reduce2 `first_in_chain`)
  - `neutral`: non-PRO real N-termini get a neutral NH2 (H2/H3 at gauche ±60°, no positive charge flag). PRO is an exception: it keeps the NH2+ geometry and positive charge flag because its secondary amine is protonated at physiological pH.
- `placeNtermNH2Neutral` in `src/place/terminal.zig` for neutral primary amine placement
- `NtermMode` enum re-exported from `zhyd.place` for library callers, with `treatsBreakAsNterm` and `placesPositiveCharge` predicate methods consolidating mode-dependent dispatch

### Fixed
- **Hydroxyl H without a named plan were never optimized**: the 3'-terminal
  HO3' of DNA/RNA and OH placed by distance-based bond inference (ligands
  without a dictionary entry) got no rotator. Their center and axis now come
  from coordinates. Ligand H named `H1`/`H2`/`H3` (e.g. in FAD) are no longer
  mistaken for N-terminal amine H (#273).
- **PDB output wrote residue numbers with a plus sign** (`ALA A  +1`): Zig
  0.16 prints `+` for positive signed integers formatted with a width. Every
  PDB written since the Zig 0.16 migration is affected
- Added H on ligands and other non-polymer residues are written as `HETATM`
  in PDB output too, like the residue's own atoms
- **CCD-derived H on the same atom were placed on top of each other.**
  Methyl and methylene H of ligands and other components placed from a
  dictionary all got the same fixed dihedral, so e.g. the three H of each
  heme methyl coincided. Bond angles and dihedrals now come from the
  component's ideal coordinates, or, when it has none (inline or
  distance-derived components, CCD entries without ideal coordinates), are
  spread over the staggered positions. Methylene H are placed against an
  explicit second neighbor, which also places the propionate CH2 H of heme
  that were skipped for a missing reference atom (4hhb: 14 skipped H -> 0)
- Added H on ligands, waters and other non-polymer residues were written as
  `ATOM` with the residue number in `label_seq_id`; they now copy
  `group_PDB` and `label_seq_id` from their residue (`HETATM`, `.`)
- Fix-file entries that match no mover (a typo, a methyl group, a residue
  missing from the model) now log a warning instead of being ignored silently
- The run summary no longer calls H skipped for a missing reference atom a
  "potential plan bug"; truncated side chains are the usual cause, and reduce
  skips the same H
- Optimization was slow on structures with large cliques: brute force rescored
  every clique mover for every orientation combination, and every mover score
  scanned all movers in the model. Brute force now tabulates per-mover and
  per-pair scores once, and each mover keeps a precomputed list of movers it
  can interact with. Output is unchanged (byte-identical on the 100-structure
  benchmark set except one Lys NH3+ whose three H labels permute); 8edu goes
  from 54 s to 0.3 s and the whole set from 456 s to 13 s of CPU time
- Absent His H atoms parked at `ABSENT_H_POS` were scored against each other
  and counted in mover bounding radii and the interaction graph; they are now
  skipped. The bump terms they added were the same for every candidate, so
  chosen orientations do not change
- `--json` logs for multi-model runs could contain NUL bytes in chain and
  residue names: `MoverSnapshot.chainLabel`/`compId` returned slices into a
  by-value copy of the snapshot
- `batch --jsonl` kept only the last few lines: each line was written at file
  offset 0 and overwrote the previous ones; lines are now appended
- `_entity` written as key-value pairs (single-entity files) now sets residue
  entity types; such files previously had no polymer residues and no pKa
  sites (#264)
- Protonation override files now use a bounded whole-file read, avoiding Zig
  0.16 `EndOfStream` failures on ordinary short control files
- N-terminal PRO residues now actually receive NH2+ hydrogens (H2, H3) during hydrogen placement. Previously the dispatch required a backbone amide plan in the residue's standard plan list, but PRO has no such plan (its N is already bonded to CA and CD), so `placeNtermNH2Pro` was effectively dead code and N-terminal PRO received no backbone H at all. Uncovered during review of #252.
- N-terminal NH2 groups are now optimized as rigid-body pairs instead of as two independent single-H rotators (#253). A new `rotate_nh2` mover hint and `nh2_rotator` mover kind bundle H2/H3 so both atoms rotate together around the N-CA axis. Previously `placeNtermNH2Pro` and `placeNtermNH2Neutral` tagged each H with `.rotate`, causing `mover_gen` to emit two independent single-H rotators that sampled the same axis independently and destroyed the HNH angle set by the placer. The fix applies to both N-terminal PRO (all modes) and non-PRO neutral N-termini.
- `NtermResult` now carries a `missing_ref` counter that the placer tallies into `PlacementResult.n_skipped_missing_ref` (#254). Previously `placeNtermNH3`, `placeNtermNH2Pro`, `placeNtermNH2Neutral`, and `place3primeOH` silently returned `{ 0, 0 }` when required backbone atoms were missing at the target altloc, so the terminal-H shortfall was invisible in the run summary. The existing "N H skipped due to missing reference atoms" warning now covers the N-terminal path too.

## [0.3.0] - 2026-03-30

### Added

#### Performance Optimization
- Mover centroid early-exit: skip distant mover-vs-mover scoring using precomputed bounding spheres (#46)
- Multithreaded singleton and fine-search optimization via `std.Thread.Pool` (#46)
- SIMD Vec3 operations using `@Vector(4, T)` for dot/sub/add (#46)
- Schraudolph's fast exp approximation for contact scoring (#46)
- Structure-of-Arrays (SoA) layout for cache-efficient scoring (#46)
- Fixed-point integer arithmetic for mmCIF float formatting (#46)

#### Batch Processing
- `zreduce batch` subcommand for directory-level parallel processing (#47)
- File-level parallelism with atomic work-stealing and per-thread arena allocators (#47)
- Optional `--jsonl` aggregated JSONL log with mutex-protected streaming writer (#47)
- CCD dictionary loaded once and shared read-only across worker threads (#47)
- Configurable thread count (`-j N`) with auto-detect default (#47)

### Changed
- CLI refactored to subcommand structure: `zreduce run` (single file) and `zreduce batch` (directory) (#47)
- Processing pipeline extracted to `run.zig` as reusable `processFile()` (#47)
- `OptConfig` gains `n_threads` field (0 = auto-detect, batch sets to 1) (#47)
- Scoring logic extracted from `optimizer.zig` to `scoring.zig` (#46)

### Fixed
- CellList `GridTooLarge` handled with pairwise fallback instead of panic (#45)
- `writeFixedFloat` guarded against NaN/Inf with `std.fmt` fallback (#46)
- `scoreMover` buffer overflow check at runtime instead of elided `debug.assert` (#46)
- Thread pool initialization guard covers both singleton and fine-search phases (#46)

### Performance

| Structure | Before | After | Speedup |
|-----------|--------|-------|---------|
| AF-P0A9J6 (309 res) | 49s | 0.03s | 1600x |
| AF-P22523 (1486 res) | 5m17s | 0.39s | 810x |
| AF-P76347 (2339 res) | 3.1s | 1.0s | 3.2x |

Batch: 4370 E. coli proteome structures in 72s (10.5x CPU utilization).

## [0.2.0] - 2026-03-29

### Added

#### Placement Quality
- Duplicate hydrogen prevention with (name, altloc) duplicate key (#12)
- Parent atom metadata inheritance (altloc, occupancy, b_factor) for placed H (#12)
- Bond-graph-based neighbor inference replacing distance-only 1.9A cutoff (#14)
- Bond topology tables for all 20 standard amino acids (#14)
- Residue/atom-specific chemical typing (donor, acceptor, aromatic, charge) (#15)
- Terminal chemistry: C-terminal/OXT handling, N-terminal positive charge (#18)
- Conformer-aware placement with per-altloc atom lookup and blank fallback (#13)
- Insertion code (`pdbx_PDB_ins_code`) in residue boundary detection (#28)

#### Optimization Pipeline
- Mover generation from placed atoms using MoverHint metadata (#11)
- Standard residue rotator movers: OH/SH, methyl, NH3+ (#11)
- Amide flipper integration for ASN/GLN (#17)
- Histidine ring flipper integration with 6-state protonation model (#17)
- HD1 placement plan for HIS (previously only HE2) (#17)
- State-dependent donor/acceptor flags per His flip orientation (#26)
- Fine angular search after coarse optimization (#16)
- Iterative greedy for large cliques (replaces simple independent greedy) (#16)
- CellList spatial index for O(N) scoring, ~13x speedup on large structures (#35)
- CCD-based rotator generation for non-standard residues (nucleotides, glycans, ligands) (#36)
- `--no-opt` and `--no-flip` flags now functional

#### mmCIF Parsing
- Chain-break detection from `_pdbx_poly_seq_scheme` with gap-aware N/C-terminal chemistry
- `_pdbx_unobs_or_zero_occ_atoms` count for diagnostics
- Correct altloc output for added hydrogen atoms in mmCIF writer
- CIF value quoting for `[`, `]`, `{`, `}`, bare `?` and `.`

#### Quality & Diagnostics
- Model validation: sentinel position, NaN, Inf coordinate detection
- `--validate` CLI flag for detailed diagnostics
- Mover generation logging with skip count and per-skip warnings
- `isAbsentH` unified sentinel detection across codebase

### Fixed
- Flipper absent H atoms (sentinel position) excluded from output
- CIF quoting for SMILES containing `[` (e.g., `[Na+]`)
- Terminal annotation flag merge (OR) instead of type replacement
- Conformer iteration override of meta.altloc for shared backbone atoms

### Changed
- `applyChemistry` now detects chain-break terminals in addition to chain boundaries
- `executePlan` uses bond topology with distance-based fallback
- `generateMovers` accepts CCD dictionary for non-standard residue mover creation
- `scoreMover` uses CellList neighbor queries instead of all-atom iteration

## [0.1.0] - 2026-03-26

### Added

#### Phase 1: Foundation
- CIF tokenizer and parser with zero-copy design (Document/Block/Loop/Pair)
- CIF value helpers (null detection, float/int parsing with uncertainty suffix)
- Vec3 math library with rotation, dihedral angle, and angle computation
- Element table with comptime VDW radii and atom flags (45 atom types)
- Molecular model structs (Atom, Residue, Chain, Bond, Model)
- Spatial neighbor list using counting-sort cell grid (CellList)
- mmCIF atom_site extraction with chain/residue boundary tracking

#### Phase 2: Hydrogen Placement
- Type 1-6 hydrogen placement geometry functions
- Hardcoded placement plans for all 20 standard amino acids
- Streaming CCD component dictionary parser (~40K blocks without full Document tree)
- CCD-derived placement via bond topology hybridization analysis
- Unified placer: standard plans for 20 AA, CCD fallback for non-standard residues

#### Phase 3: Optimization Engine
- Dot sphere generation with concentric ring algorithm (matching original reduce)
- Dot-sphere bump/H-bond scorer with contact/clash/H-bond classification
- OH/SH rotation movers (12 orientations at 30 degree intervals)
- NH3+ rotation movers (3 orientations)
- Methyl rotation movers (3 orientations)
- Asn/Gln amide flip movers (2 orientations, penalty 0.0/0.5)
- His ring flip movers (6 orientations: 2 flip states x 3 protonation states)
- Interaction graph construction and connected component detection
- Clique optimizer: singleton, brute-force (up to 100K states), greedy fallback

#### Phase 4: Output + CLI
- mmCIF writer with atom_site loop and custom _zreduce_log category
- JSON log writer for optimization results
- Full CLI pipeline: parse args, read mmCIF, load CCD, place H, write output
- CLI flags: -o (output), -d (CCD dict), --json (log), --no-opt, --no-flip
- End-to-end integration tests (placement, multi-chain, bond lengths, round-trip)
