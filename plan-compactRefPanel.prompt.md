# Plan: Compact Reference Panel Class

**TL;DR**: The dominant reference-panel RAM cost is `HvarRef`, a dense bitmatrix of `n_com_sites × n_ref_haps / 8` bytes. A new `adaptive_hap_matrix` class replaces it with per-row adaptive storage: rows with low minor-allele count (MAF < ~3.1%) use a sparse `vector<uint32_t>` of minor-allele hap indices; high-MAF rows keep a dense bitrow. This is wrapped in a new `compact_ref_haplotype_set` class that is a drop-in base class for `haplotype_set`. No HMM or PBWT logic changes.

---

## Phase 1 — New storage class (no existing files touched)

1. **Create `phase/src/containers/adaptive_hap_matrix.h/.cpp`**
   - Per-row storage union: dense `unsigned char*` bitrow OR `std::vector<uint32_t>` of minor-allele hap indices
   - Decision at write time: `minor_count < n_cols / 32` → sparse (break-even: ~3.1% MAF); else → dense
   - Public interface identical to `bitmatrix`: `allocate(nrow, ncol)`, `set(row, col, bit)`, `get(row, col)` → `unsigned char`
   - Bonus method: `is_sparse(row)` + `get_minor_haps(row)` → `const vector<uint32_t>&` for fast conditioning_set iteration
   - Boost serialization: row-type flag + payload per row

## Phase 2 — New reference panel class (no existing files touched)

2. **Create `phase/src/containers/compact_ref_haplotype_set.h/.cpp`** *(depends on step 1)*
   - Full duplication of `ref_haplotype_set`, replacing only `bitmatrix HvarRef` with `adaptive_hap_matrix HvarRef`
   - All other members (`ShapRef`, `SvarRef`, `Ypacked`, `A_small_idx`, etc.) unchanged
   - `build_sparsePBWT()`, `update_full_pbwt_ay()`, etc. copied verbatim — they compile unchanged since `adaptive_hap_matrix` presents the same `get()` interface

## Phase 3 — Wire in (minimal changes to two existing files)

3. **Modify `phase/src/containers/haplotype_set.h`** *(depends on step 2)*
   - Change base class from `ref_haplotype_set` to `compact_ref_haplotype_set`

4. **Modify `phase/src/containers/conditioning_set.cpp` line 144** — *optional performance step, correctness works without it*
   - Inner loop `Hvar.set(lrel, k, H.HvarRef.get(lcom, idxHaps_ref[k]))` stays correct as-is
   - For speed: add fast path using `get_minor_haps(lcom)` when `is_sparse(lcom)`

## Phase 4 — Mirror into split_reference (parallel with phases 1–3)

5. **Copy `adaptive_hap_matrix` and `compact_ref_haplotype_set` into `split_reference/src/containers/`** and update `split_reference`'s `ref_haplotype_set` to use the same base
   - The `.bin` file format changes; old binaries are incompatible. A version mismatch error should be emitted in the load path.

---

## Relevant files

- `phase/src/containers/bitmatrix.h` — interface to mirror for `adaptive_hap_matrix`
- `phase/src/containers/ref_haplotype_set.h` / `.cpp` — template for new class; especially `allocate()`, `build_sparsePBWT()`, and the `serialize()` block
- `phase/src/containers/haplotype_set.h` — base class declaration only
- `phase/src/containers/conditioning_set.cpp:144` — hot loop, optional fast-path
- `split_reference/src/containers/ref_haplotype_set.h` / `.cpp` — must produce compatible `.bin` output

## Verification

1. Compile both `phase` and `split_reference` after each phase
2. Run `split_reference` on the tutorial chunk; confirm new `.bin` loads in `phase`
3. Run `phase` on tutorial data (`tutorial/step5_script_impute.sh`); diff output BCF against baseline with `bcftools stats`
4. Add `HvarRef.bytes_used()` diagnostic print vs old `n_com_sites * n_ref_haps / 8` to confirm savings
5. ASAN/Valgrind smoke test on the new per-row dense array destructor

## Decisions / Scope

- **In scope**: `HvarRef` only. `ShapRef`, `SvarRef`, `Ypacked`, `A_small_idx`, HMM buffers all out of scope.
- **Binary format breaks**: old `.bin` files must be regenerated via `split_reference`. Add version tag mismatch error in load path.
  *(Superseded — see "Follow-up: preserving `.bin` compatibility" below. The format ended up unchanged.)*
- **Option B** (full duplication, not member shadowing) used for `compact_ref_haplotype_set` — safer and clearer.
- **conditioning_set fast-path** deferred until correctness is verified.

---

## Implementation note

This plan was written assuming `phase` and `split_reference` each had their own copy of
`ref_haplotype_set`/`bitmatrix`. In this repo they are actually the same files, shared via
symlinks into `common/src/containers/`. The implementation follows the plan's intent
(adaptive per-row storage for `HvarRef`, version-tagged binary format break) but adapts the
mechanics to that structure:

- `adaptive_hap_matrix.{h,cpp}` was added to `common/src/containers/` (symlinked into both
  `phase/src/containers/` and `split_reference/src/containers/`, matching the existing
  convention for `bitmatrix.h`), rather than duplicated per-tool.
- No new `compact_ref_haplotype_set` class was created. Since `ref_haplotype_set` is already
  the single shared class, `HvarRef`'s type was changed in place
  (`common/src/containers/ref_haplotype_set.h/.cpp`) from `bitmatrix` to `adaptive_hap_matrix`,
  and `build_sparsePBWT()` calls `HvarRef.compact()` once all writes are done and before the
  PBWT-construction reads begin. This made Phase 3/4's "wire in" and "mirror into
  split_reference" steps unnecessary — both tools pick up the change automatically.
- The `conditioning_set.cpp` fast-path (Phase 3, step 4) was deferred, per the plan's own
  scope decision.
- The version bump needed a second `BOOST_CLASS_VERSION` registration, on `haplotype_set`
  in `phase/src/containers/haplotype_set.h`, in addition to the one on `ref_haplotype_set`.
  Boost's own class-version check is keyed on the *static type* named at each `ar &` call
  site (`ref_haplotype_set` in `split_reference`, `haplotype_set` in `phase`), not on which
  `serialize()` body actually runs, so both names need the same registered version or boost's
  internal check rejects a same-version file before the plan's own version guard ever runs.
  This was caught by an end-to-end split_reference → phase run on synthetic data (see below).
- `adaptive_hap_matrix` does not pad its column count to a multiple of 8 the way `bitmatrix`
  does. `bitmatrix` needs that padding for whole-row `memset`/`transpose`, but this class
  never does either, and an early version that copied the padding anyway leaked a handful
  of phantom always-zero "exception" entries into the sparse index list for rows near the
  threshold. Caught by the standalone unit test (see below), fixed by tracking the exact
  requested column count instead of a padded one.

## Verification deviations

The plan's verification section assumed access to the real tutorial dataset (chr22 from
1000 Genomes) already downloaded. That data wasn't present locally and downloading it was
out of scope for this change, so verification substituted two lighter-weight checks that
cover the same ground:

- **Step 2/3 (tutorial chunk, diff against baseline)** → replaced with a small synthetic
  reference panel (200 haplotypes x 2000 sites, allele frequencies spanning both sides of
  the ~3.1% MAF sparsity threshold) run through both a pre-change baseline build (via a
  `git worktree` at the prior commit) and the new code. `split_reference` → `phase` output
  BCFs were byte-for-byte identical between baseline and new code (aside from an embedded
  timestamp), and the new `.bin` was smaller, as expected. This also caught the
  `BOOST_CLASS_VERSION` bug above and confirmed old `.bin` files are now rejected with a
  clear version-mismatch error instead of being misparsed.
- **Step 5 (ASAN/Valgrind smoke test)** → run against a standalone unit test of
  `adaptive_hap_matrix` directly (dense/sparse boundary rows, non-byte-aligned column
  counts, serialization round-trip, checksum stability) under ASan+UBSan, rather than the
  full `phase`/`split_reference` binaries, since the class's own dense-array lifecycle is
  what step 5 was targeting.

Steps 1 and 4 (compile after each phase; `bytes_used()` diagnostic) were followed as
written.

## Follow-up: preserving `.bin` compatibility

After the initial implementation above (which bumped `BOOST_CLASS_VERSION` and rejected
old `.bin` files), it turned out to be possible — and preferable — to keep the on-disk
format completely unchanged, so existing reference panels don't need to be regenerated
after upgrading `phase`. The trade-off: `.bin` files stay exactly the size they were before
(no disk savings); the RAM savings now apply only while `phase`/`split_reference` hold the
panel in memory, which is what the RAM problem was actually about.

Mechanically, this decouples the *on-disk* layout from the *in-memory* layout, which were
previously the same thing:

- `adaptive_hap_matrix::serialize()` writes/reads the exact same byte layout `bitmatrix`
  always used (same field order, same row/column padding to a multiple of 8, one flat dense
  byte array) — no per-row sparse/dense flag on disk. It's still invoked the normal boost way
  (`ar & HvarRef`, not a hand-rolled call), so boost's own per-class bookkeeping bytes
  (confirmed empirically: 5 bytes — a class id and a version, written once per class the
  first time it's serialized in an archive) come out identical to what a plain `bitmatrix`
  member would have produced, without needing to reproduce boost internals by hand.
- On load, the object comes back fully dense, addressed by the *padded* dims read from the
  stream (mirroring `bitmatrix` exactly). `ref_haplotype_set::serialize()` then calls a new
  `HvarRef.compact(n_com_sites, n_ref_haps)` overload — using its own already-deserialized,
  true (unpadded) dimension fields — which frees the phantom padding rows, corrects the dims,
  and performs the normal per-row sparse/dense split. This is the same `compact()` used by
  `build_sparsePBWT()` for the direct-VCF build path, just reached via a different entry
  point for the load-from-`.bin` path.
- The `BOOST_CLASS_VERSION` bumps on `ref_haplotype_set` and `haplotype_set` (and the
  version-mismatch throw) were reverted — no longer needed, since the format didn't change.

Verified: a unit test confirms `adaptive_hap_matrix`'s serialized bytes are byte-for-byte
identical to `bitmatrix`'s own serialized bytes for the same bit pattern (in both
directions — a plain `bitmatrix` can read back what `adaptive_hap_matrix` wrote, and vice
versa). End-to-end: the *original pre-change baseline* `split_reference` binary's `.bin`
output loads successfully in the reworked `phase` binary, and produces imputed output
byte-for-byte identical to the original baseline pipeline's output; a freshly-generated
`.bin` from the reworked `split_reference` is also byte-for-byte identical to the baseline's
`.bin` for the same input.
