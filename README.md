# tanscape

Finds and describes repeat structures that go beyond what a FasTAN run reports: satellite blocks
that switch orientation, arrays interleaved with repeated spacers, composite units that repeat,
tandem repeats with a unit above 30 kb, nested duplications with inversions, and old duplications
broken into collinear fragments.

## Install

    make                                   # builds tanscape-core with the system compiler (Linux or macOS)
    mamba create -n tanscape -c conda-forge python numpy matplotlib

`tanscape.py` and `tanscape-core` must sit in the same folder (or put `tanscape-core` on PATH).
`ALNtoPAF` and `GDBtoFA` (FASTGA) are needed to read a `.1aln` / `.1gdb`; `ANOtoBED` for `.1ano` masks.

## Run

    FasTAN -a genome.1gdb
    tanscape.py --aln genome.1aln --seq genome.1gdb -o out -T 8 --plot

    # optional transposon mask from the tools that ship with FasTAN
    FastLTR -m -ogenome.ltr genome.1gdb ; ANOtoBED genome.ltr.1ano genome.ltr
    FasTIR  -m -ogenome.tir genome.1gdb ; ANOtoBED genome.tir.1ano genome.tir
    tanscape.py --aln genome.1aln --seq genome.1gdb -o out --te-mask genome.ltr.bed,genome.tir.bed

    # try other thresholds without recomputing (takes seconds)
    tanscape.py --post-only -o out --min-periodicity 0.5 --long-seg 20000

## Two stages

**core** (`tanscape-core`, C, threaded). Reads the sequence as a stream and the FasTAN arrays.
- Arrays are clustered into satellite families by their consensus k-mers; orientation is called along
  each array against the family's largest member and arrays are cut where it switches (FasTAN's
  forward alignment runs straight through an inversion of a satellite).
- Outside high-copy arrays, sampled k-mer matches are chained on forward diagonals and inverted
  anti-diagonals into duplicated segments, each with an identity estimate.
- A contig is held 2-bit packed and matched in blocks of `--block` bp that look `--max-dist` bp
  ahead, one block per thread, so memory depends on block size and threads, not on contig length.
- Writes `<o>.core.arrays.tsv`, `<o>.core.dups.tsv`, `<o>.core.contigs.tsv`.

**post** (Python). Gates the segments, calls regions, describes them.

### The strict gate

A duplicated segment of at least `--long-seg` (15 kb) always counts (`L`). A shorter one counts only if it is

| code | rule |
|---|---|
| `P` periodic | at least `--min-run` copies of its family sit at regular spacing with a regular orientation pattern |
| `A` array-anchored | both copies abut arrays of the same satellite family: a spacer inside a structure |
| `C` collinear | it lines up with other segments on one diagonal and together they match at least `--long-seg` bp |

Any other short segment is treated as a dispersed repeat and ignored. Rule `C` also skips segments
whose k-mers are abundant in the block (`--max-occ`) or that lie in the transposon mask. `P` and `A`
ignore the mask on purpose: FastLTR also reports direct repeats 3-20 kb apart that are really
periodic spacers.

### Regions

Elements closer than `--merge-gap` form clusters. Two clusters are joined only when the copies they
share amount to at least `--link-frac` of the smaller one and the gap is within `--link-gap`.
Structures closer than `--link-gap` that were not joined share an id in the `block` column.

## Output: `<o>.regions.tsv`

The first ten columns are the summary.

| column | meaning |
|---|---|
| `contig`, `start`, `end`, `length` | the structure and its total span |
| `structure` | the repeating unit in brackets when there is one, e.g. `[F3[520]+ F3[520]- d1+ F4[95]+ F4[95]- d1-]`; otherwise the left-to-right layout, compressed |
| `unit_copies` | rough number of copies of the unit (0 when no unit was found) |
| `unit_length` | unit size, with its range when units vary |
| `unit_identity` | identity between units, %: per component type, then a length-weighted mean (see below) |
| `periodicity` | 0-1; best of spacer periodicity and exact-period support. The first column to filter on |
| `class` | one label |

Reading `structure` and `architecture`:
- `F12[520]+` / `F12[520]-`: an array of satellite family 12, unit length 520 bp, in either orientation (relative to the family's largest array). The number is only a label; families are numbered per contig
- `d1+` / `d1-`: a duplicated non-satellite stretch (spacer) of family 1, in either orientation (first copy = `+`)
- `u`: sequence with no accepted repeat
- `x3` after a token: three in a row; sizes in parentheses in `architecture`

`unit_identity`: for a satellite family, the share of each array's k-mers found in the family
representative (so it compares arrays with each other, unlike FasTAN's figure, which compares
neighbouring monomers). For a spacer family, the mean identity of its duplicated segments over all
pairs found. `component_identity` lists the value per component.

Further columns: `tags`, `component_identity`, `block`, `complexity`, `repeat_frac`, array and
family details (`families` gives `id_within` from FasTAN and `id_between`), duplicated-segment
counts, `inv_frac`, `dup_identity`, `gate` (how many segments passed by each rule), `ho_period` and
its source (`diagonals`, `layout` or `spacers`), `spacers`, `offset_peaks`, `unit_motif`, `architecture`.

Other files: `<o>.regions.bed`, `<o>.arrays.bed` (BED9, strand = orientation), `<o>.dups.bedpe`
(gated segments; name carries the rule), `<o>.plots/`.

## Classes

| class | meaning |
|---|---|
| `periodic_inverted_array_units` | a composite unit with arrays in both orientations repeats |
| `periodic_array_layout` | arrays and spacers repeat as a unit |
| `inverted_array_mosaic` | one satellite family in both orientations, no regular unit |
| `interspersed_arrays` | three or more arrays of one family separated by other sequence |
| `long_period_tandem` | tandem repeat seen as duplicated diagonals |
| `segdup_complex`, `segdup_complex_inverted` | many duplicated segments, nested |
| `diverged_dup_cluster` | the same with median identity below 90 % |
| `tandem_duplication`, `sparse_dups`, `array_cluster` | simpler cases |

## Tuning

- `--min-periodicity 0.5`: keep only structures with a regular unit. This also removes the
  non-periodic classes (mosaics, nested duplications, old duplications).
- `--long-seg`, `--min-run`, `--period-tol`, `--coll-gap`: the gate.
- `--min-region` (30 kb of repeat content), `--min-frac`.
- `--block` and `-T`: memory is roughly 250 MB per thread at the default 16 Mb block and 5 Mb
  look-ahead, plus 3 bits per bp of the largest contig.
- Core options (`-k`, `--sample`, `--max-dist`, `--max-next`, `--min-span`) need a full rerun.

## Limits

- Checked on simulated contigs (`simulate.py`, `evaluate.py`) and on one real assembly
  (D. melanogaster release 6). Defaults are not yet tuned on genomes with large structures.
- Copies are searched within a contig only, up to `--max-dist` apart. Family names are per contig.
- Identities are k-mer estimates, not alignments; approximate below about 80 %.
- K-mers abundant within a block are paired with only their next 2 occurrences, others with the
  next `--max-next`; period and extent are unaffected, depth of coverage is capped.
- Not yet run on contigs above 40 Mb; the design keeps `--block` + `--max-dist` below 4 Gb.
