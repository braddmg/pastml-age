# pastml-gain-age

Age of a trait from a PastML ancestral-state reconstruction.

Given a phylogeny and the marginal probabilities PastML inferred for a binary character, this
finds where the trait was **gained** and measures, for every tip that carries it, how far it sits
below that gain — in the branch-length units of the tree.

It was written for secondary bacterial replicons ("has community X" / "does not"), but nothing in
it is specific to that: any binary character PastML can reconstruct works.

## What it computes

| term | definition |
|---|---|
| **present** | a node carries the trait when `P(state) >= --threshold` (default 0.5). Tips are **not** inferred: they keep their observed state. |
| **gain** | a present node whose parent is absent, or a present root. A tree can have several; all are reported. |
| **largest gain** | the gain covering the most present tips. A tip's age is its depth minus the depth of that gain, so tips outside it get `NA`. |
| **stem variants** | the same ages plus the branch leading *into* the node — the oldest the trait could be if it appeared right after the parent node. |

Ages are in the branch-length units of the tree you give it. For a protein tree that is
substitutions per site, not time: nothing here calibrates a clock.

## Install

R with [ape](https://cran.r-project.org/package=ape). Tested with ape 5.8-1 on R 4.5.2.

```r
install.packages("ape")
```

## Use

```bash
Rscript gain_age.R --tree TREE.nwk --marginal MARGINAL.tab --tips TIPS.csv --out DIR
```

| option | meaning |
|---|---|
| `--tree` | Newick **with internal node labels**. Use the named tree PastML writes (`named.tree_*.nwk`): its labels are what the marginal table is keyed on. |
| `--marginal` | PastML marginal probabilities, tab-separated, first column `node` and one column per state (`marginal_probabilities.character_*.model_*.tab`). |
| `--tips` | Observed tip states, comma-separated, columns `id,state` — PastML's own input metadata file. |
| `--out` | Output directory. |
| `--state` | Which state counts as present. Default `1`. |
| `--threshold` | Minimum probability for an *internal* node to count as present. Default `0.5`. |
| `--id-col`, `--state-col` | Column names in `--tips`. Default `id` and the second column. |

### Output

`tip_ages.tsv` — one row per tip carrying the trait:
`tip, age_MRCA, age_MRCA_stem, in_largest_gain, age_largest_gain, age_largest_gain_stem`

`gains.tsv` — one row per gain:
`node, P, tips_present, tips_in_clade, stem_length, is_largest`

`summary.tsv` — one row for the whole tree: number of present tips, number of gains, the largest
gain and the MRCA of all present tips with their probabilities, and the settings used.

## Example

`example/` holds a real reconstruction: the distribution of one community of secondary replicons
across a Spirochaetia protein tree (175 tips, 136 of them carrying it; genera *Borreliella* and
*Borrelia*). The three input files come straight out of PastML.

```bash
Rscript gain_age.R --tree example/tree.nwk \
                   --marginal example/marginal_probabilities.tab \
                   --tips example/tip_states.csv \
                   --out example/expected
```

```
136 tips with state '1'; 6 gain(s); largest n126 (P=0.9803) covering 84 tips
```

The expected output is committed in `example/expected/`, so running the command again should
leave the files unchanged.

This example is also a case worth looking at: the MRCA of all 136 tips (`n125125`) is only
*P* = 0.33, below the threshold, so the trait is **not** reconstructed as a single gain. It splits
into two, `n126` (84 tips, *P* = 0.98) and `n174174` (52 tips, *P* = 0.76). On a different tree
built from the same alignment that ancestral node passes the threshold and the whole clade comes
out as one gain instead. The number of gains is sensitive to the topology, and `gains.tsv` is
there so that this is visible rather than hidden behind a single age.

## Caveats

- Node labels must match between the tree and the marginal table. PastML's `named.tree_*.nwk` and
  `marginal_probabilities.*.tab` from the **same run** always do; files from two runs usually do
  not, because node names are assigned per topology.
- `--threshold` is a hard cut on the marginal probability. A node at 0.49 and one at 0.01 are both
  "absent". Look at `gains.tsv` before trusting a single age.
- The MRCA ages ignore gains entirely: they measure depth below the common ancestor of every tip
  carrying the trait, whether or not the trait was inferred present there.

## License

MIT — see [LICENSE](LICENSE).
