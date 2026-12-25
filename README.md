# seqhesion

*Sequence cohesion*: which sequences group together, at every scale the data supports, and how
strongly. Built for fungal ITS barcodes, from many small overlapping trees rather than one large
one.

seqhesion takes a set of sequences and produces a hierarchy of groups, from near-identical
sequences up to relationships across the whole corpus, with the evidence behind every group. It
does not name anything. Labels may travel alongside the input for display, but nothing in the
processing path reads them, and agreement with labels is never a target. Deciding which groups
become named units is curation, and happens downstream.

The result is a map for navigating a large barcode collection: which sequences belong together,
how confidently, and what else is nearby. It is not a phylogeny. Groups at the coarse and corpus
levels are leads for further research, not taxonomic conclusions; ITS alone cannot settle deep
relationships.

## Principles

- **Label-blind.** Names never enter a decision. They may be shown next to the output, and used
  afterwards as a sanity check, never as a target.
- **Many small trees.** No single alignment of a diverse corpus is trustworthy. Each tree covers
  one neighbourhood of 150–180 sequences that align well, and a sequence's place in the hierarchy
  is decided by every tree that holds it.
- **Tree distance and identity distance are not comparable.** Every grouping decision is made
  from the shard trees (model-corrected distance on trimmed columns, sub-resolution branches
  collapsed). Alignment identity (vsearch) is used only to decide what is sampled together: which
  sequences form a component or a shard. The `identity_*` columns of a release are reporting for
  readers, not evidence.
- **Annotate, don't threshold.** Every group carries its confidence measures. Choosing a
  partition is left to the reader.
- **Nothing is corrected, nothing silently dropped.** Sequences are used as given; every input is
  accounted for in a release, with the reason when it was not built.

## How it works

1. **Input.** Every input sequence is identified by a content hash: the smaller of sha256 of the
   cleaned sequence and of its reverse complement. `seqhesion input` prepares any FASTA this way;
   exact copies in either orientation become one input.
2. **Intake.** [pyitsx](https://pypi.org/project/pyitsx/) finds the ITS regions and orients each
   sequence, with the profiles that ship with it. Sequences with a complete ITS1–5.8S–ITS2 become
   *tips*, exactly dereplicated (a tip's id is a hash of its extracted sequence, so tip ids can
   change when pyitsx or its profiles do; group ids are matched through the inputs). ITS2-only,
   chimeric and other sequences are counted by class and not built. One chimera can chain unrelated
   clades, so two checks back up pyitsx's flag: a second copy of the 5.8S core, and ITS1 and ITS2
   sides whose close relatives are different sequences. `chimeras.tsv` lists every chimeric input
   and what found it.
3. **Regions.** Connected components of the graph of 90% centroids, linked at 86% identity, and
   also linked when one sequence matches both at 90% or more. Without these member links, the
   clustering order could put near-identical sequences into different components. A component
   of 150 or more tips is built on its own. A smaller one draws context from its
   nearest sequences anywhere in the corpus, so its trees are not built from a handful of
   sequences alone; that context is pruned before grouping. A lone tip gets no tree,
   nor does a small component whose tips have fewer than three relatives each.
4. **Covers.** Two independent covers of each component by *shards*: a seed and its 149 nearest
   neighbours, topped up so every shard holds at least 30 sequences below 97% identity to its
   seed (150–180 sequences), plus a shared scaffold of up to 30 of the component's most abundant
   centroids. Every sequence is in at least three shards of each cover.
5. **Shard trees.** MAFFT L-INS-i, trimAl `-gappyout`, FastTree `-gtr -gamma`; cached under a
   key of exactly what made them. Scaffold and context are pruned, the members' own tree is
   rooted at its midpoint, and branches shorter than half an expected change are collapsed.
   (Rooting on a scaffold tip put the root inside dense clusters of near-identical sequences when
   a large component's scaffold was one or two of its own centroids; a distant outgroup did the
   same. Midpoint rooting fixed both.) The coarse-layer and corpus shards below hold one member
   per unit, so no dense cluster can capture the root; they keep their root on outgroup or
   context sequences, pruned in the same way.
6. **Co-association.** For each pair of sequences, every shard holding both records the level at
   which it joins them: the diameter of the smallest clade holding both. The median over shards
   is the pair's join level. Average linkage over observed pairs only gives the hierarchy. Pairs
   no shard holds are not evidence, and parts nothing connects stay a forest. Both covers are
   pooled; a shard drawn by both (same members, so the same tree) counts once.
7. **Evidence.** The hierarchy is cut at levels 0.005 … 0.1 (substitutions per site). Each group
   gets:
   - **cohesion**: the share of shard votes on its pairs that join them at or below the level;
   - **pull**: the share of its members' votes that join them to their strongest outside target;
   - **margin** = cohesion − pull: the confidence measure. It predicts which groups recur when
     the shards are resampled.

   Each group also carries its stem length, spread, nearest outside group, and every shard's
   verdict on it (clade, unresolved or conflict).

   A clade can also live wholly between two levels. Every node of the hierarchy below 0.1 that is
   a group at no level, but whose stem (its parent's height minus its own) is at least 0.001, is
   reported too, as a *stem node* with the same cohesion, pull and margin.

   A chimera that got past the intake can hold two unrelated groups together at these levels, since
   the groups themselves may never have shared a tree. `seqhesion bridges` looks for the mark that
   leaves: a sequence whose near neighbours fall into separate crowds without it. It settles each
   suspect with a tree that holds both crowds but not the suspect, and reports the ones whose crowds
   lie far apart. It is a report only: it changes no group.
8. **Coarse layer** (levels 0.125 … 0.3). Local shards rarely hold two distant sequences, so the
   groups at 0.1 (and lone tips) become *units*. Stratified sparse shards then sample them: one
   random member from each of 150 random units, plus an outgroup from outside the component,
   giving about 24 votes per unit pair. Average linkage over unit-pair medians builds levels
   above the fine ones.
9. **Corpus levels** (0.4, 0.5, 0.75). Each component's groups at 0.3 become super-units, and a
   cover over them, chosen by representative identity, relates components across the corpus. The
   result is one tree over every tip; corpus groups may span many components. Shard trees keep
   more or fewer variable columns after trimming, so each tree's distances are first put on a
   common scale, fitted from the votes themselves. A unit pair seen by one or two trees can raise a
   join but never make or lower one. A verdict that hinges on such pairs is *verified*: its unit
   pairs go into more shards with random context, which confirm or dissent; rounds repeat until no
   verdict does. Every coarse and corpus group reports the votes behind its own merge and its
   weakest merge.

   `seqhesion s58-lookup` asks one more question of the finished corpus groups: is the nearest 5.8S
   of each part of a group inside that group, or elsewhere? The 5.8S is too short for a tree and
   its rate too uneven for a small distance to confirm a join, but a nearest match far away is a
   lead worth looking at. It finds gross misplacement, not confusion between close relatives. Given
   a second corpus plan over the same units (`corpus-plan --seed 1`, built the same way), it also says
   which of those joins the second plan repeats; look first at the ones it does not. It is a report
   only: it changes no group.
10. **ITS2-only placement.** Sequences with only an ITS2 never shape the hierarchy; they are
    placed on it afterwards. A query's closest tip by ITS2 identity picks the shards (identity
    only samples); the query's ITS2 is added to those shards' alignments as a fragment, each tree
    is re-inferred, and the query joins the finest group whose average join level to it is within
    that level.
11. **Releases and antenomina.** A release is a set of TSV tables and a JSON manifest. Each group
    has an *antenomen*: a stable id carried from release to release when a group and its
    predecessor are each other's best match and share more than half of the inputs both releases
    hold. A group whose tips are unchanged always keeps its id. `lineage.tsv` logs every match,
    and an id is never reused.

The fine levels are where the shard trees resolve structure directly (to about 0.075). The coarse
and corpus levels are relative: their groups are stable under resampling, but each is a starting
point for investigation.

## Install

    pip install seqhesion          # or, from a clone: pip install -e '.[test]'

External tools, found on `PATH`: [vsearch](https://github.com/torognes/vsearch),
[MAFFT](https://mafft.cbrc.jp/alignment/software/), [trimAl](https://github.com/inab/trimal) and
[FastTree](http://www.microbesonline.org/fasttree/). To use a particular build, name it in
`SEQHESION_MAFFT`, `SEQHESION_TRIMAL` or `SEQHESION_FASTTREE`. The shard-tree cache is keyed
by each tool's version, so a different version builds new trees rather than reusing old ones.
ITSx is not needed.

An intake records the pyitsx version and profiles that cut it (`pyitsx.json`), and later steps
refuse to add cuts made by another. After upgrading pyitsx, start from a new intake folder.

Alignment is nearly all of the compute. An optimised MAFFT 7.526 whose output is byte-identical to
stock, about 5x faster on Apple silicon and on AVX-512 x86, is at
[joshuaowalker/mafft](https://github.com/joshuaowalker/mafft) (branch `exact-speedups`, with a
technical report in `paper/`). Check any build against stock on a sample of your own shards
before relying on it.

## Use

From a FASTA to a release (every command takes `--procs N`):

    seqhesion input   sequences.fasta INPUT           # content-hash ids, names.tsv, manifest
    seqhesion intake  INPUT/sequences.fasta INTAKE    # pyitsx: extract, orient, dereplicate
    seqhesion regions INTAKE REGIONS                  # writes REGIONS/large.txt and small.txt (and treeless.txt: not built)

    # the fine hierarchy of every component (independent: run them in parallel)
    for r in $(cat REGIONS/large.txt REGIONS/small.txt); do
        seqhesion build $r --out $r/hierarchy.json
    done

    # optional: report sequences that alone hold unrelated groups together (writes BRIDGES/bridges.tsv)
    seqhesion bridges BRIDGES $(cat REGIONS/large.txt REGIONS/small.txt)

    # the coarse layer of every component
    seqhesion sparse-plan INTAKE $(cat REGIONS/large.txt REGIONS/small.txt)
    for r in $(cat REGIONS/large.txt REGIONS/small.txt); do seqhesion sparse-build $r; done

    # corpus levels (corpus-trees --chunk I --of N splits the trees over machines)
    seqhesion corpus-plan   INTAKE CORPUS $(cat REGIONS/large.txt REGIONS/small.txt)
    seqhesion corpus-trees  CORPUS
    seqhesion corpus-layer  CORPUS
    # verification rounds R = 1, 2, ... until corpus-verify exits with status 3 (nothing contested)
    seqhesion corpus-verify CORPUS --round R && seqhesion corpus-trees CORPUS --round R && seqhesion corpus-layer CORPUS

    # optional: report parts of corpus groups whose nearest 5.8S is in another group (writes LOOKUP/s58.tsv)
    # (with a second plan from corpus-plan --seed 1, add --second CORPUS2 to see which of those joins repeat)
    seqhesion s58-lookup LOOKUP CORPUS

    # ITS2-only placement (place-shards --chunk I --of N splits it over machines)
    seqhesion place-plan   INTAKE PLACE $(cat REGIONS/large.txt REGIONS/small.txt)
    seqhesion place-shards PLACE REGIONS

    seqhesion release OUT --input INPUT --intake INTAKE --layer --corpus CORPUS --placements PLACE \
        $(for r in $(cat REGIONS/large.txt REGIONS/small.txt); do echo $r=$r/hierarchy.json; done) \
        [--previous PREVIOUS_RELEASE]

`build` is `cover`, `prepare` and `hierarchy` in one; they can also be run one at a time. Without
`--corpus`, the coarse layer runs to 0.5 within each component; without `--layer`, a release
stops at 0.1. Without `--placements`, the release places ITS2-only inputs itself, on one machine
(`--no-place-its2` skips them). `--previous` carries group ids forward from an earlier release.

Almost all of the compute is shard trees, one MAFFT L-INS-i alignment and one FastTree per shard.
Trees are cached under exactly what made them, but a component that gains or loses any sequence
draws new covers, so after a corpus change most shards are new: in a rebuild after a change of a
few percent, 742 of 37,602 trees could be reused. That rebuild took about 12 hours on one 18-core
workstation.

## Releases

A release directory holds:

| file | contents |
| --- | --- |
| `manifest.json` | schema (`seqhesion-release/0.8`), seqhesion commit, input fingerprint, method, levels, counts, and the columns of every table |
| `inputs.tsv` | every input: its tip, and whether it was built, not built, or dropped (with its intake class) |
| `tips.tsv`, `tips.fasta` | every tip of a built component, with its extracted, oriented full-ITS sequence |
| `groups.tsv` | one row per distinct group or stem node: size, level range, parent, cohesion, pull, margin, stem, spread (widest and median pair distance), identity, nearest group, shard verdicts, the votes behind its merge and its weakest merge, and its node in the dendrogram |
| `group_levels.tsv`, `group_members.tsv` | a group's evidence at each level; its tips |
| `membership.tsv` | per tip and level: its group, how firmly it belongs, its strongest outside pull |
| `placements.tsv` | every ITS2-only input: placed (its group and level, the join, the shards behind it) or why not |
| `lineage.tsv`, `minted.tsv` | how each group id relates to the previous release; every id ever minted |
| `dendrogram/` | the linkage the levels are cut from, as Newick (`corpus.nwk`: one tree of every tip) |
| `shards/` | the prepared shard trees, for drawing and on-demand distances |

The columns are documented in `seqhesion/export.py` and listed in every manifest.

## Status

Version 0.4. seqhesion is in production on a corpus of fungal ITS sequences drawn mainly from
MycoMap, with other sources: about 334,000 input sequences, 217,000 distinct full-ITS tips in
5,084 components, and about 29,200 ITS2-only sequences placed on them. The method was developed
and validated in a separate research prototype (simulation, reproducibility between independent
covers, resampling of shards). The draft white paper in
[`docs/whitepaper`](https://github.com/joshuaowalker/seqhesion/tree/main/docs/whitepaper)
describes the method, its validation and its limits, and is revised alongside the code.

## License

BSD 3-Clause; see `LICENSE`.
