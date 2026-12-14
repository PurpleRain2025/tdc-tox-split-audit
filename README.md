[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25189633.svg)](https://doi.org/10.5281/zenodo.25189633)

# tdc-tox-split-audit

A small, standalone audit of **two kinds of train–test overlap inside
Therapeutics Data Commons' own published splits** for three toxicity datasets
(hERG, AMES, DILI), measured on RDKit canonical SMILES:

1. **identity leakage** — the same molecule in test and in train/valid. Small:
   0–1.5% of each test set.
2. **scaffold overlap** — a test molecule sharing a Bemis-Murcko scaffold with
   a training molecule. **Large: 31–68% of each test set, and deduplication
   does not reduce it.**

**We measure the second and we do not fix it.** The defence against identity
leakage exists and is cheap; the defence against scaffold overlap is not in
this package and is not a one-line change. That gap is stated here rather than
left for a reader to discover.

```
pip install -r requirements.txt
python audit_tdc_splits.py                 # download from TDC, recompute everything
python audit_tdc_splits.py --verify-only    # check the shipped hashes; no network
python audit_tdc_splits.py --write-manifest # only after changing a split file
```

## Finding 1: identity leakage, stated plainly

Some molecules appear in both the `test` split and the `train`/`valid` splits
that TDC publishes:

| dataset | distinct test molecules | also in train/valid | share of test |
|---|---:|---:|---:|
| hERG | 131 | **2** | 1.53% |
| AMES | 1,454 | **9** | 0.62% |
| DILI | 95 | **0** | 0.00% |

**The effect on a reported score is small.** On one multi-task graph
convolutional model, removing the leaked molecules moved test F1 by:

| dataset | F1 before | F1 after | Δ | relative |
|---|---:|---:|---:|---:|
| hERG | 0.83871 | 0.83696 | −0.00175 | −0.21% |
| AMES | 0.76550 | 0.76277 | −0.00273 | −0.36% |

That is roughly **0.2–0.4% relative**. It is real and worth removing, but it was
never large enough to change a conclusion, and we are not claiming otherwise.

**This is not a reason to distrust TDC.** The datasets are well assembled and
genuinely useful, the splits are published precisely so results are comparable,
and a sub-1% overlap is a minor imperfection in a large curation effort. Our own
project preserved TDC's splits faithfully and inherited the overlap without
noticing it for months. The practical lesson is for *users* of any established
benchmark, not a complaint about this one.

## Finding 2: scaffold overlap, which is 34× to 110× larger

The overlap above counts a test molecule that is *literally also* a training
molecule. A test molecule that is merely an **analogue** — different compound,
same Bemis-Murcko ring system — is counted nowhere above, and there are far
more of them:

| dataset | distinct test | identity-leaked | **scaffold-shared** | share of test | ratio |
|---|---:|---:|---:|---:|---:|
| hERG | 131 | 2 (1.53%) | **68** | **51.91%** | 34× |
| AMES | 1,454 | 9 (0.62%) | **993** | **68.29%** | 110× |
| DILI | 95 | 0 (0.00%) | **29** | **30.53%** | — |

**Deduplicating does not help.** Removing every identity duplicate moves the
scaffold-shared share by less than a percentage point — hERG 51.91% → 51.16%,
AMES 68.29% → 68.10%, DILI unchanged. An identity duplicate necessarily shares
its own scaffold, so it was already in the right-hand column; taking it out
removes it from both sides of the ratio.

**So the two findings are not two sizes of the same problem, and fixing the
first does nothing about the second.**

### The second defence does not exist here

- Defence against identity leakage: **exists**. Canonicalize, deduplicate
  against the union of everything you trained on. Cheap, and it works.
- Defence against scaffold overlap: **not in this package.** This script
  measures it. Nothing here removes it.

Enforcing scaffold disjointness would mean **rebuilding the splits**, and a
rebuilt split is not comparable with any number ever published on TDC's — which
is the entire reason a fixed public split is valuable. The defensible options
are to enforce scaffold disjointness on a *new* split going forward, and
meanwhile to report the overlap beside the metric so a reader can discount it.

**An audit that names its own blind spot is more useful than one that does
not.** A reader who canonicalizes, deduplicates and concludes the test set is
now structurally independent of training is mistaken: on AMES, 68% of it shares
a ring system with something the model was fitted on, before and after.

### What finding 2 does *not* say

**It is not a claim that any published score is inflated by 68%, or at all.**
Scaffold overlap is an exposure, not an effect; turning it into an effect needs
a particular model's predictions on a particular endpoint.

We did that once, on our own AMES holdout: ROC-AUC on the scaffold-novel subset
was 0.7811 against 0.7951 on the full holdout — a −0.013 shift whose interval
spans zero — while recall at the deployed threshold fell 0.798 → 0.710, with an
interval that does not. The *ranking* survived scaffold novelty; the *operating
point* did not. One model, one endpoint, and the recall half was not
pre-registered. Measure your own.

## The lesson that actually cost us something

The overlap above is what you find by comparing a dataset's test split against
**its own** train split. That is the easy half, and it is not the half that
matters.

If you train on several sources at once, the same molecule routinely arrives via
more than one of them. A drug can sit in ChEMBL, in Tox21 and in a TDC set
simultaneously. Deduplicating hERG-test against hERG-train leaves every molecule
that reached your model through some *other* source — and those are invisible to
a per-dataset check.

In the multi-source project this audit came out of, after per-dataset
deduplication, **between a quarter and two thirds of each nominally held-out set
was still present somewhere in the training pool.** The worst-affected endpoint
lost most of its apparent performance once that was removed, and its positive
rate shifted too, so the contamination had been *biasing* the measurement rather
than merely flattering it.

Three things follow, and they cost nothing to adopt:

1. **Deduplicate against your entire training set, not one source.**
2. **Canonicalize first.** Two SMILES spellings of one molecule are one
   molecule. On these three datasets a raw-string comparison happens to find
   the same count, which is luck rather than method; the script reports both so
   you can see the difference on your own data.
3. **Canonicalizing is not enough, and this is the one we learned the hard
   way.** A salt, its parent, and the charged fragment left behind when you
   strip the salt are **three different canonical strings for one compound**.
   Compare four spellings — canonical, salt-stripped parent, and each of those
   neutralized — and assert each direction of the join separately. Measured on
   our own data: an audit that stripped salts off the incoming molecule but not
   off the reference set reported 92 molecules as unseen, and **21 of the 92**
   had their salt form already in the training pool. Stripping the salt from
   `phenytoin sodium` leaves the phenytoin *anion*, which does not match
   neutral phenytoin — **all eight** charged molecules one audit called unseen
   were already present once neutralized, and one had its neutral form in a
   test holdout. And inside a single set, a drug and its own anion counted as
   two molecules: **43 pairs, 7.5% of that set, 11 of them carrying opposite
   labels**, which let a k-fold run train on a fold-mate of its own test
   molecule. Full figures and their scope in `leakage_report.md` §5.

A caveat on multi-task models, since it is the obvious objection: with
per-example weight masking, a molecule arriving via another source contributes
no gradient to *this* endpoint's output head, so its **label** does not leak.
But the shared layers are still fitted on that structure, so a number reported
as "performance on unseen molecules" is not that. Which standard you want
depends on your claim; the point is to pick one deliberately.

## We measured that caveat, and it came back negative

The paragraph above is a hypothesis: if a molecule reaches the shared layers
through another source, a score reported as "performance on unseen molecules"
is not that. It is a reasonable worry, it is why we built a stricter holdout
variant, and **we then tested it and it did not hold.**

The test. One of our pretraining corpora contains a target that *is* hERG, with
2,530 molecules, and **23 of the 98 molecules in our strict hERG holdout appear
in that corpus** — a quarter of the holdout, with hERG labels attached, seen by
the backbone. We trained two models identical in every respect except whether
that pretraining stage ran, and scored both on the holdout variant that keeps
those 23 molecules and on the variant that removes them.

| endpoint | molecules removed | shift in ΔF1 | shift in ΔROC-AUC |
|---|---:|---:|---:|
| hERG | **23** | **−0.0017** | **+0.0044** |
| AMES | 46 | −0.0009 | +0.0005 |

If the contamination had been helping the pretrained model, removing the
contaminated molecules would have shrunk its measured advantage. On hERG it
moved the result by **0.0017 F1** — about thirty times smaller than that
holdout's own margin of error.

Splitting the holdout directly into contaminated and clean halves says the same
thing where it can: on the 46 contaminated AMES molecules (22 positive, 24
negative, the only subset with enough of both classes to measure), the model
pretrained on them does **no better** on them than on the 1,059 it was not
pretrained on — inflation of −0.025 F1 and +0.007 AUC.

**The likely mechanism, which is the transferable part.** The pretraining output
head is *discarded*. Only the shared graph-convolution and dense layers carry
forward, and those appear not to memorise label information about individual
molecules. **Contamination through a thrown-away head is far weaker than
contamination through a training set.** That is a useful thing to know before
spending a holdout's statistical power to guard against it.

**What this does not show.** It covers one corpus, one architecture and a
discarded head. A design that keeps the pretraining head, or that pretrains on
the fine-tuning tasks themselves, is not covered. Our hERG contaminated subset
holds 21 positives and 2 negatives, so its ROC-AUC is a statistic about two
molecules and we do not quote one from it; an earlier version of our own tool
did, and reported a spurious +0.119 "leakage effect" before we caught it. On
DILI and ClinTox exactly **one** molecule each was contaminated, so those
endpoints measure nothing here.

**We kept the stricter variant anyway**, and the honest reason is asymmetry
rather than evidence: it costs 23% of the hERG holdout's rows for a bias
reduction measured at zero, but keeping it costs precision we can see and quote,
while dropping it risks an inflated headline we cannot. We mention it because
"we measured the leak and it was nil, and we still guard against it" is the
defensible position, and reporting only the first half would be the comfortable
one.

## What is in here, and what is not

```
audit_tdc_splits.py            the audit; stdlib + rdkit + PyTDC only
splits/*_{train,valid,test}.sha256.txt   SHA-256 of canonical SMILES, sorted
splits/*_leaked.sha256.txt     the identity intersection, per dataset
splits/*_scaffold_shared.sha256.txt      test molecules sharing a Murcko
                               scaffold with train/valid, per dataset
findings.json                  machine-readable counts
leakage_report.md              method and full numbers
```

**No molecules, labels or dataset rows are distributed here.** `splits/` holds
SHA-256 digests of RDKit canonical SMILES and nothing else. TDC's datasets carry
their own upstream licences and we are not entitled to redistribute the records,
so we do not. Anyone can obtain them in one command from TDC itself, which is
what `audit_tdc_splits.py` does.

Hashes are also the *better* artifact. TDC's `Drug_ID` is not a portable
identifier: for hERG it is a drug name such as `(+)-QUINIDINE`, but for AMES it
is `Drug 0`, `Drug 1`, … — a positional index that means nothing outside one
file ordering. A canonical-SMILES hash is independent of row order and of SMILES
spelling, so it lets you confirm you are looking at exactly the molecules these
numbers were measured on.

These hashes are not secret, and are not meant to be: TDC is public, and anyone
with a large structure library could match them back. Avoiding *redistribution*
is the goal, not concealment.

## Reproducing

`--verify-only` checks the shipped files three ways, needs no network, no TDC
download and nothing beyond the standard library:

1. **Cross-file consistency.** Each `*_leaked.sha256.txt` is recomputed as the
   intersection of the `test` and `train`/`valid` files beside it; the
   scaffold-shared list must be a subset of the test set and must contain
   every identity-leaked digest, since a duplicate necessarily shares its own
   scaffold. Every digest must be well-formed 64-char lowercase hex.
2. **Counts, against `findings.json`.** Each hash file must hold exactly the
   number of distinct molecules this package publishes. A hash file that does
   not match the published count is a different dataset, and saying so is the
   point.
3. **Bytes, against `MANIFEST.sha256`.** Every file in `splits/` is checksummed
   and compared. Regenerate the manifest with `--write-manifest` after
   deliberately changing a split file, and commit the result.

**Why three and not one, and what each one catches that the others cannot.**
Checks 1 and 2 are computed *from* the hash files, so neither can see a change
that preserves every relation and every count — substituting one test digest
for another, if the molecule is in neither the leaked nor the scaffold-shared
list. A fault injection found exactly that gap: deleting one line from
`herg_test.sha256.txt` once passed every check and exit code 0 while silently
moving the published scaffold-shared share from 51.9084% to 52.3077%. Check 3
exists because of it, and checks 2 and 3 were added after the injection rather
than before — which is the honest order to state.

**What check 3 does NOT do.** It detects *accidental* corruption: a truncated
copy, a mangled line ending, a partial download, an editor that rewrote a
file. It does not protect against deliberate tampering, because anyone who can
edit a hash file can edit the manifest sitting next to it. For that you need a
signed history of this repository — an authenticated source outside the
directory being checked — not a file sitting next to the thing it describes.
A checksum shipped alongside its data answers "did this arrive intact", never
"is this what the authors wrote".

A full run downloads the datasets through PyTDC and recomputes the overlap from
scratch, then compares its own result to the shipped hashes. It does not trust
them; it reproduces them. If your TDC download differs from ours, the script
says so and your own recomputed numbers are the ones to use.

Measured with **PyTDC 1.1.15** (retrieved 2026-09-15) and **RDKit 2025.09.3**.

## Citing TDC

The datasets are TDC's work, not ours. Please cite them:

> Huang, K., Fu, T., Gao, W., et al. *Therapeutics Data Commons: Machine
> Learning Datasets and Tasks for Drug Discovery and Development.* NeurIPS
> Datasets and Benchmarks, 2021.

Each dataset also has its own primary source and licence; see TDC's
documentation. `CITATION.cff` covers this audit only.

## Licence

MIT, for the code and the analysis in this repository. It does **not** extend to
TDC's data, which is not included here.
