# Leakage report: TDC hERG / AMES / DILI published splits

**Measured** 2026-09-15 (data retrieval) and 2026-12-08 (analysis).
**Versions:** PyTDC 1.1.15, RDKit 2025.09.3.
**Reproduce:** `python audit_tdc_splits.py`

---

## 1. Method

For each dataset, TDC's `get_split()` returns `train`, `valid` and `test` frames.
For every row:

1. Parse the `Drug` SMILES with `rdkit.Chem.MolFromSmiles`.
2. Canonicalize with `rdkit.Chem.MolToSmiles`.
3. De-duplicate within each split, so a molecule listed twice counts once.

Then the leaked set is

```
leaked = canonical(test) ∩ ( canonical(train) ∪ canonical(valid) )
```

Canonicalization is the method, not an embellishment: two SMILES spellings of
one molecule are one molecule, and a raw-string comparison cannot see it.

De-duplicating within a split matters for the denominator. AMES's `test` frame
has 1,456 rows but 1,454 distinct canonical molecules, so a leak rate quoted
against 1,456 would be very slightly understated.

## 2. Results

| dataset | test rows | distinct test molecules | leaked | share of distinct test |
|---|---:|---:|---:|---:|
| hERG | 131 | 131 | **2** | 1.527% |
| AMES | 1,456 | 1,454 | **9** | 0.619% |
| DILI | 95 | 95 | **0** | 0.000% |

Split sizes, as published:

| dataset | train rows | valid rows | test rows |
|---|---:|---:|---:|
| hERG | 458 | 66 | 131 |
| AMES | 5,094 | 728 | 1,456 |
| DILI | 332 | 48 | 95 |

Unparseable SMILES: **0** across all three datasets. Every molecule RDKit was
offered, it accepted.

### Canonicalization vs raw-string comparison

On these three datasets both approaches find the same count. We report this
because it is the honest result, not the one that would make the method sound
more necessary:

| dataset | leaked (raw string) | leaked (canonical) | found by canonicalizing |
|---|---:|---:|---:|
| hERG | 2 | 2 | 0 |
| AMES | 9 | 9 | 0 |
| DILI | 0 | 0 | 0 |

TDC evidently stores a consistent spelling per molecule, which is to its credit.
Canonicalizing is still the correct method — it is simply free here, and the
script reports both numbers so you can check whether that holds on your data.

## 3. Scaffold overlap: the same test sets, a much larger exposure

**Everything in §2 measures one thing: a test molecule that is literally also a
training molecule.** That is identity leakage, and on these datasets it is
small. This section measures a different and much larger exposure on exactly
the same splits.

A test molecule that is *not* a duplicate of any training molecule may still
share its **Bemis-Murcko scaffold** with one. It is an analogue, not a copy.
A model that has been fitted on twenty compounds built on one ring system and
is then tested on a twenty-first is not being asked what it does on novel
chemistry.

### Method

Scaffold via `rdkit.Chem.Scaffolds.MurckoScaffold.MurckoScaffoldSmiles`,
`includeChirality=False`, computed on the canonical SMILES from §1. Then

```
scaffold_shared = { m in canonical(test) :
                    key(m) in { key(t) : t in canonical(train) ∪ canonical(valid) } }
```

**`key` is not simply the scaffold, and this is the one place the measure can
go badly wrong.** An acyclic molecule has no Bemis-Murcko scaffold — RDKit
returns the empty string for every one of them. Treating that empty string as a
shared scaffold marks *every* acyclic test molecule as "shares a scaffold with
training" on the grounds that it has no ring system, which is not a structural
relationship at all. So **each acyclic molecule is its own group**, keyed by
itself: two molecules that share no ring system share nothing.

The cost of getting this wrong is not small. In the project this script came
from, the first version of this measure reported 56 of 196 molecules as
scaffold-shared where the true figure was 24 — the difference being 32 acyclic
molecules all "sharing" the empty scaffold. **The count more than doubled.**
AMES is where it would bite hardest here: 262 of its 1,454 test molecules are
acyclic, and only 3 of those are genuinely scaffold-shared.

### Results

| dataset | distinct test | identity-leaked (§2) | **scaffold-shared** | share of test | ratio |
|---|---:|---:|---:|---:|---:|
| hERG | 131 | 2 (1.53%) | **68** | **51.91%** | 34× |
| AMES | 1,454 | 9 (0.62%) | **993** | **68.29%** | 110× |
| DILI | 95 | 0 (0.00%) | **29** | **30.53%** | undefined |

Acyclic test molecules, and how many of them are genuinely scaffold-shared:
hERG 3 (0 shared), AMES 262 (3 shared), DILI 14 (0 shared).

### Deduplication does not reduce it

This is the part worth taking away. Removing every identity duplicate — the
standard fix, and the one §2 recommends — moves the scaffold-shared share of
the test set by **less than one percentage point**:

| dataset | scaffold-shared share, as published | after removing identity duplicates | change |
|---|---:|---:|---:|
| hERG | 51.91% | 51.16% | −0.75 pp |
| AMES | 68.29% | 68.10% | −0.20 pp |
| DILI | 30.53% | 30.53% | ±0.00 pp |

The reason is arithmetic: an identity duplicate necessarily shares its own
scaffold, so every leaked molecule was already counted in the scaffold-shared
column. Removing a handful takes them off both sides of the ratio and leaves
the exposure where it was. **A scaffold analogue is not a duplicate, and
deduplication is not a partial defence against scaffold overlap — it is not a
defence at all.**

In the multi-source project this came from, the *wider* de-leaking of §5 —
removing every holdout molecule occurring anywhere in the whole training pool —
moved the scaffold-shared share of its AMES holdout **upward**, 66.4% → 68.2%,
for the same reason in the opposite direction: that de-leaking strips the
molecules closest to training, which are disproportionately the duplicates, and
leaves a holdout whose remaining molecules are *more* analogue-dense. Either
way the exposure survives the fix.

### THE SECOND DEFENCE DOES NOT EXIST, AND THIS PACKAGE DOES NOT PROVIDE IT

Stated plainly, because it would be easy to read this report as offering two
defences when it offers one:

- **Defence against identity leakage: exists.** Canonicalize and deduplicate
  against the union of everything you trained on. §2 and §5 describe it, it is
  cheap, and it works.
- **Defence against scaffold overlap: does not exist here.** This script
  **measures** the overlap. It does not remove it, and nothing in this package
  removes it.

Why it is not simply fixed: enforcing scaffold disjointness means **rebuilding
the splits**, and a rebuilt split is not comparable with any published number
measured on TDC's. The whole value of a fixed public split is that results can
be compared across papers; silently replacing it would destroy that while
appearing to improve rigour. The defensible options are to enforce scaffold
disjointness on a *new* split going forward, and meanwhile to **report the
overlap next to the metric** so a reader can discount it.

**So: a reader who canonicalizes, deduplicates, and concludes that the test set
is now structurally independent of training is mistaken.** On AMES, 68% of it
shares a ring system with something the model was fitted on, before and after.
We publish this measurement without a remedy because the measurement is useful
on its own and the gap is better named than hidden.

### What this does NOT establish

**It is not a claim that any published score is inflated by 68%, or by any
amount.** Scaffold overlap is an *exposure*, not an effect. Whether it inflates
a particular model's particular metric is a separate measurement requiring that
model's predictions, and it has to be made per endpoint.

The project this came from did make it, once, on its own AMES holdout: ROC-AUC
on the scaffold-novel subset was **0.7811 against 0.7951** on the full holdout,
a −0.013 shift whose 95% interval spans zero — while **recall at the deployed
threshold fell from 0.798 to 0.710**, an interval that does not span zero. So
on that one model the *ranking* survived scaffold novelty and the *operating
point* did not. One model, one endpoint, and the second half of it was not
pre-registered. **Do not generalize it**; measure your own.

## 4. Effect on a reported score

Measured on one multi-task graph convolutional model (DeepChem `GraphConvModel`,
two 128-unit graph convolutions, a 256-unit shared dense layer, one output head
per endpoint), scoring each endpoint on its own head at a 0.5 threshold:

| dataset | n before | n after | F1 before | F1 after | ΔF1 | relative |
|---|---:|---:|---:|---:|---:|---:|
| hERG | 131 | 129 | 0.838710 | 0.836957 | −0.001753 | −0.209% |
| AMES | 1,454 | 1,445 | 0.765495 | 0.762767 | −0.002729 | −0.356% |
| DILI | 95 | 95 | 0.451613 | 0.451613 | 0.000000 | 0.000% |

**That is the whole effect: about 0.2–0.4% relative on two endpoints, and
nothing on the third.** It is smaller than the run-to-run variation of most
training pipelines, and well inside the confidence interval of either number —
the hERG F1 95% bootstrap interval on this holdout spans roughly ±0.07, about
forty times the size of the leakage effect.

Both figures come from the same single forward pass, with the de-leaked score
computed as a subset of the same predictions, so the difference is the leakage
and not model nondeterminism.

We are stating this precisely because it would be easy to dress up. A sub-1%
overlap producing a sub-0.5% relative change in F1 is a small finding. It is
worth fixing because it is free to fix, not because it invalidates anything.

## 5. The larger problem, which is not TDC's

Everything in §2 and §3 compares a dataset's test split against **its own**
train split. For a single-dataset benchmark that is the right question. For a model
trained on several sources it is the wrong one.

Molecules recur across chemical datasets. A marketed drug can appear in ChEMBL,
in Tox21 and in a TDC set at once. So deduplicating hERG-test against
hERG-train leaves untouched every molecule that reached the model through a
different source — and no per-dataset audit can see those.

In the multi-source project this audit came from, after per-dataset
deduplication, **between a quarter and two thirds of each nominally held-out
set was still present somewhere in the training pool**, depending on the
endpoint. On the worst-affected endpoint, removing it took F1 from 0.45 to 0.17,
and the positive rate of the surviving holdout moved as well — so the
contamination had been biasing the measurement, not just inflating it.

That is two orders of magnitude more consequential than the within-dataset
leakage this report measures, and it is nobody's fault but the user's.

**Recommended practice, which costs nothing:**

1. Canonicalize every structure before any comparison.
2. Deduplicate each holdout against the **union of everything you trained on**,
   across all sources, not against the matching source.
3. Report the resulting n alongside every metric. Strict deduplication shrinks
   holdouts, sometimes to the point where a point estimate stops being
   meaningful — which is itself the finding, and better known than not.
4. If you use per-example weight masking in a multi-task model, decide
   explicitly which standard you are claiming. A molecule arriving via another
   source leaks no **label** into this endpoint's head, but the shared layers
   are fitted on its structure, so "performance on unseen molecules" is not
   what you measured.
5. **Compare FOUR spellings of every molecule, not one, and check the join in
   both directions.** Added after the measurements in §6 below. Canonical
   SMILES is not an identity function across real drug records: a salt, its
   parent, and the charged fragment left behind when you strip the salt are
   three different canonical strings for one compound. Index both sides of
   every comparison by the canonical SMILES, the salt-stripped parent, and each
   of those neutralized — and assert each direction separately, because passing
   one and failing its mirror is a failure mode we hit twice.

## 6. Limitations

- Three datasets, one framework, one model architecture. The ΔF1 figures in §4
  describe that model; another model on the same data would shift them.
- The §5 figures come from one project's training pool and are given as a range
  to illustrate magnitude, not as a general constant. The number depends
  entirely on how much your sources overlap.
- **The §3 scaffold figures are an exposure, not an effect**, and they are
  computed with one scaffold definition. Bemis-Murcko is the common choice but
  not the only one: a generic/graph-framework scaffold would merge more
  molecules and report a higher overlap, a ring-assembly definition fewer.
  The acyclic-molecules-are-their-own-group rule is a judgement call too, and
  it is the conservative one — the alternative inflates the count.
- Canonical SMILES treats stereoisomers and tautomers as written. Two tautomers
  of one compound canonicalize differently and are counted as different
  molecules here, so the overlap reported is a **lower bound**. Tautomer-aware
  or InChIKey-based matching would likely find slightly more.
- **Salts, mixtures and counter-ions are not stripped, and we can now say how
  much that matters rather than calling it a lower bound and moving on.** This
  began as a hedge in an earlier version of this report. We then measured it on
  the multi-source project of §4, and in that setting it was not a rounding
  error. Three measurements, each from a join that looked clean and was not:

  1. **One direction of the salt join is not enough.** An audit that stripped
     salts off the *incoming* molecule but compared it against reference sets
     that still contained salts reported 92 molecules as absent from
     everything. **21 of those 92** were a parent drug whose salt form was
     already in the training pool or the pretraining corpus. Fixing one
     direction and not its mirror produces a plausible number, not an error.
  2. **Charge state is a further distinct spelling.** Stripping the salt from
     `phenytoin sodium` leaves the phenytoin **anion**, whose canonical SMILES
     is not neutral phenytoin's. Of eight charged molecules an audit called
     unseen, **all eight** were already present once neutralized — and one of
     them had its neutral form **in a test holdout**.
  3. **The same defect inside a single set corrupts cross-validation.** A drug
     and its own anion counted as two distinct molecules *within* one set:
     **43 such pairs, 86 structures, 7.5% of that set, and 11 of the 43 pairs
     carried opposite labels.** A k-fold run over that set can train on a
     fold-mate of its own test molecule, which is what it did.

  So treat any join on chemical identity as wrong until the two
  representations are shown to match. See recommendation 5 in §4. Note the
  scope: these figures come from matching drug records across heterogeneous
  sources, which is §4's question. They do not change the within-TDC counts in
  §2 or §3, where both sides come from one dataset's own curation — those
  remain a lower bound for the stereoisomer and tautomer reasons above.
- `n` is small for hERG (131) and DILI (95). A single molecule is 0.8% of the
  hERG test set.
