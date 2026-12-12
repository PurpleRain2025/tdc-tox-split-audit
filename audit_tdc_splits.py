#!/usr/bin/env python3
"""Audit Therapeutics Data Commons' published train/valid/test splits for
train-test leakage, on RDKit canonical SMILES.

    python audit_tdc_splits.py                     # download from TDC and audit
    python audit_tdc_splits.py --verify-only       # check the shipped hashes
    python audit_tdc_splits.py --write-manifest    # after changing a split file
    python audit_tdc_splits.py --dataset hERG      # one dataset
    python audit_tdc_splits.py --json out.json

STANDALONE BY DESIGN. This script imports only the standard library, rdkit and
PyTDC. It has no dependency on the project that produced it, reads nothing but
its own `splits/` directory, and can be copied anywhere on its own.

WHAT IT CHECKS -- TWO DIFFERENT THINGS, AND THE SECOND IS MUCH LARGER
---------------------------------------------------------------------
**1. Identity leakage.** TDC publishes fixed train/valid/test splits so that
results are comparable across papers. Some molecules appear on both sides of
that boundary. Two different SMILES strings can also denote the same molecule,
so the comparison has to be made on a canonical form -- a raw string comparison
is not enough, even though on these three datasets it happens to find the same
count.

This leak is small. It is not a reason to distrust TDC, and the datasets remain
useful; it is a reason to deduplicate before reporting a number, and to
deduplicate against the whole training set rather than one source.

**2. Scaffold overlap.** A test molecule that is not a duplicate of any
training molecule may still share its Bemis-Murcko scaffold with one -- it is
an analogue, not a copy. Deduplication does nothing about this, because
**a scaffold analogue is not a duplicate.**

This one is large. Measured on TDC's own published splits:

    dataset   test   identity-leaked   scaffold-shared
    hERG       131      2  (1.53%)       68  (51.91%)    34x
    AMES      1454      9  (0.62%)      993  (68.29%)   110x
    DILI        95      0  (0.00%)       29  (30.53%)     --

**And deduplication does not touch it.** Removing every identity duplicate
moves the scaffold-shared share of the test set by less than one percentage
point: hERG 51.91% -> 51.16%, AMES 68.29% -> 68.10%, DILI unchanged at 30.53%.
That is the whole point. A duplicate is necessarily also scaffold-shared, so
taking the duplicates out removes a handful of molecules from both sides of the
ratio and leaves the exposure where it was.

**THE SECOND DEFENCE DOES NOT EXIST IN THIS PACKAGE.** This script MEASURES
scaffold overlap; it does not remove it, and neither does any deduplication.
Enforcing scaffold disjointness would mean rebuilding the splits, which would
break comparability with every published number that uses them -- so the
measurement is offered as something to report alongside a result, not as a
repair. A reader who deduplicates on identity and believes the test set is now
structurally independent of training is mistaken, and this script exists partly
to say so with a number.

WHY THIS SHIPS HASHES AND NOT MOLECULES
---------------------------------------
`splits/*.sha256.txt` hold SHA-256 digests of RDKit canonical SMILES, one per
line, sorted. No structures, no labels, no dataset rows. TDC's individual
datasets carry their own upstream licences, and this audit's authors are not
entitled to redistribute the records -- so they do not.

Hashes turn out to be the better artifact anyway. TDC's own `Drug_ID` is not a
portable identifier: for hERG it is a drug name like `(+)-QUINIDINE`, but for
AMES it is `Drug 0`, `Drug 1`, ... -- a positional index that means nothing
outside one particular file ordering. A canonical-SMILES hash is independent of
row order, independent of SMILES spelling, and lets anyone with their own TDC
download confirm they are looking at exactly the same molecules.

Being hashes of a *public* dataset, they are not secret: anyone with a large
structure library could match them back. That is not a flaw here. The point is
to avoid redistributing records, not to conceal which molecules TDC contains --
TDC is public and one command away.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys

SPLITS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "splits")
FINDINGS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "findings.json")
MANIFEST_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "MANIFEST.sha256")

DATASETS = {
    "hERG": {"tdc_name": "hERG", "prefix": "herg"},
    "AMES": {"tdc_name": "AMES", "prefix": "ames"},
    "DILI": {"tdc_name": "DILI", "prefix": "dili"},
}


def sha256_of(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def canonicalize(smiles: str):
    """RDKit canonical SMILES, or None if it does not parse.

    Canonicalization is the whole method: without it, two spellings of one
    molecule look like two molecules and the overlap is undercounted.
    """
    from rdkit import Chem
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    return None if mol is None else Chem.MolToSmiles(mol)


def murcko_scaffold(canonical_smiles: str) -> str:
    """Bemis-Murcko scaffold SMILES, or "" when the molecule has no ring system."""
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold

    mol = Chem.MolFromSmiles(canonical_smiles)
    if mol is None:
        return ""
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
    except Exception:  # noqa: BLE001 -- an unscaffoldable molecule is not fatal
        return ""


def grouping_key(canonical_smiles: str) -> str:
    """What two molecules must share to count as structural analogues here.

    Usually the Murcko scaffold. NOT ALWAYS, and the exception is the whole
    correctness of this measure: an ACYCLIC molecule has no Murcko scaffold, so
    `murcko_scaffold` returns "" for every one of them. Treating that empty
    string as a shared scaffold would mark every acyclic test molecule as
    "shares a scaffold with training" on the grounds that it has no ring system
    -- which is not a structural relationship at all, and inflates the overlap.

    So each acyclic molecule is its own group, keyed by itself. Two molecules
    that share no ring system share nothing.

    This is not hypothetical: the first version of this measure, in the project
    that produced this script, reported 56 of 196 molecules as scaffold-shared
    where the true figure was 24 of 196 -- the difference being 32 acyclic
    molecules all "sharing" the empty scaffold. The count more than doubled.
    """
    scaffold = murcko_scaffold(canonical_smiles)
    return scaffold if scaffold else canonical_smiles


def read_hashes(prefix: str, split: str) -> set:
    path = os.path.join(SPLITS_DIR, f"{prefix}_{split}.sha256.txt")
    if not os.path.exists(path):
        raise SystemExit(f"Missing {path}. This script needs its splits/ directory.")
    out = set()
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                out.add(line)
    return out


def verify_shipped() -> int:
    """Check the shipped hash files are internally consistent.

    Cheap, needs no network and no TDC install, and catches the one way these
    files could mislead: a `*_leaked.sha256.txt` that is not actually the
    intersection of the test and train/valid files beside it.
    """
    failures = 0
    for label, meta in DATASETS.items():
        prefix = meta["prefix"]
        train = read_hashes(prefix, "train")
        valid = read_hashes(prefix, "valid")
        test = read_hashes(prefix, "test")
        leaked = read_hashes(prefix, "leaked")

        recomputed = test & (train | valid)
        ok = recomputed == leaked
        failures += 0 if ok else 1
        print(f"[{'OK  ' if ok else 'FAIL'}] {label}: train={len(train)} "
              f"valid={len(valid)} test={len(test)} leaked={len(leaked)} "
              f"({len(leaked) / len(test):.4%} of test)")
        if not ok:
            print(f"         recomputed intersection has {len(recomputed)} entries, "
                  f"shipped file has {len(leaked)}")

        # The scaffold-shared list cannot be recomputed from hashes -- a hash
        # of a canonical SMILES does not reveal its scaffold, which is the
        # point of shipping hashes. So it is checked for the two things that
        # ARE checkable from here: it must be a subset of the test set, and it
        # must contain the identity-leaked molecules, since a duplicate
        # necessarily shares its own scaffold.
        scaffold_shared = read_hashes(prefix, "scaffold_shared")
        not_in_test = scaffold_shared - test
        leaked_not_scaffold_shared = leaked - scaffold_shared
        sub_ok = not not_in_test and not leaked_not_scaffold_shared
        failures += 0 if sub_ok else 1
        # Guard the ratio: DILI's identity leak is 0, and "29x zero" is not a
        # number. An undefined ratio is printed as undefined.
        ratio = (f"{len(scaffold_shared) / len(leaked):.0f}x the identity leak"
                 if leaked else
                 "identity leak is 0, so the ratio is undefined")
        print(f"[{'OK  ' if sub_ok else 'FAIL'}] {label}: scaffold-shared="
              f"{len(scaffold_shared)} ({len(scaffold_shared) / len(test):.4%} "
              f"of test), {ratio}")
        if not sub_ok:
            if not_in_test:
                print(f"         {len(not_in_test)} scaffold-shared digest(s) "
                      f"are not in the test set")
            if leaked_not_scaffold_shared:
                print(f"         {len(leaked_not_scaffold_shared)} identity-leaked "
                      f"digest(s) missing from scaffold-shared -- a duplicate "
                      f"always shares its own scaffold, so this cannot happen")

        # A digest must be a 64-char lowercase hex string, or these are not
        # SHA-256 values and nothing else in the file can be trusted.
        for name, bucket in (("train", train), ("valid", valid),
                             ("test", test), ("leaked", leaked),
                             ("scaffold_shared", scaffold_shared)):
            bad = [d for d in bucket
                   if len(d) != 64 or any(c not in "0123456789abcdef" for c in d)]
            if bad:
                failures += 1
                print(f"         {name}: {len(bad)} malformed digest(s)")

        # COUNTS, against the numbers this package publishes. Added after a
        # fault injection showed the gap: deleting one line from a
        # *_test.sha256.txt passed every check above and exit code 0, while
        # silently moving hERG's published scaffold-shared share from 51.9084%
        # to 52.3077%. The cross-file checks cannot see it -- a lone test
        # digest that is in neither the leaked nor the scaffold-shared list
        # participates in no relation they test. `findings.json` already
        # carries the counts the report quotes, so a truncated or padded hash
        # file now REFUSES instead of quietly republishing a different
        # percentage.
        published = _published_counts(label)
        if published:
            for name, bucket, key in (
                    ("train", train, "train"), ("valid", valid, "valid"),
                    ("test", test, "test")):
                want = published.get(key)
                if want is not None and len(bucket) != want:
                    failures += 1
                    print(f"[FAIL] {label}: {name} hash file holds "
                          f"{len(bucket)} digest(s), but findings.json "
                          f"publishes {want} distinct molecule(s). A hash "
                          f"file that does not match the published count is "
                          f"a different dataset.")
    return failures


def _manifest_entries() -> dict:
    """`MANIFEST.sha256` as {filename: digest}, or {} if it is absent."""
    out = {}
    try:
        with open(MANIFEST_PATH, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                digest, _, name = line.partition("  ")
                if digest and name:
                    out[name.strip()] = digest.strip()
    except OSError:
        return {}
    return out


def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def write_manifest() -> int:
    """Regenerate `MANIFEST.sha256` over every shipped hash file.

    Run this after deliberately changing a split file, and commit the result.
    It is a separate, explicit command precisely so that regenerating the
    manifest cannot happen as a side effect of verifying it.
    """
    names = sorted(n for n in os.listdir(SPLITS_DIR) if n.endswith(".txt"))
    lines = [
        "# SHA-256 of every file in splits/, one per line, `digest  name`.\n",
        "# Regenerate with:  python audit_tdc_splits.py --write-manifest\n",
        "#\n",
        "# WHAT THIS DOES AND DOES NOT PROTECT AGAINST. It detects ACCIDENTAL\n",
        "# corruption -- a truncated copy, a mangled line ending, a partial\n",
        "# download, an editor that rewrote a file. It does NOT protect against\n",
        "# deliberate tampering: anyone who can edit a hash file can edit this\n",
        "# manifest too. For that you need a signed history of this\n",
        "# repository -- an authenticated source OUTSIDE the directory\n",
        "# being checked. A checksum shipped alongside its data answers\n",
        "# 'did this arrive intact', never 'is this what the authors wrote'.\n",
    ]
    for name in names:
        lines.append(f"{_sha256_file(os.path.join(SPLITS_DIR, name))}  {name}\n")
    with open(MANIFEST_PATH, "w", encoding="utf-8", newline="") as fh:
        fh.writelines(lines)
    print(f"Wrote {os.path.basename(MANIFEST_PATH)}: {len(names)} file(s).")
    return 0


def verify_manifest() -> int:
    """Check every shipped hash file against `MANIFEST.sha256`.

    Added after a fault injection found the one gap the cross-file and count
    checks cannot close: SUBSTITUTING one digest for another, which preserves
    every count and every cross-file relation if the substituted molecule is
    in neither the leaked nor the scaffold-shared list. A byte-level checksum
    over the files themselves catches it; nothing computed FROM those files
    can.
    """
    entries = _manifest_entries()
    if not entries:
        print("[WARN] no MANIFEST.sha256 found; skipping byte-level check. "
              "Regenerate with --write-manifest.")
        return 0
    failures = 0
    on_disk = sorted(n for n in os.listdir(SPLITS_DIR) if n.endswith(".txt"))
    missing = [n for n in entries if not os.path.exists(
        os.path.join(SPLITS_DIR, n))]
    extra = [n for n in on_disk if n not in entries]
    for name in missing:
        failures += 1
        print(f"[FAIL] manifest lists {name}, which is not in splits/")
    for name in extra:
        failures += 1
        print(f"[FAIL] splits/{name} is not listed in the manifest")
    changed = []
    for name in sorted(set(entries) & set(on_disk)):
        got = _sha256_file(os.path.join(SPLITS_DIR, name))
        if got != entries[name]:
            changed.append(name)
            failures += 1
            print(f"[FAIL] splits/{name} does not match the manifest\n"
                  f"         manifest {entries[name][:16]}... "
                  f"on disk {got[:16]}...")
    if not failures:
        print(f"[OK  ] manifest: all {len(entries)} hash file(s) match "
              f"byte for byte")
    return failures


def _published_counts(label: str) -> dict:
    """The distinct-molecule counts this package publishes, per split.

    Read from `findings.json`, which ships beside the hashes and is what the
    report quotes. Returns {} if the file is absent or does not carry counts
    for this label, so an older or trimmed package still verifies rather than
    crashing -- but when the counts ARE there they are binding.
    """
    try:
        with open(FINDINGS_PATH, encoding="utf-8") as fh:
            findings = json.load(fh)
    except (OSError, ValueError):
        return {}
    block = ((findings.get("results") or {}).get(label) or {})
    counts = block.get("distinct_molecules_by_split") or {}
    return {k: v for k, v in counts.items() if isinstance(v, int)}


def audit_live(label: str) -> dict:
    """Download the dataset from TDC and recompute the overlap from scratch.

    This is the real audit: it does not trust the shipped hashes, it reproduces
    them. The shipped files then act as a cross-check that the caller's TDC
    download matches the one the published numbers were measured on.
    """
    from tdc.single_pred import Tox

    meta = DATASETS[label]
    data = Tox(name=meta["tdc_name"])
    split = data.get_split()

    canonical: dict[str, set] = {}
    unparseable = 0
    raw_rows = {}
    for name in ("train", "valid", "test"):
        frame = split[name]
        raw_rows[name] = len(frame)
        bucket = set()
        for smiles in frame["Drug"]:
            canon = canonicalize(smiles)
            if canon is None:
                unparseable += 1
                continue
            bucket.add(canon)
        canonical[name] = bucket

    test = canonical["test"]
    trainvalid = canonical["train"] | canonical["valid"]
    leaked = test & trainvalid

    # SCAFFOLD OVERLAP, the second and much larger exposure.
    train_keys = {grouping_key(c) for c in trainvalid}
    test_keys = {c: grouping_key(c) for c in test}
    scaffold_shared = {c for c, key in test_keys.items() if key in train_keys}
    acyclic_test = {c for c in test if not murcko_scaffold(c)}

    # THE NUMBER THAT MATTERS FOR ANYONE WHO DEDUPLICATES. Among the test
    # molecules that are NOT identity duplicates -- the set left after the
    # standard fix -- how many still share a scaffold with training?
    deduped_test = test - leaked
    deduped_scaffold_shared = scaffold_shared - leaked
    share_before = len(scaffold_shared) / len(test) if test else None
    share_after = (len(deduped_scaffold_shared) / len(deduped_test)
                   if deduped_test else None)

    # Raw-string comparison, for contrast: the same molecule spelled two ways
    # is invisible to it. Reported so the reader can see what canonicalization
    # is worth on this data rather than taking the claim on faith.
    raw_test = set(split["test"]["Drug"])
    raw_tv = set(split["train"]["Drug"]) | set(split["valid"]["Drug"])
    raw_leaked = raw_test & raw_tv

    shipped_test = read_hashes(meta["prefix"], "test")
    shipped_leaked = read_hashes(meta["prefix"], "leaked")
    live_test_hashes = {sha256_of(c) for c in test}
    live_leaked_hashes = {sha256_of(c) for c in leaked}
    try:
        shipped_scaffold = read_hashes(meta["prefix"], "scaffold_shared")
    except SystemExit:
        shipped_scaffold = None
    live_scaffold_hashes = {sha256_of(c) for c in scaffold_shared}

    return {
        "dataset": label,
        "rows_by_split": raw_rows,
        "distinct_canonical_by_split": {k: len(v) for k, v in canonical.items()},
        "unparseable_smiles": unparseable,
        "n_distinct_test": len(test),
        "n_leaked_canonical": len(leaked),
        "leak_rate_of_test": round(len(leaked) / len(test), 6) if test else None,
        "n_leaked_raw_string": len(raw_leaked),
        "canonicalization_found_extra": len(leaked) - len(raw_leaked),
        "matches_shipped_test_set": live_test_hashes == shipped_test,
        "matches_shipped_leaked_set": live_leaked_hashes == shipped_leaked,

        "scaffold": {
            "_what_this_is": (
                "Bemis-Murcko scaffold overlap between the test set and "
                "train+valid. Each acyclic molecule is its own group, so an "
                "acyclic test molecule is never counted as shared merely for "
                "lacking a ring system -- see grouping_key."),
            "n_distinct_train_valid_keys": len(train_keys),
            "n_test_scaffold_shared": len(scaffold_shared),
            "share_of_test_scaffold_shared": (
                round(share_before, 6) if share_before is not None else None),
            "n_acyclic_in_test": len(acyclic_test),
            "n_acyclic_counted_as_shared": len(
                {c for c in acyclic_test if c in scaffold_shared}),
            "after_removing_identity_duplicates": {
                "n_test": len(deduped_test),
                "n_scaffold_shared": len(deduped_scaffold_shared),
                "share_of_test_scaffold_shared": (
                    round(share_after, 6) if share_after is not None else None),
                "_why_this_can_rise": (
                    "An identity duplicate necessarily shares its own "
                    "scaffold, so every leaked molecule is also "
                    "scaffold-shared. Removing them takes the same count off "
                    "the numerator and the denominator, and because the "
                    "numerator is the smaller of the two the SHARE can go up. "
                    "Deduplication is not a partial fix for scaffold overlap; "
                    "it is not a fix at all."),
            },
            "ratio_to_identity_leak": (
                round(len(scaffold_shared) / len(leaked), 2) if leaked else None),
            "matches_shipped_scaffold_shared_set": (
                live_scaffold_hashes == shipped_scaffold
                if shipped_scaffold is not None else None),
        },
        "_scaffold_hashes": sorted(live_scaffold_hashes),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dataset", choices=sorted(DATASETS), action="append",
                        help="Audit only this dataset (repeatable). Default: all.")
    parser.add_argument("--verify-only", action="store_true",
                        help="Check the shipped hash files for internal consistency "
                             "and exit. No network, no TDC install needed.")
    parser.add_argument("--json", default=None, help="Write results here.")
    parser.add_argument("--write-manifest", action="store_true",
                        help="Regenerate MANIFEST.sha256 over splits/ and "
                             "exit. Run this only after deliberately "
                             "changing a split file, then commit the result.")
    args = parser.parse_args()

    print("TDC train/test split leakage audit")
    print("=" * 66)

    if args.write_manifest:
        return write_manifest()

    if args.verify_only:
        failures = verify_shipped() + verify_manifest()
        print("=" * 66)
        print("Shipped hash files are internally consistent, match the "
              "published counts, and match the manifest byte for byte."
              if not failures else f"{failures} problem(s) found.")
        return 1 if failures else 0

    try:
        import rdkit  # noqa: F401
    except ImportError:
        raise SystemExit("rdkit is required. pip install -r requirements.txt")
    try:
        import tdc  # noqa: F401
    except ImportError:
        raise SystemExit(
            "PyTDC is required for a live audit. pip install -r requirements.txt\n"
            "Or run with --verify-only, which needs neither PyTDC nor a network.")

    results = []
    for label in (args.dataset or sorted(DATASETS)):
        print(f"\n--- {label} ---")
        result = audit_live(label)
        results.append(result)
        print(f"  rows:                {result['rows_by_split']}")
        print(f"  distinct canonical:  {result['distinct_canonical_by_split']}")
        print(f"  leaked (canonical):  {result['n_leaked_canonical']} of "
              f"{result['n_distinct_test']} test molecules "
              f"({result['leak_rate_of_test']:.4%})")
        print(f"  leaked (raw string): {result['n_leaked_raw_string']} "
              f"-- canonicalization found {result['canonicalization_found_extra']:+d}")
        print(f"  matches shipped test set:   {result['matches_shipped_test_set']}")
        print(f"  matches shipped leaked set: {result['matches_shipped_leaked_set']}")
        if not result["matches_shipped_test_set"]:
            print("  NOTE: your TDC download differs from the one these numbers were "
                  "measured on (PyTDC 1.1.15, retrieved 2026-09-15). Your own "
                  "recomputed figures above are the ones to trust.")

    print("\n" + "=" * 66)
    total_leaked = sum(r["n_leaked_canonical"] for r in results)
    total_test = sum(r["n_distinct_test"] for r in results)
    print(f"Total: {total_leaked} of {total_test} distinct test molecules across "
          f"{len(results)} dataset(s) also appear in train or valid.")

    if args.json:
        with open(args.json, "w", encoding="utf-8") as f:
            json.dump({"results": results}, f, indent=2)
        print(f"Wrote {args.json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
