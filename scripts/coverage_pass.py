#!/usr/bin/env python3
"""
coverage_pass.py - walk DRAFT_report.md one sentence at a time and record,
for each, whether anything actually tested it.

Why this exists. verify_report.py checks 75 claims, and every one matches.
That says the numbers on the claim list are right. It does NOT say the list
covers the report, because the list was built by reading the report - which
is exactly the step at which a sentence can be missed. One such miss was
found by hand (the Summary's "decays monotonically", added later as claim
S4). This pass makes the coverage visible instead of asserting it.

Each sentence gets one of three verdicts:

  checked      a claim in verify_report.py tests it; the claim ids are given
  not-a-claim  it asserts nothing testable - a bridge, a definition, a
               statement of what the text itself does
  unchecked    it asserts something no test here reaches: a claim about the
               literature, a generalisation beyond this dataset, an
               interpretation, a procedural assurance, or a number from a
               step verify_report.py does not recompute

A sentence can be `checked` and still carry an untested clause. Those are
named in the `untested_part` column rather than hidden behind the verdict,
and counted separately. Treat `checked` with a non-empty `untested_part` as
partial coverage.

Each verdict is keyed by the sentence's position and guarded by a
fingerprint of its text, so a report edited under this mapping fails loudly
instead of quietly describing the wrong sentence.

This script tests nothing itself. It is a map of what was and was not
tested, and it is only as good as the reading behind it.

Usage:  .venv/bin/python scripts/coverage_pass.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

CHECKED, NOT_A_CLAIM, UNCHECKED = "checked", "not-a-claim", "unchecked"

# index -> (verdict, claim ids, note, untested part of the sentence)
# The fingerprint guards the mapping: if the report changes, the run fails.
V: dict[int, tuple] = {
 6: (UNCHECKED, "",
      "Background assertion about structure-based models in general. This "
      "work demonstrates it for its own 55 assays (S4, R1c); the general "
      "claim is not tested.",
      "the whole sentence"),
 7: (UNCHECKED, "",
      "Claim about the literature - 'widely proposed'. No survey or "
      "citation count was done.",
      "the whole sentence"),
 8: (CHECKED, "C7 C3 M2 S1 R2j R2f",
      "Counts, the held-out cluster design, and both halves of the finding.",
      "'the published signature of it working' characterises other papers' "
      "results; only this dataset's sweep was tested"),
 9: (CHECKED, "S4 S3",
      "Both halves tested.",
      ""),
 10: (CHECKED, "R2c R2e4 R2f R2m R2n",
      "The blending half is tested by the sweep; 'level' is now carried by "
      "R2m and R2n, which re-derive Step 04e's two tests from the "
      "predictions.",
      ""),
 11: (CHECKED, "S1 S2",
      "",
      ""),
 12: (CHECKED, "R3e R3a R3d",
      "'about one hundredth' = +0.012 and +0.015.",
      ""),
 15: (CHECKED, "P1 P2 C2",
      "Deposit, paper and assay count.",
      "'U2OS cells' and 'drawn from ChEMBL and PubChem' are source "
      "metadata, not verified against the deposit"),
 16: (CHECKED, "C4",
      "Fingerprint width and radius recomputed.",
      "'standardised to the parent fragment' is a method statement, "
      "recorded in step01_summary.json but not re-derived here"),
 17: (CHECKED, "C7b C1",
      "",
      ""),
 18: (CHECKED, "C7c C3",
      "Both counts recounted.",
      "that every test fold held at least 20 of each class is the selection "
      "rule, read from step01_summary.json, not re-derived"),
 19: (UNCHECKED, "",
      "Procedural assurance. Evidenced by the locked assay list and the "
      "order of the commits, not by any test here.",
      "the whole sentence"),
 20: (CHECKED, "C6 M2",
      "Fold count, and the similarity guarantee the cluster split buys.",
      "M2 is read from step02_summary.json rather than recomputed from the "
      "fingerprints"),
 21: (CHECKED, "M1",
      "The distance itself is recomputed by M1; the wording of the sentence "
      "did not change, only a citation was added.",
      "the attribution to Hosni et al. 2026 for the continuous "
      "applicability-domain framing is bibliographic, and nothing here "
      "tests it"),
 22: (CHECKED, "M3 M4",
      "The variant was refitted and does decline.",
      ""),
 23: (CHECKED, "C8",
      "Identical test sets. E is rebuilt from A and D at weight 0.5 "
      "throughout, so the definition is exercised by every E claim.",
      "'at a weight fixed in advance' is procedural"),
 24: (CHECKED, "C8",
      "",
      ""),
 25: (CHECKED, "",
      "No claim id: this describes the estimator, and verify_report.py "
      "reimplements it independently - full dummy-variable least squares "
      "against the analysis's demeaning, agreeing to 0.0e+00 - then "
      "reproduces every banded number with it. That agreement is the test.",
      ""),
 29: (CHECKED, "R1a R1b",
      "",
      ""),
 30: (CHECKED, "R1c R1d R1d2",
      "",
      ""),
 31: (CHECKED, "R1e R1f",
      "",
      ""),
 32: (CHECKED, "R1g R1h",
      "",
      ""),
 33: (CHECKED, "R1i",
      "The correlation is recomputed.",
      "'because a larger assay packs its chemical space more densely' is a "
      "mechanism, not a measured quantity"),
 34: (CHECKED, "R1j",
      "Recounted from the predictions: the nearest band draws on 45 assays "
      "with a median size of 703, the furthest on all 55 with a median of "
      "584 - fewer assays, larger ones.",
      "'a few' describes the compounds, not the assays: 45 of 55 assays "
      "reach the nearest band, but they contribute only 2.8% of the rows"),
 35: (UNCHECKED, "",
      "Universal generalisation to any applicability-domain analysis. "
      "Demonstrated here for 55 assays; asserted for all.",
      "the whole sentence"),
 37: (CHECKED, "R2a R2b",
      "",
      ""),
 38: (CHECKED, "R2m R2n",
      "Both halves re-derived from the predictions rather than read back "
      "from step04e_summary.json. Balanced panel: D +0.0759, CI [+0.0327, "
      "+0.1293], excludes zero - it holds. Paired half-against-half: D "
      "-0.0027, Wilcoxon p = 0.651 - it fails. This is the sentence that "
      "licenses the word 'level' in the Summary, so it was the gap worth "
      "closing first.",
      ""),
 39: (CHECKED, "R2c",
      "",
      ""),
 40: (CHECKED, "R2d R2e4 R2f",
      "",
      ""),
 41: (CHECKED, "R2e R2e2 R2e3",
      "",
      ""),
 42: (UNCHECKED, "",
      "A general statement about what blending does. The sweep (R2e4, R2f) "
      "demonstrates it for this pair of models; the 'whatever the level "
      "model knows' generalisation is not tested.",
      "the whole sentence"),
 43: (UNCHECKED, "",
      "Interpretive conclusion. It follows from the sweep but is not itself "
      "a measurable quantity.",
      "the whole sentence"),
 44: (NOT_A_CLAIM, "",
      "Rhetorical bridge.",
      ""),
 45: (CHECKED, "R2j R2k",
      "",
      ""),
 46: (CHECKED, "R2i",
      "",
      ""),
 47: (CHECKED, "S1 S2",
      "",
      ""),
 48: (UNCHECKED, "",
      "Explicit generalisation beyond the dataset. Now worded as 'This "
      "argument generalises', which states it as reasoning rather than as a "
      "measured result - which is what it is. Still untested, and now "
      "honestly labelled as untestable.",
      "the whole sentence"),
 49: (CHECKED, "M1",
      "",
      ""),
 50: (UNCHECKED, "",
      "Theoretical argument about structure-blind models in general. This "
      "is the paper's central methodological point and it is reasoned, not "
      "measured.",
      "the whole sentence"),
 51: (UNCHECKED, "",
      "Claim about other published work. It now names a specific instance "
      "(Camilleri et al. 2024) rather than gesturing at a literature, which "
      "makes it checkable in principle and still unchecked here: whether "
      "that paper has this shape was not tested, and no survey of the wider "
      "literature was done.",
      "the whole sentence"),
 53: (CHECKED, "R3f R1c",
      "",
      ""),
 54: (CHECKED, "R3e R3a R3b R3c R3d",
      "",
      ""),
 55: (CHECKED, "C5 R2j R2k R3e",
      "Feature count, and that the full profile adds nothing detectable "
      "over structure. The Seal et al. 2026 citation has been moved out of "
      "this sentence into its own, so what remains here is the report's own "
      "finding.",
      "'roughly how many survived' is an interpretation of the proxy that "
      "Step 04a could NOT validate against concentration; the report says "
      "so in its Limitations"),
 56: (UNCHECKED, "",
      "A statement about another group's published finding and about their "
      "explanation for it. Nothing in this repository tests either half. It "
      "replaces an earlier, looser paraphrase that had said they 'report "
      "the same'.",
      "the whole sentence"),
 57: (UNCHECKED, "",
      "Three things, none of them tested here. That the full profiles beat "
      "a cell-count baseline on their 24-assay benchmark is their result, "
      "and it is the strongest published counter-evidence to this report's "
      "result 3, reported here for that reason. That this panel is one of "
      "the existing viability-biased kind is a classification nobody "
      "checked in this work: no assay of the 55 was examined for viability "
      "bias. The pointer to Limitations is a cross-reference, true by "
      "inspection.",
      "the whole sentence"),
 58: (CHECKED, "CY1 CY2 CY3 CY4",
      "",
      ""),
 59: (CHECKED, "CY5",
      "",
      ""),
 61: (CHECKED, "R4a R4b R3e",
      "The range, the share and the count of surviving comparisons.",
      "'with heavily overlapping intervals' is qualitative and not tested; "
      "the intervals are in "
      "tables/step04d_paper_figure__paper_figure_curves.csv"),
 62: (UNCHECKED, "",
      "Interpretive. Supported by R4a and R2j, not tested as stated.",
      "the whole sentence"),
 64: (CHECKED, "R5n",
      "The 33 held-back assays are counted.",
      "'leaves the primary curves bit-identical' is Step 04f's own "
      "integrity check (0.000e+00 against step04d_summary.json); "
      "verify_report.py recomputes the 88-assay changes but not that bit- "
      "identity"),
 65: (CHECKED, "R5A R5C R5E R5D",
      "The four changes are recomputed, which tests the signs.",
      "'the ordering is unchanged' and 'every interval overlaps its "
      "55-assay counterpart' are not separately tested; the intervals come "
      "from Step 04f and are not recomputed here"),
 66: (CHECKED, "R5s",
      "The 88-assay intervals are bootstrapped here from the pooled "
      "predictions. Of the three declining models, only A's interval "
      "excludes zero on both sets. The sentence now says 'of the three "
      "declining models' outright, so the reading is no longer left to the "
      "reader.",
      "'precision falls slightly' is not separately quantified"),
 67: (CHECKED, "R5t R2n",
      "Both halves tested. D's interval excludes zero on both sets (R5s's "
      "recomputation), and D's rise fails the paired half-against-half test "
      "(R2n: -0.0027, Wilcoxon p = 0.651). The objection is now met in its "
      "own paragraph rather than two sections later.",
      ""),
 68: (CHECKED, "R5p",
      "Both percentages recomputed.",
      "'the same size-distance coupling as in result 1, seen from the other "
      "side' is an interpretive link"),
 71: (CHECKED, "S1 R2j",
      "Restates the tested finding as advice.",
      ""),
 72: (CHECKED, "R3e R2k",
      "",
      ""),
 73: (CHECKED, "D1 D2 S3 R1g",
      "The concatenated model's 0.008 and 95.3%, and the pooling bias.",
      "'lets the continuous features crowd structure out' is a mechanism, "
      "and 'a structure-blind comparator will flatter itself' is a "
      "generalisation; neither is tested"),
 76: (CHECKED, "L5",
      "'Not a raw count' is now settled by the stored values themselves: "
      "4,008 of 9,301 are negative and 9,220 are non-integer, which a raw "
      "count cannot be. The source column is Cells_Number_Object_Number.",
      "'no per-plate baseline is recoverable from the release' is a claim "
      "about absence that no test on these outputs can reach"),
 77: (CHECKED, "L1",
      "L1 is itself only checked against Step 04a's stored summary, not "
      "recomputed from the 1.1 GB raw table.",
      "'the released profiles are medians across doses' is source metadata"),
 78: (UNCHECKED, "",
      "An interpretive scoping claim. It rests on classifying this panel as "
      "one of the viability-biased benchmarks Seal et al. 2026 identify, "
      "which is not tested here: no assay of the 55 was examined for "
      "viability bias in this work. It limits result 3 only, and results 1, "
      "2 and 4 do not depend on it.",
      "the whole sentence"),
 79: (CHECKED, "L3",
      "The 3:1 cap is recounted from the released table.",
      "'binary hit calls of varying quality' is qualitative; 'no "
      "prevalence-dependent metric is reported' is a statement about this "
      "report, true by inspection"),
 80: (CHECKED, "L2",
      "",
      ""),
 81: (CHECKED, "L4",
      "Recounted with RDKit.",
      ""),
 82: (UNCHECKED, "",
      "Source metadata about the cell line and the dose aggregation. Not "
      "verified against the deposit.",
      "the whole sentence"),
}


# sha1[:10] of each sentence as this mapping was written. The
# verdicts above are keyed by position, so if the report changes
# under them they would silently describe the wrong sentence.
# These make that a loud failure instead. Regenerate deliberately,
# after re-reading the sentence that changed - never to clear an
# error.
FP: dict[int, str] = {
    6: "385ed32430", 7: "c55ad1bbdd", 8: "2e8f51ea53", 9: "3a13af836f",
    10: "7571530019", 11: "719d50ddc1", 12: "c1e4040eec", 15: "1f853fc8b2",
    16: "6d07ff9d69", 17: "399b8f798a", 18: "2397558a71", 19: "e400df7277",
    20: "ca2dbfb5c9", 21: "aa34c7f803", 22: "f916cddced", 23: "410dba2929",
    24: "d6f4c6bd72", 25: "18ec17ac35", 29: "c6a5d8b984", 30: "6c352b4dc7",
    31: "3cc42e6c61", 32: "dfc002b9ac", 33: "95e432fcd9", 34: "9beac0e68b",
    35: "4fcad89e87", 37: "c30ff265fc", 38: "011571fd41", 39: "47ed93194b",
    40: "f302581bff", 41: "bcac0cd828", 42: "ebcecdf885", 43: "e102b3f35f",
    44: "aed9147421", 45: "7eddb26293", 46: "654ec41f71", 47: "02909fde0e",
    48: "f7fa492484", 49: "9d9c6608f6", 50: "eacbf70086", 51: "53d8cee986",
    53: "6bcc5868cb", 54: "d284b70ff5", 55: "ab02823fd3", 56: "ac4a144ca0",
    57: "66f18199f3", 58: "37365b18ac", 59: "11227fca6d", 61: "e08a147541",
    62: "3cc513659b", 64: "f5a139642c", 65: "23271befb0", 66: "ea21e9a526",
    67: "82dd338cc4", 68: "3cd37579a0", 71: "59f8923316", 72: "899e043728",
    73: "fee2782a52", 76: "a396b423c8", 77: "62ced86bb5", 78: "a462bf6a47",
    79: "cae972c9fe", 80: "11e69fdadc", 81: "83d0c87a20", 82: "4fc4055e13",
}


def report_version(txt: str) -> str:
    """
    Identify the report this run is reading.

    Looking for "Draft vN" used to be enough. The finished document drops
    that marker, so the guard would have quietly matched nothing and stopped
    protecting anything. It now pins on the byline date instead, and still
    reports a draft marker if one ever comes back.
    """
    m = re.search(r"Draft (v\d+)", txt)
    if m:
        return m.group(1)
    m = re.search(r"^\*\*J\.-J\. Roukens\*\*\s*\S\s*(.+?)\s*$", txt,
                  re.M)
    return f"final, {m.group(1)}" if m else "no byline"


def segment(txt: str) -> list[tuple[str, str]]:
    blocks, cur = [], []
    for line in txt.split("\n"):
        st = line.strip()
        flush = None
        if st.startswith("#"):
            flush = ("heading", st)
        elif st == "---":
            flush = ("rule", st)
        elif st.startswith("**J.-J."):
            flush = ("byline", st)
        elif re.match(r"^(Seal S\.|Camilleri F\.|Hosni Z\.)", st):
            flush = ("reference", st)
        elif not st:
            if cur:
                blocks.append(("prose", " ".join(cur)))
                cur = []
            continue
        if flush:
            if cur:
                blocks.append(("prose", " ".join(cur)))
                cur = []
            blocks.append(flush)
        else:
            cur.append(st)
    if cur:
        blocks.append(("prose", " ".join(cur)))

    abbr = (r"(?<!\be\.g)(?<!\bi\.e)(?<!\bet al)(?<!\bcf)(?<!\bvs)"
            r"(?<!\bDr)(?<!\bNo)")
    out = []
    for k, b in blocks:
        if k != "prose":
            out.append((k, b))
            continue
        for s in re.split(abbr + r"(?<=[.!?])\s+(?=[A-Z“\"*—]|\*\*)",
                          b):
            s = s.strip()
            if s:
                out.append(("sentence", s))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--project-root", type=Path,
                    default=Path(__file__).resolve().parent.parent)
    args = ap.parse_args()
    root = args.project_root.resolve()
    out = root / "verification"
    out.mkdir(parents=True, exist_ok=True)

    draft = root / "DRAFT_report.md"
    txt = draft.read_text(encoding="utf-8")
    ver = report_version(txt)
    units = segment(txt)

    rows, missing = [], []
    for i, (kind, s) in enumerate(units, 1):
        if kind != "sentence":
            rows.append({"n": i, "kind": kind, "verdict": "structural",
                         "claim_ids": "", "sentence": s, "note": "",
                         "untested_part": ""})
            continue
        if i not in V:
            missing.append((i, s, "no verdict recorded for this sentence"))
            rows.append({"n": i, "kind": kind, "verdict": "UNMAPPED",
                         "claim_ids": "", "sentence": s,
                         "note": "no verdict recorded for this sentence",
                         "untested_part": "the whole sentence"})
            continue
        got = hashlib.sha1(s.encode()).hexdigest()[:10]
        if FP.get(i) != got:
            missing.append((i, s, f"sentence changed since the mapping was "
                                  f"written (fingerprint {FP.get(i)} -> "
                                  f"{got}); its verdict is not trustworthy"))
            rows.append({"n": i, "kind": kind, "verdict": "UNMAPPED",
                         "claim_ids": "", "sentence": s,
                         "note": "fingerprint mismatch - the sentence was "
                                 "edited after this verdict was recorded",
                         "untested_part": "the whole sentence"})
            continue
        verdict, ids, note, untested = V[i]
        rows.append({"n": i, "kind": kind, "verdict": verdict,
                     "claim_ids": ids, "sentence": s, "note": note,
                     "untested_part": untested})

    tab = pd.DataFrame(rows)
    sent = tab[tab.kind == "sentence"]
    n_sent = len(sent)
    counts = sent.verdict.value_counts().to_dict()
    partial = sent[(sent.verdict == CHECKED) & (sent.untested_part != "")]

    lines = []

    def log(s=""):
        print(s)
        lines.append(s)

    log("=" * 78)
    log("Sentence-by-sentence coverage of DRAFT_report.md")
    log("=" * 78)
    log(f"  report          : {ver}")
    log(f"  units           : {len(units)}  "
        f"({n_sent} sentences, {len(units) - n_sent} structural)")
    log()
    for k in (CHECKED, NOT_A_CLAIM, UNCHECKED, "UNMAPPED"):
        if counts.get(k):
            log(f"  {k:<14}: {counts[k]:>3}"
                + (f"   ({len(partial)} of them carry an untested clause)"
                   if k == CHECKED else ""))
    log()
    log(f"  claim ids cited : "
        f"{len(set(' '.join(sent.claim_ids).split()))} distinct")

    if missing:
        log("\n  *** SENTENCES WHOSE VERDICT CANNOT BE TRUSTED ***")
        log("  The report has changed since this mapping was written. "
            "Re-read these before believing anything above.")
        for i, s, why in missing:
            log(f"    {i:>3}  {s[:92]}")
            log(f"         {why}")

    log()
    log("-" * 78)
    log("UNCHECKED - what no test here reaches")
    log("-" * 78)
    for _, r in sent[sent.verdict == UNCHECKED].iterrows():
        log(f"\n  [{r['n']}] {r['sentence']}")
        log(f"      -> {r['note']}")

    log()
    log("-" * 78)
    log("CHECKED BUT PARTIAL - a tested sentence with an untested clause")
    log("-" * 78)
    for _, r in partial.iterrows():
        log(f"\n  [{r['n']}] {r['sentence'][:96]}"
            + ("..." if len(r["sentence"]) > 96 else ""))
        log(f"      tested   : {r['claim_ids']}")
        log(f"      untested : {r['untested_part']}")

    log()
    log("-" * 78)
    log("NOT A CLAIM")
    log("-" * 78)
    for _, r in sent[sent.verdict == NOT_A_CLAIM].iterrows():
        log(f"  [{r['n']}] {r['sentence']}  -> {r['note']}")

    # The five claims that closed the first pass's four numeric gaps.
    # Each should still be cited by a sentence the map calls checked.
    CLOSED_GAPS = ["R1j", "R2m", "R2n", "R5s", "L5"]
    cited_by_checked = {c for ids in sent[sent.verdict == CHECKED].claim_ids
                        for c in ids.split()}
    loose = [c for c in CLOSED_GAPS if c not in cited_by_checked]

    log()
    log("=" * 78)
    log("HOW TO READ THIS")
    log("=" * 78)
    log("  A verdict of 'unchecked' is not a verdict of 'wrong'. The ones")
    log("  above are claims about the literature, generalisations beyond")
    log("  this dataset, interpretations, a procedural assurance and source")
    log("  metadata - the kind of sentence a numerical check cannot reach,")
    log("  and which a reader should weigh as argument rather than as")
    log("  measurement. None of them is a number.")
    log()
    log("  The first pass was different. It found four sentences whose")
    log("  numbers sat in the outputs but were never recomputed, and")
    log("  closing those four took five claims: R1j, R2m, R2n, R5s and L5,")
    log("  two of them for the one sentence that makes two separate claims.")
    # Checked against the table rather than asserted, so this paragraph
    # cannot go stale the way its predecessor did.
    if not loose:
        log("  All five are cited by checked sentences above.")
    else:
        log(f"  *** {' '.join(loose)} no longer sits on a checked sentence.")
        log("  The gap that claim closed has reopened; re-read it. ***")
    log()
    log("  This map is only as good as the reading behind it; a sentence")
    log("  can be misclassified, and the mapping is hand-written.")

    tab.to_csv(out / "coverage_table.csv", index=False)
    (out / "coverage_pass.log").write_text("\n".join(lines) + "\n",
                                           encoding="utf-8")
    (out / "coverage_summary.json").write_text(json.dumps({
        "draft_version": ver, "n_units": len(units), "n_sentences": n_sent,
        "counts": counts, "n_checked_but_partial": len(partial),
        "unmapped": [{"n": i, "why": w} for i, _, w in missing],
        "unchecked": [{"n": int(r["n"]), "sentence": r["sentence"],
                       "why": r["note"]}
                      for _, r in sent[sent.verdict == UNCHECKED].iterrows()],
        "checked_but_partial": [{"n": int(r["n"]), "claim_ids": r["claim_ids"],
                                 "untested_part": r["untested_part"]}
                                for _, r in partial.iterrows()],
    }, indent=2), encoding="utf-8")
    log()
    log("  Written:")
    for f in ("coverage_table.csv", "coverage_summary.json",
              "coverage_pass.log"):
        log(f"    {out / f}")
    (out / "coverage_pass.log").write_text("\n".join(lines) + "\n",
                                           encoding="utf-8")
    return 1 if missing else 0


if __name__ == "__main__":
    raise SystemExit(main())
