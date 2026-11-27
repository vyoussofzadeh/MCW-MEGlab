"""Make an expanded clinical onset QA queue from an existing Step0b pool."""

import argparse
import csv
from collections import Counter
from datetime import datetime
import importlib.util
from pathlib import Path
import random


def truth(value):
    return str(value).strip().lower() in {"true", "1", "yes"}


def sample_rows(rows, limit, seed):
    """Prefer coverage of formats, selection rules, and months, one mark per subject."""
    candidates = list(rows)
    random.Random(seed).shuffle(candidates)
    chosen = []
    subjects = set()
    covered = [set() for _ in range(4)]
    keys = lambda row: (
        row["source_format"], row["selection_reason"], row["study_date"][:7],
        int(row["raw_first_sample"]) != 0,
    )

    while len(chosen) < limit:
        remaining = [row for row in candidates if row["subject"] not in subjects]
        if not remaining:
            break

        def priority(row):
            return tuple(value not in seen for value, seen in zip(keys(row), covered))

        row = max(remaining, key=priority)
        chosen.append(row)
        subjects.add(row["subject"])
        for value, seen in zip(keys(row), covered):
            seen.add(value)
    return chosen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pool_dir", type=Path)
    parser.add_argument("--limit", type=int, default=24)
    parser.add_argument("--seed", type=int, default=20261103)
    parser.add_argument("--helper", type=Path, default=Path(__file__).with_name(
        "Step0b_Pool_Recent_Clinical_Marked_Spikes.py"))
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be positive")

    source = args.pool_dir / "pooled_clinical_spike_candidates_PENDING_QC.csv"
    with source.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        required = {
            "event_uid", "subject", "study_token", "study_date", "run", "description",
            "source_format", "selection_reason", "raw_file", "annotation_file",
            "mark_index", "onset_local_seconds", "stored_onset_seconds",
            "raw_first_sample", "candidate_for_training_after_qc",
        }
        missing = required - set(reader.fieldnames or ())
        if missing:
            raise ValueError("Missing Step0b columns: " + ", ".join(sorted(missing)))
        eligible = [row for row in reader if truth(row["candidate_for_training_after_qc"])]

    selected = sample_rows(eligible, args.limit, args.seed)
    if not selected:
        raise ValueError("No candidates passed the automated training checks.")

    spec = importlib.util.spec_from_file_location("clinical_onset_qa", args.helper)
    if spec is None or spec.loader is None:
        raise ValueError(f"Cannot load plotting helper: {args.helper}")
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)

    out_dir = args.pool_dir / ("onset_QA_expanded_" + datetime.now().strftime("%Y%m%d_%H%M%S"))
    out_dir.mkdir(exist_ok=False)
    fields = [
        "event_uid", "subject", "study_date", "run", "description", "source_format",
        "selection_reason", "onset_local_seconds", "raw_first_sample",
        "raw_file", "annotation_file", "plot_file", "status", "error",
        "timing_alignment_reviewed", "label_reviewed", "reviewer", "review_notes",
    ]
    queue_file = out_dir / "onset_QA_review_queue.csv"
    n_plotted = 0
    with queue_file.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for index, source_row in enumerate(selected, 1):
            row = dict(source_row)
            row["onset_local_seconds"] = float(row["onset_local_seconds"])
            row["stored_onset_seconds"] = float(row["stored_onset_seconds"])
            row["raw_first_sample"] = int(row["raw_first_sample"])
            # Use a generated basename, independent of input identifiers.
            plot_file = out_dir / f"QC_{index:02d}.png"
            try:
                helper.plot_one_onset(row, plot_file)
                row.update(plot_file=str(plot_file), status="plotted_pending_visual_review")
                n_plotted += 1
            except Exception as error:
                row.update(status="plot_error", error=str(error))
            writer.writerow(row)
            print(f"QA {index}/{len(selected)}: {row['status']}", flush=True)

    print(f"Plotted {n_plotted}/{len(selected)} marks from {len(selected)} subjects.")
    for reason, count in sorted(Counter(row["selection_reason"] for row in selected).items()):
        print(f"  {reason}: {count}")
    print(f"Review queue: {queue_file}")
    if n_plotted != len(selected):
        raise SystemExit(1)


if __name__ == "__main__":
    main()