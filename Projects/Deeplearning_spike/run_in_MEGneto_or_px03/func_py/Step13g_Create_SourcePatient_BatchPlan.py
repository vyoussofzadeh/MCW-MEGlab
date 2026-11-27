"""Create fixed, auditable source/patient-balanced MATLAB training batches.

Reads training metadata only. It never reads waveforms or changes the dataset.
BatchRows is one-based, with dimensions (batch_size, n_batches, n_epochs).
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re

import h5py
import numpy as np
from scipy.io import savemat


PLAN_VERSION = "source_patient_batch_plan_v1"
DEFAULT_SEED = 20261029
DEFAULT_DATASET = Path(r"Z:\AHW_SpikeAnalysis\Processed\ClinicalMarkedSpikes\dataset_DL_ready_ManojPlusClinical_win_m250_p500_bp5_50.mat")


@dataclass(frozen=True)
class GroupSpec:
    name: str
    source: str
    label: int
    per_batch: int
    repeat_cap: int


GROUPS = (
    GroupSpec("Manoj rejected candidates", "manoj_reviewer", 0, 16, 2),
    GroupSpec("Manoj reviewed spikes", "manoj_reviewer", 1, 8, 3),
    GroupSpec("Clinical report spikes", "clinical_report_positive", 1, 8, 2),
)


def normalize_patient(value: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(value).lower())


def allocate_patient_quotas(
    patient_counts: dict[str, int], target: int, repeat_cap: int,
    rng: np.random.Generator,
) -> dict[str, int]:
    """Max-min allocation, with at most repeat_cap * n_rows per patient.

    A randomly ordered pass adds one draw to each still-eligible patient.
    Only an incomplete final pass can differ by one draw among uncapped
    patients. Small patients stop at their capacity rather than repeat more.
    """
    if not patient_counts or any(count <= 0 for count in patient_counts.values()):
        raise ValueError("Every patient must contribute at least one unique row")
    if not isinstance(target, (int, np.integer)) or target < 0:
        raise ValueError("Target must be a nonnegative integer")
    if not isinstance(repeat_cap, (int, np.integer)) or repeat_cap < 1:
        raise ValueError("repeat_cap must be a positive integer")
    keys = sorted(patient_counts)
    caps = {key: repeat_cap * int(patient_counts[key]) for key in keys}
    if sum(caps.values()) < target:
        raise ValueError("Requested draws exceed patient row-repeat capacity")
    quotas = dict.fromkeys(keys, 0)
    left = int(target)
    while left:
        eligible = [key for key in keys if quotas[key] < caps[key]]
        for key in rng.permutation(eligible):
            quotas[str(key)] += 1
            left -= 1
            if not left:
                break
    return quotas


def interleaved_patient_rows(
    patient_rows: dict[str, np.ndarray], quotas: dict[str, int],
    repeat_cap: int, rng: np.random.Generator,
) -> np.ndarray:
    """Draw patient round-robin, without row replacement until exhausted."""
    keys = sorted(patient_rows)
    queues = {key: rng.permutation(patient_rows[key]) for key in keys}
    positions = dict.fromkeys(keys, 0)
    remaining = quotas.copy()
    output = []
    while any(remaining.values()):
        eligible = [key for key in keys if remaining[key] > 0]
        for value in rng.permutation(eligible):
            key = str(value)
            if positions[key] == len(queues[key]):
                queues[key] = rng.permutation(patient_rows[key])
                positions[key] = 0
            output.append(int(queues[key][positions[key]]))
            positions[key] += 1
            remaining[key] -= 1
    result = np.asarray(output, dtype=np.int64)
    for key, rows in patient_rows.items():
        selected = result[np.isin(result, rows)]
        if len(selected) != quotas[key]:
            raise AssertionError("Patient draw quota was not fulfilled")
        if len(selected):
            _, occurrences = np.unique(selected, return_counts=True)
            if int(occurrences.max()) > repeat_cap:
                raise AssertionError("An individual training row exceeded its repeat cap")
    return result


def metadata_fingerprint(y: np.ndarray, sources: np.ndarray, subjects: np.ndarray) -> str:
    rows = [[int(label), str(source), str(subject)] for label, source, subject in zip(y, sources, subjects)]
    payload = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def create_batch_plan(
    y, sources, subjects, *, n_epochs: int = 15, seed: int = DEFAULT_SEED,
    dataset_name: str = "dataset.mat", groups: tuple[GroupSpec, ...] = GROUPS,
) -> tuple[dict, dict]:
    y = np.asarray(y, dtype=float).reshape(-1)
    sources = np.asarray(sources, dtype=str).reshape(-1)
    subjects = np.asarray(subjects, dtype=str).reshape(-1)
    if not len(y) or len(y) != len(sources) or len(y) != len(subjects):
        raise ValueError("Training metadata lengths must be equal and nonzero")
    if len(y) >= 2**32:
        raise ValueError("Training row count exceeds uint32 plan capacity")
    if not np.all(np.isfinite(y)) or not np.all(np.isin(y, [0, 1])):
        raise ValueError("Training labels must be finite binary values")
    if not isinstance(n_epochs, (int, np.integer)) or n_epochs < 1:
        raise ValueError("n_epochs must be a positive integer")
    if not isinstance(seed, (int, np.integer)) or not 0 <= seed < 2**32:
        raise ValueError("seed must be an integer in [0, 2**32)")
    if not groups or any(group.per_batch < 1 or group.repeat_cap < 1 for group in groups):
        raise ValueError("Group batch counts and row-repeat caps must be positive")
    patient_keys = np.asarray([normalize_patient(subject) for subject in subjects])
    if not np.all(patient_keys != ""):
        raise ValueError("Patient identifiers cannot be empty after normalization")
    masks = [(sources == group.source) & (y == group.label) for group in groups]
    if not np.all(np.sum(masks, axis=0) == 1):
        raise ValueError("Every training row must belong to exactly one supported source/label group")
    group_rows = [np.flatnonzero(mask) for mask in masks]
    if any(len(rows) == 0 for rows in group_rows):
        raise ValueError("Every source/label group must contain training rows")
    n_batches = max((len(rows) + group.per_batch - 1) // group.per_batch for rows, group in zip(group_rows, groups))
    batch_size = sum(group.per_batch for group in groups)
    targets = [n_batches * group.per_batch for group in groups]
    for group, rows, target in zip(groups, group_rows, targets):
        if target > group.repeat_cap * len(rows):
            raise ValueError(f"Group {group.name} cannot meet its per-epoch target under its row-repeat cap")
    by_patient = [
        {key: rows[patient_keys[rows] == key] for key in sorted(set(patient_keys[rows]))}
        for rows in group_rows
    ]
    rng = np.random.default_rng(int(seed))
    batches = np.empty((batch_size, n_batches, int(n_epochs)), dtype=np.uint32)
    epoch_summaries = []
    for epoch in range(int(n_epochs)):
        source_queues = []
        group_summaries = []
        for group, rows, patients, target in zip(groups, group_rows, by_patient, targets):
            patient_counts = {key: len(values) for key, values in patients.items()}
            capacity_factor = min(group.repeat_cap, (target + len(rows) - 1) // len(rows))
            quotas = allocate_patient_quotas(patient_counts, target, capacity_factor, rng)
            queue = interleaved_patient_rows(patients, quotas, capacity_factor, rng)
            source_queues.append(queue)
            _, repeats = np.unique(queue, return_counts=True)
            per_patient = []
            for key in sorted(patients):
                selected = queue[np.isin(queue, patients[key])]
                per_patient.append({
                    "patient_key": key, "unique_rows_available": patient_counts[key],
                    "draw_quota": quotas[key], "draw_capacity": capacity_factor * patient_counts[key],
                    "unique_rows_used": len(np.unique(selected)),
                })
            group_summaries.append({
                "name": group.name, "unique_rows_available": len(rows), "target_draws": target,
                "patient_count": len(patients), "unique_rows_used": len(np.unique(queue)),
                "maximum_row_repeats": int(repeats.max()), "row_repeat_cap": group.repeat_cap,
                "patient_repeat_capacity_factor": capacity_factor,
                "patients": per_patient,
            })
        for batch in range(n_batches):
            combined = np.concatenate([
                queue[batch * group.per_batch:(batch + 1) * group.per_batch]
                for queue, group in zip(source_queues, groups)
            ])
            # Rows are shuffled only inside the already-composed batch.
            batches[:, batch, epoch] = (rng.permutation(combined) + 1).astype(np.uint32)
        epoch_summaries.append({"epoch": epoch + 1, "groups": group_summaries})
    fingerprint = metadata_fingerprint(y, sources, subjects)
    plan = {
        "BatchRows": batches,
        "PlanYTrain": y.reshape(-1, 1),
        "PlanSourceTrain": sources.astype(object).reshape(-1, 1),
        "PlanSubjectTrain": subjects.astype(object).reshape(-1, 1),
        "planVersion": PLAN_VERSION,
        "datasetName": str(dataset_name),
        "metadataSha256": fingerprint,
        "planSeed": np.asarray([[seed]], dtype=np.uint32),
        "groupNames": np.asarray([group.name for group in groups], dtype=object).reshape(-1, 1),
        "groupBatchCounts": np.asarray([[group.per_batch for group in groups]], dtype=np.uint32),
        "groupEpochCounts": np.asarray([targets], dtype=np.uint32),
        "groupRowRepeatCaps": np.asarray([[group.repeat_cap for group in groups]], dtype=np.uint32),
        "groupUniqueRows": np.asarray([[len(rows) for rows in group_rows]], dtype=np.uint32),
        "nEpochs": np.asarray([[n_epochs]], dtype=np.uint32),
        "nBatches": np.asarray([[n_batches]], dtype=np.uint32),
    }
    summary = {
        "plan_version": PLAN_VERSION, "dataset_name": str(dataset_name), "metadata_sha256": fingerprint,
        "seed": int(seed), "n_epochs": int(n_epochs), "n_batches": int(n_batches),
        "batch_size": batch_size, "train_rows": len(y),
        "group_batch_counts": [group.per_batch for group in groups],
        "group_epoch_counts": targets,
        "group_unique_rows": [len(rows) for rows in group_rows],
        "group_patient_counts": [len(patients) for patients in by_patient],
        "group_row_repeat_caps": [group.repeat_cap for group in groups],
        "patient_capacity_policy": "ceil(source target / source unique rows) * patient unique rows, bounded by source row-repeat cap",
        "patient_allocation": "Random-order max-min water filling until source quota, bounded by patient capacity.",
        "row_allocation": "Patient round-robin; random rows without replacement until that patient's queue is exhausted.",
        "shuffle_scope": "Within each fixed-composition batch only; never shuffle the epoch globally.",
        "epochs": epoch_summaries,
    }
    validate_batch_plan(plan, groups)
    return plan, summary


def validate_batch_plan(plan: dict, groups: tuple[GroupSpec, ...] = GROUPS) -> None:
    y = np.asarray(plan["PlanYTrain"]).reshape(-1)
    sources = np.asarray(plan["PlanSourceTrain"], dtype=str).reshape(-1)
    rows = np.asarray(plan["BatchRows"])
    n_batches = int(np.asarray(plan["nBatches"]).item())
    n_epochs = int(np.asarray(plan["nEpochs"]).item())
    if rows.shape != (sum(group.per_batch for group in groups), n_batches, n_epochs):
        raise ValueError("Batch plan dimensions are invalid")
    if not np.all((rows >= 1) & (rows <= len(y))):
        raise ValueError("Batch plan contains an out-of-range MATLAB row index")
    zero = rows.astype(np.int64) - 1
    for epoch in range(n_epochs):
        for batch in range(n_batches):
            indices = zero[:, batch, epoch]
            for group in groups:
                actual = np.sum((y[indices] == group.label) & (sources[indices] == group.source))
                if actual != group.per_batch:
                    raise ValueError("Batch source composition is invalid")
        indices = zero[:, :, epoch].reshape(-1)
        for group in groups:
            use = indices[(y[indices] == group.label) & (sources[indices] == group.source)]
            _, repeats = np.unique(use, return_counts=True)
            if int(repeats.max()) > group.repeat_cap:
                raise ValueError("Per-epoch training row-repeat cap was exceeded")


def decode_char(node: h5py.Dataset) -> str:
    return "".join(chr(int(value)) for value in node[()].reshape(-1, order="F") if value)


def read_text_column(file: h5py.File, name: str) -> np.ndarray:
    node = file[name]
    if h5py.check_dtype(ref=node.dtype):
        return np.asarray([decode_char(file[ref]) if ref else "" for ref in node[()].reshape(-1, order="F")])
    raise ValueError(f"Expected a MATLAB cell-string column: {name}")


def read_training_metadata(dataset: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    with h5py.File(dataset, "r") as file:
        y = file["y_train"][()].reshape(-1)
        sources = read_text_column(file, "training_source")
        subjects = read_text_column(file, "subject_id_train")
        if file["X_train"].shape[-1] != len(y):
            raise ValueError("Training waveform/label counts differ")
    return y, sources, subjects


def save_batch_plan(output: Path, plan: dict, summary: dict, *, overwrite: bool = False) -> Path:
    summary_path = output.with_suffix(".summary.json")
    if not overwrite and (output.exists() or summary_path.exists()):
        raise FileExistsError("A plan or its summary already exists; choose another output path")
    if not output.parent.is_dir():
        raise FileNotFoundError(f"Output directory does not exist: {output.parent}")
    savemat(str(output), plan, appendmat=False, format="5", do_compression=True, oned_as="column")
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary_path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", type=Path, default=DEFAULT_DATASET)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("ManojPlusClinical_SourcePatient_BatchPlan_v1.mat"))
    parser.add_argument("--epochs", type=int, default=15)
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()
    before = args.dataset.stat()
    y, sources, subjects = read_training_metadata(args.dataset)
    plan, summary = create_batch_plan(y, sources, subjects, n_epochs=args.epochs,
                                      seed=args.seed, dataset_name=args.dataset.name)
    after = args.dataset.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError("Dataset changed while creating the plan")
    summary["source_dataset_size_and_mtime_unchanged"] = True
    summary_path = save_batch_plan(args.output, plan, summary, overwrite=args.overwrite)
    # Deliberately omit per-patient identifiers from console output.
    print(json.dumps({key: summary[key] for key in (
        "plan_version", "metadata_sha256", "seed", "n_epochs", "n_batches", "batch_size",
        "train_rows", "group_batch_counts", "group_epoch_counts", "group_unique_rows",
        "group_patient_counts", "group_row_repeat_caps",
    )} | {"mat_file": str(args.output), "summary_file": str(summary_path)}))


if __name__ == "__main__":
    main()
