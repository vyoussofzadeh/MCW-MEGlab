"""Integrity tests for fixed source/patient-balanced training batches."""
import copy
import json

import numpy as np
import pytest
from scipy.io import loadmat

from Step13g_Create_SourcePatient_BatchPlan import (
    DEFAULT_SEED, GROUPS, PLAN_VERSION, allocate_patient_quotas,
    create_batch_plan, metadata_fingerprint, normalize_patient,
    save_batch_plan, validate_batch_plan,
)


def fixture_metadata():
    # Source sizes24/12/10 =>2batches; tiny patients exercise capacity limits.
    specs = [
        (0, "manoj_reviewer", {"reject_a": 1, "reject_b": 3, "reject_c": 20}),
        (1, "manoj_reviewer", {"spike_a": 1, "spike_b": 3, "spike_c": 8}),
        (1, "clinical_report_positive", {"clinical_a": 1, "clinical_b": 2, "clinical_c": 7}),
    ]
    y, sources, subjects = [], [], []
    for label, source, counts in specs:
        for subject, count in counts.items():
            y.extend([label] * count)
            sources.extend([source] * count)
            subjects.extend([subject] * count)
    return np.array(y), np.array(sources), np.array(subjects)


def test_every_batch_exact_composition_all_15_epochs_and_caps():
    y, source, subjects = fixture_metadata()
    before = tuple(array.copy() for array in (y, source, subjects))
    plan, summary = create_batch_plan(y, source, subjects)
    assert plan["BatchRows"].shape == (32, 2, 15)
    assert plan["BatchRows"].dtype == np.uint32
    for epoch in range(15):
        rows = plan["BatchRows"][:, :, epoch].astype(int) - 1
        assert rows.min() >= 0 and rows.max() < len(y)
        for batch in range(2):
            for group in GROUPS:
                ix = rows[:, batch]
                assert np.sum((source[ix] == group.source) & (y[ix] == group.label)) == group.per_batch
        for group in GROUPS:
            ix = rows.reshape(-1)
            ix = ix[(source[ix] == group.source) & (y[ix] == group.label)]
            assert len(ix) == 2 * group.per_batch
            assert np.unique(ix, return_counts=True)[1].max() <= group.repeat_cap
    for array, original in zip((y, source, subjects), before):
        np.testing.assert_array_equal(array, original)
    assert summary["group_epoch_counts"] == [32, 16, 16]


def test_patient_quotas_max_min_and_capacity_all_epochs():
    plan, summary = create_batch_plan(*fixture_metadata())
    patient_keys = np.array([normalize_patient(v) for v in plan["PlanSubjectTrain"].reshape(-1)])
    for epoch_summary in summary["epochs"]:
        rows = plan["BatchRows"][:, :, epoch_summary["epoch"] - 1].reshape(-1).astype(int) - 1
        for group, group_summary in zip(GROUPS, epoch_summary["groups"]):
            assert sum(patient["draw_quota"] for patient in group_summary["patients"]) == group_summary["target_draws"]
            uncapped = []
            for patient in group_summary["patients"]:
                assert patient["draw_quota"] <= patient["draw_capacity"]
                assert patient["draw_capacity"] == group_summary["patient_repeat_capacity_factor"] * patient["unique_rows_available"]
                assert np.sum(patient_keys[rows] == patient["patient_key"]) == patient["draw_quota"]
                if patient["draw_quota"] < patient["draw_capacity"]:
                    uncapped.append(patient["draw_quota"])
            assert max(uncapped) - min(uncapped) <= 1


def test_seed_determinism_difference_and_global_rng_isolation():
    metadata = fixture_metadata()
    np.random.seed(1234)
    before = copy.deepcopy(np.random.get_state())
    a, sa = create_batch_plan(*metadata, seed=DEFAULT_SEED)
    after = np.random.get_state()
    np.testing.assert_array_equal(before[1], after[1])
    assert before[0] == after[0] and before[2:] == after[2:]
    b, sb = create_batch_plan(*metadata, seed=DEFAULT_SEED)
    c, _ = create_batch_plan(*metadata, seed=DEFAULT_SEED + 1)
    np.testing.assert_array_equal(a["BatchRows"], b["BatchRows"])
    assert sa == sb
    assert not np.array_equal(a["BatchRows"], c["BatchRows"])


def test_queues_cover_rows_before_reuse_and_patient_small_capacity():
    _, summary = create_batch_plan(*fixture_metadata())
    for epoch in summary["epochs"]:
        for group in epoch["groups"]:
            for patient in group["patients"]:
                assert patient["unique_rows_used"] == min(patient["draw_quota"], patient["unique_rows_available"])


def test_mat_roundtrip_and_no_overwrite(tmp_path):
    plan, summary = create_batch_plan(*fixture_metadata(), dataset_name="clinical_input.mat")
    output = tmp_path / "plan.mat"
    summary_path = save_batch_plan(output, plan, summary)
    restored = loadmat(output, squeeze_me=False)
    np.testing.assert_array_equal(restored["BatchRows"], plan["BatchRows"])
    np.testing.assert_array_equal(restored["PlanYTrain"], plan["PlanYTrain"])
    for key in ("PlanSourceTrain", "PlanSubjectTrain"):
        text = np.array([str(cell.item()) for cell in restored[key].reshape(-1)])
        np.testing.assert_array_equal(text, plan[key].reshape(-1).astype(str))
    assert str(restored["planVersion"].item()) == PLAN_VERSION
    assert str(restored["datasetName"].item()) == "clinical_input.mat"
    assert json.loads(summary_path.read_text())["metadata_sha256"] == summary["metadata_sha256"]
    with pytest.raises(FileExistsError):
        save_batch_plan(output, plan, summary)


def test_normalized_patient_aliases_are_grouped():
    y, source, subjects = fixture_metadata()
    subjects = subjects.astype(object)
    subjects[0] = "Reject-A"
    subjects[1] = "reject_a"
    _, summary = create_batch_plan(y, source, subjects)
    assert summary["group_patient_counts"][0] == 3
    assert normalize_patient(" Subject_01 ") == "subject01"


@pytest.mark.parametrize("kind", ["empty", "length", "label", "source", "patient", "epochs", "seed", "tiny"])
def test_invalid_inputs_rejected(kind):
    y, source, subjects = fixture_metadata()
    kwargs = {}
    if kind == "empty":
        y, source, subjects = [], [], []
    elif kind == "length":
        subjects = subjects[:-1]
    elif kind == "label":
        y = y.astype(float); y[0] = np.nan
    elif kind == "source":
        source[0] = "unsupported"
    elif kind == "patient":
        subjects[0] = "---"
    elif kind == "epochs":
        kwargs["n_epochs"] = 0
    elif kind == "seed":
        kwargs["seed"] = -1
    elif kind == "tiny":
        use = (y == 0) | (source == "clinical_report_positive")
        first_spike = np.flatnonzero((y == 1) & (source == "manoj_reviewer"))[0]
        use[first_spike] = True
        y, source, subjects = y[use], source[use], subjects[use]
    with pytest.raises(ValueError):
        create_batch_plan(y, source, subjects, **kwargs)


def test_validation_detects_bad_indices_composition_and_repeat_cap():
    plan, _ = create_batch_plan(*fixture_metadata())
    bad = copy.deepcopy(plan)
    bad["BatchRows"][0, 0, 0] = 0
    with pytest.raises(ValueError, match="out-of-range"):
        validate_batch_plan(bad)
    bad = copy.deepcopy(plan)
    bad["BatchRows"][:, 0, 0] = 1
    with pytest.raises(ValueError, match="composition"):
        validate_batch_plan(bad)
    # Preserve batch composition but force all rejected draws onto one row.
    bad = copy.deepcopy(plan)
    rows = bad["BatchRows"][:, :, 0]
    labels = bad["PlanYTrain"].reshape(-1)
    rows[labels[rows - 1] == 0] = 1
    with pytest.raises(ValueError, match="repeat cap"):
        validate_batch_plan(bad)


def test_waterfill_respects_small_patient_caps_and_rejects_impossible():
    rng = np.random.default_rng(1)
    quota = allocate_patient_quotas({"a": 1, "b": 3, "c": 100}, 31, 2, rng)
    assert quota == {"a": 2, "b": 6, "c": 23}
    with pytest.raises(ValueError, match="capacity"):
        allocate_patient_quotas({"a": 1}, 3, 2, rng)


def test_metadata_fingerprint_changes_with_any_identity_field():
    y, source, subjects = fixture_metadata()
    original = metadata_fingerprint(y, source, subjects)
    changed = subjects.copy(); changed[0] = "another"
    assert metadata_fingerprint(y, source, changed) != original
    reversed_rows = np.arange(len(y))[::-1]
    assert metadata_fingerprint(y[reversed_rows], source[reversed_rows], subjects[reversed_rows]) != original
