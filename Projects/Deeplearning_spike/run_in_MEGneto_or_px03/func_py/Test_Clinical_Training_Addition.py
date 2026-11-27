from collections import Counter
import copy

import pytest

from Step13a_Plan_Clinical_Training_Addition import key, plan_subjects


def synthetic_rows():
    counts = [1, 3, 3, 5, 8, 11, 15, 24, 24, 24, 30, 41, 55, 75, 99, 113, 151, 381]
    rows = []
    for index, count in enumerate(counts):
        for event in range(count):
            rows.append({'subject': 'patient_%02d' % index,
                         'raw_file': 'patient_%02d_raw.fif' % index,
                         'sample_local_zero_based': str(1000 + event * 100),
                         'existing_cohort_role': 'new_patient'})
    return rows


def test_fixed_patient_plan_is_reproducible_and_preserves_input():
    rows = synthetic_rows()
    original = copy.deepcopy(rows)
    a = plan_subjects(rows, 4, 20261028)
    b = plan_subjects(rows, 4, 20261028)
    assert a == b and rows == original
    assert Counter(a.values()) == {'train': 14, 'reserved_positive_only': 4}
    counts = Counter(a[key(row['subject'])] for row in rows)
    assert counts == {'train': 933, 'reserved_positive_only': 130}


def test_all_visits_of_one_patient_share_a_group():
    rows = synthetic_rows()
    rows.append({'subject': 'Patient 00', 'raw_file': 'second_visit.fif',
                 'sample_local_zero_based': '1234', 'existing_cohort_role': 'new_patient'})
    roles = plan_subjects(rows)
    assert roles[key('Patient 00')] == roles[key('patient_00')]


def test_original_validation_test_and_unknown_patients_are_excluded():
    rows = synthetic_rows()
    for old_role in ('val', 'test', 'unknown'):
        rows.append({'subject': old_role + '_patient', 'raw_file': old_role + '.fif',
                     'sample_local_zero_based': '1234', 'existing_cohort_role': old_role})
    roles = plan_subjects(rows)
    for old_role in ('val', 'test', 'unknown'):
        assert roles[key(old_role + '_patient')] == 'excluded_original_holdout_or_unknown'


def test_previously_trained_patient_cannot_become_new_clinical_holdout():
    rows = synthetic_rows()
    rows.append({'subject': 'previous_train_patient', 'raw_file': 'previous.fif',
                 'sample_local_zero_based': '1234', 'existing_cohort_role': 'train'})
    assert plan_subjects(rows)[key('previous_train_patient')] == 'train'


def test_duplicate_physical_event_is_rejected_even_with_another_label():
    rows = synthetic_rows()
    duplicate = dict(rows[0], description='another_report_code')
    with pytest.raises(AssertionError, match='duplicate'):
        plan_subjects(rows + [duplicate])


def test_inconsistent_patient_identity_roles_are_rejected():
    rows = synthetic_rows()
    rows.append({'subject': 'Patient 00', 'raw_file': 'repeat.fif',
                 'sample_local_zero_based': '999', 'existing_cohort_role': 'val'})
    with pytest.raises(AssertionError, match='inconsistent'):
        plan_subjects(rows)


def test_no_holdout_mode_is_explicit_and_retains_every_new_patient():
    roles = plan_subjects(synthetic_rows(), n_holdout=0)
    assert set(roles.values()) == {'train'}
