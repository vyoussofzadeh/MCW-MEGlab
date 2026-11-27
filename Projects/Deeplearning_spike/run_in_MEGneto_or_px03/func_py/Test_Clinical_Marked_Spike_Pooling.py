from datetime import date, datetime, timedelta, timezone
import json
from pathlib import Path
import warnings

import mne
import numpy as np
import pytest

from Step0b_Pool_Recent_Clinical_Marked_Spikes import (
    annotation_relative_onsets, audit_pairs, classify_mark, discover_runs, months_before,
    read_marked_events, run_numbers, subject_key,
)


def raw_with_offset(first_samp=15000, meas_date=True):
    raw = mne.io.RawArray(np.zeros((1, 20000)),
                         mne.create_info(['MEG0111'], 1000, ['mag']),
                         first_samp=first_samp, verbose='ERROR')
    if meas_date:
        raw.set_meas_date(datetime(2026, 8, 14, 15, 54, tzinfo=timezone.utc))
    return raw


def test_event_fif_disguised_as_annotation_subtracts_first_sample_once(tmp_path):
    path = tmp_path / 'Run02_raw-annot.fif'
    events = np.array([[23235, 0, 1002], [30785, 0, 1002]])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        mne.write_events(path, events, overwrite=True)
    raw = raw_with_offset()
    result = read_marked_events(raw, path)
    assert result[0]['source_format'] == 'event_fif'
    assert result[0]['onset_local_seconds'] == pytest.approx(8.235)
    assert result[0]['stored_onset_seconds'] == pytest.approx(23.235)
    assert result[0]['original_event_sample'] == 23235


def test_true_annotation_absolute_origin_has_same_correct_local_onset():
    raw = raw_with_offset()
    annotations = mne.Annotations([23.235], [0], ['spike'],
                                  orig_time=raw.info['meas_date'])
    local, status = annotation_relative_onsets(raw, annotations)
    assert local[0] == pytest.approx(8.235)
    assert status == 'absolute_annotation_origin_verified'


def test_annotation_origin_difference_is_accounted_for():
    raw = raw_with_offset()
    annotations = mne.Annotations([21.235], [0], ['spike'],
                                  orig_time=raw.info['meas_date'] + timedelta(seconds=2))
    local, _ = annotation_relative_onsets(raw, annotations)
    assert local[0] == pytest.approx(8.235)


def test_missing_origin_with_nonzero_first_sample_requires_explicit_choice():
    raw = raw_with_offset()
    annotations = mne.Annotations([23.235], [0], ['spike'])
    local, status = annotation_relative_onsets(raw, annotations)
    assert np.isnan(local[0])
    assert status == 'ambiguous_missing_annotation_origin'
    local, _ = annotation_relative_onsets(raw, annotations, 'sample-clock')
    assert local[0] == pytest.approx(8.235)
    local, _ = annotation_relative_onsets(raw, annotations, 'local')
    assert local[0] == pytest.approx(23.235)


def test_missing_raw_measurement_date_is_not_guessed():
    raw = raw_with_offset(meas_date=False)
    annotations = mne.Annotations([23.235], [0], ['spike'],
                                  orig_time=datetime(2026, 8, 14, tzinfo=timezone.utc))
    local, status = annotation_relative_onsets(raw, annotations)
    assert np.isnan(local[0])
    assert status == 'missing_raw_measurement_date'


def test_true_annotation_file_is_detected_by_contents(tmp_path):
    raw = raw_with_offset()
    path = tmp_path / 'Run02_raw-annot.fif'
    annotations = mne.Annotations([23.235], [.01], ['spike'],
                                  orig_time=raw.info['meas_date'])
    annotations.save(path, overwrite=True)
    result = read_marked_events(raw, path)
    assert result[0]['source_format'] == 'annotation_fif'
    assert result[0]['onset_local_seconds'] == pytest.approx(8.235, abs=.001)


def make_pair(study, run, suffix='_raw_t_sss_ecgClean_raw'):
    folder = study / 'sss' / run
    folder.mkdir(parents=True, exist_ok=True)
    (folder / (run + suffix + '-annot.fif')).touch()
    (folder / (run + suffix + '.fif')).touch()
    return folder


def test_combined_bdip_marks_related_runs_without_reusing_wrong_annotation(tmp_path):
    study = tmp_path / 'patient_a' / '260814'
    run2 = make_pair(study, 'Run02_spont_supine_cHPI')
    run4 = make_pair(study, 'Run04_spont_supine_cHPI')
    xfit = run2 / 'xfit'
    xfit.mkdir()
    (xfit / 'Run02_Run04__event1002_subsets.bdip').write_bytes(b'fixture')
    (xfit / 'Run02_event1002.bdip').write_bytes(b'fixture')
    rows, _ = discover_runs(tmp_path, date(2026, 7, 28), date(2026, 10, 28))
    assert len(rows) == 2
    assert sum(row['selected_pair'] for row in rows) == 2
    by_run = {row['run_number']: row for row in rows}
    assert Path(by_run[4]['annotation_file']).parent == run4
    assert by_run[4]['bdip_in_same_run_directory'] is False
    assert Path(by_run[2]['annotation_file']).parent == run2


def test_measurement_folder_date_controls_window_not_modification_date(tmp_path):
    for token in ('260727', '260728', '261028', '261029'):
        run = make_pair(tmp_path / 'patient_a' / token, 'Run02_spont_supine')
        (run / 'Run02_event1002.bdip').write_bytes(b'fixture')
    rows, _ = discover_runs(tmp_path, date(2026, 7, 28), date(2026, 10, 28))
    assert {row['study_token'] for row in rows} == {'260728', '261028'}


def test_multiple_processing_variants_do_not_duplicate_a_run(tmp_path):
    study = tmp_path / 'patient_a' / '260814'
    run = make_pair(study, 'Run02_spont_supine')
    make_pair(study, 'Run02_spont_supine', suffix='_raw_t_sss')
    (run / 'Run02_event1002.bdip').write_bytes(b'fixture')
    rows, _ = discover_runs(tmp_path, date(2026, 7, 28), date(2026, 10, 28))
    assert len(rows) == 2 and sum(row['selected_pair'] for row in rows) == 1
    assert next(row for row in rows if row['selected_pair'])['processing_rank'] == 0


def test_unmarked_or_unrecognized_descriptions_are_not_negative_labels():
    assert classify_mark({'description': '1002', 'event_code': 1002}, {1002}, ())[0]
    assert not classify_mark({'description': 'BAD', 'event_code': ''}, {1002}, ())[0]
    assert not classify_mark({'description': 'misc', 'event_code': ''}, {1002}, ())[0]
    assert not classify_mark({'description': '0', 'event_code': 0}, {1002}, ())[0]


def test_calendar_window_and_patient_identity_helpers():
    assert months_before(date(2026, 10, 28), 3) == date(2026, 7, 28)
    assert months_before(date(2026, 5, 31), 3) == date(2026, 2, 28)
    assert run_numbers('Run02_Run04_Run03_Run05__event1002.bdip') == {2, 3, 4, 5}
    assert subject_key('Patient_Name') == subject_key('patient name')


def test_same_event_under_two_codes_is_counted_once_and_unconfirmed_code_does_not_suppress_it(monkeypatch):
    raw = raw_with_offset()
    marks = []
    # An unconfirmed label precedes two confirmed labels at the same sample.
    for ordinal, code in enumerate((1003, 1001, 1002)):
        marks.append({'mark_index': ordinal + 1, 'source_format': 'event_fif',
                      'description': str(code), 'event_code': code,
                      'stored_onset_seconds': 23.235, 'duration_seconds': 0,
                      'onset_local_seconds': 8.235, 'timing_status': 'event_absolute_samples_minus_first_samp'})
    monkeypatch.setattr(mne.io, 'read_raw_fif', lambda *args, **kwargs: raw)
    import Step0b_Pool_Recent_Clinical_Marked_Spikes as pool
    monkeypatch.setattr(pool, 'read_marked_events', lambda *args, **kwargs: marks)
    pair = {'selected_pair': True, 'subject': 'patient_a', 'study_token': '260814',
            'study_date': '2026-08-14', 'run': 'Run02_spont_supine', 'run_number': 2,
            'raw_file': 'fixture.fif', 'annotation_file': 'fixture-annot.fif',
            'bdip_event_codes': json.dumps([1001, 1002])}
    result, _, errors = audit_pairs([pair], {}, True)
    assert not errors
    assert [row['duplicate_mark'] for row in result] == [False, False, True]
    assert sum(row['candidate_for_training_after_qc'] for row in result) == 1
