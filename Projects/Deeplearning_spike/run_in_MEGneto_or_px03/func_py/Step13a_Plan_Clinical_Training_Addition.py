"""Create a fixed patient-level plan for adding clinical positive epochs.

Patients reserved here never enter the augmented training split. Their marks
remain a positive-only holdout, not a complete discrimination test set.
"""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import random
import re


def key(value):
    return re.sub(r'[^a-z0-9]', '', str(value).lower())


def truth(value):
    return str(value).strip().lower() == 'true'


def plan_subjects(rows, n_holdout=4, seed=20261028):
    by_subject = defaultdict(list)
    physical_events = set()
    for row in rows:
        event = (row['raw_file'], int(row['sample_local_zero_based']))
        assert event not in physical_events, 'Clinical input contains duplicate event locations'
        physical_events.add(event)
        by_subject[key(row['subject'])].append(row)
    roles = {}
    new_subjects = []
    for sid, subject_rows in by_subject.items():
        old_roles = {row['existing_cohort_role'] for row in subject_rows}
        assert len(old_roles) == 1, 'A patient has inconsistent original cohort roles'
        old_role = next(iter(old_roles))
        if old_role in ('val', 'test', 'unknown'):
            roles[sid] = 'excluded_original_holdout_or_unknown'
        elif old_role == 'train':
            roles[sid] = 'train'
        elif old_role == 'new_patient':
            new_subjects.append(sid)
        else:
            raise ValueError('Unexpected cohort role: ' + old_role)
    assert 0 <= n_holdout < len(new_subjects), 'Need new patients in both train and reserved groups'
    ordered = sorted(new_subjects, key=lambda sid: (len(by_subject[sid]), sid))
    rng = random.Random(seed)
    held_out = set()
    # One patient from each event-count stratum, using only dataset counts.
    # No model predictions or test outcomes are used to select patients.
    for group in range(n_holdout):
        stratum = ordered[group * len(ordered) // n_holdout:
                          (group + 1) * len(ordered) // n_holdout]
        held_out.add(rng.choice(stratum))
    for sid in new_subjects:
        roles[sid] = 'reserved_positive_only' if sid in held_out else 'train'
    return roles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pool', type=Path, required=True)
    parser.add_argument('--out-dir', type=Path, required=True)
    parser.add_argument('--holdout-patients', type=int, default=4)
    parser.add_argument('--seed', type=int, default=20261028)
    args = parser.parse_args()
    assert not args.out_dir.exists(), 'Choose a fresh planning folder'
    with args.pool.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        fields, rows = list(reader.fieldnames), list(reader)
    assert rows and all(truth(row['onset_in_recording']) for row in rows)
    assert all(truth(row['selected_clinical_spike_candidate']) for row in rows)
    roles = plan_subjects(rows, args.holdout_patients, args.seed)
    args.out_dir.mkdir(parents=True)
    for row in rows:
        row['clinical_split'] = roles[key(row['subject'])]
        onset = float(row['onset_local_seconds'])
        end = (int(row['raw_n_samples']) - 1) / float(row['native_sfreq'])
        row['wide_context_expected_in_bounds'] = str(onset >= .5 and onset + 1.025 <= end)
    output = args.out_dir / 'clinical_event_split_plan.csv'
    with output.open('w', newline='', encoding='utf-8-sig') as stream:
        writer = csv.DictWriter(stream, fields + ['clinical_split', 'wide_context_expected_in_bounds'])
        writer.writeheader()
        writer.writerows(rows)
    patients = defaultdict(list)
    for row in rows:
        patients[row['subject']].append(row)
    patient_rows = [{'subject': subject, 'clinical_split': entries[0]['clinical_split'],
                     'n_candidate_epochs': len(entries),
                     'n_with_expected_filter_context': sum(truth(row['wide_context_expected_in_bounds'])
                                                           for row in entries)}
                    for subject, entries in sorted(patients.items())]
    with (args.out_dir / 'clinical_patient_split_plan.csv').open('w', newline='', encoding='utf-8-sig') as stream:
        writer = csv.DictWriter(stream, patient_rows[0].keys())
        writer.writeheader()
        writer.writerows(patient_rows)
    summary = {'source_pool': str(args.pool), 'seed': args.seed,
               'patient_counts': dict(Counter(row['clinical_split'] for row in patient_rows)),
               'epoch_counts': dict(Counter(row['clinical_split'] for row in rows)),
               'filter_context_in_bounds_counts': dict(Counter(row['clinical_split'] for row in rows
                                                if truth(row['wide_context_expected_in_bounds']))),
               'split_policy': 'Patient-level split, stratified by candidate count; all visits of a patient stay together.',
               'holdout_limitation': 'Reserved clinical marks are positive-only; do not report BA, specificity, AUROC, or AP from them.',
               'event_plan': str(output)}
    (args.out_dir / 'clinical_training_plan_summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
