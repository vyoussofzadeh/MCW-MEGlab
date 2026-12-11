"""Pool recent BDIP-backed clinical marks and produce onset-QA plots.

Both true annotation FIFs and event FIFs named '-annot.fif' are supported.
Source data are read-only. The output is an indexed, pending-QC clinical
event pool, NOT automatically approved training labels or negative epochs.
"""
from __future__ import annotations

import argparse
import calendar
from collections import Counter, defaultdict
from datetime import date, datetime, timezone
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import warnings

import h5py
import mne
import numpy as np

RUN_RE = re.compile(r'Run0*(\d+)', re.IGNORECASE)
FIT_EVENT_RE = re.compile(r'event[_-]?(\d+)', re.IGNORECASE)
EXCLUDED_LABEL_RE = re.compile(r'^(bad|edge|boundary)', re.IGNORECASE)


def months_before(day, months):
    month_index = day.year * 12 + day.month - 1 - months
    year, zero_month = divmod(month_index, 12)
    month = zero_month + 1
    return date(year, month, min(day.day, calendar.monthrange(year, month)[1]))


def subject_key(value):
    return re.sub(r'[^a-z0-9]', '', str(value).lower())


def run_numbers(value):
    return set(int(x) for x in RUN_RE.findall(str(value)))


def parse_study_date(value):
    if re.fullmatch(r'\d{6}', value):
        return datetime.strptime(value, '%y%m%d').date()
    if re.fullmatch(r'\d{8}', value):
        return datetime.strptime(value, '%Y%m%d').date()
    raise ValueError('Not a study-date folder')


def processing_rank(path):
    name = path.name.lower()
    if name.endswith('_ecgclean_raw-annot.fif'):
        return 0
    if '_ecgclean_ic_raw' in name:
        return 1
    if 'ecgclean' in name:
        return 2
    if '_sss' in name:
        return 3
    return 4


def read_audit_pairs(audit_file, root):
    """Read exact annotation/raw pairs exported by Step0i."""
    fields = {'SubjectId', 'StudyDateToken', 'AnnotationFile', 'RawFile', 'RawFound', 'EligiblePositive'}
    pairs = defaultdict(dict)
    missing = total = 0
    with audit_file.open(newline='', encoding='utf-8-sig') as stream:
        reader = csv.DictReader(stream)
        if not fields.issubset(reader.fieldnames or ()):
            raise ValueError('Audit CSV is missing the Step0 subject, study, or pair fields')
        for number, row in enumerate(reader, start=2):
            if any(row[field] is None for field in fields):
                raise ValueError('Audit row %d has missing fields' % number)
            subject, token = (row[key].strip() for key in ('SubjectId', 'StudyDateToken'))
            annot, raw = (Path(row[key].strip()) for key in ('AnnotationFile', 'RawFile'))
            if (not subject or Path(subject).parts != (subject,) or subject in ('.', '..') or
                    re.match(r'^(donotuse|testvahab)', subject_key(subject))):
                raise ValueError('Audit row %d has an invalid or excluded subject' % number)
            sss = root / subject / token / 'sss'
            try:
                parse_study_date(token)
                annot.relative_to(sss)
                annot.resolve().relative_to(sss.resolve())
                raw.resolve().relative_to(sss.resolve())
                sss.resolve().relative_to(root.resolve())
            except ValueError:
                raise ValueError('Audit row %d is outside its stated clinical study' % number)
            eligible = all(row[field].strip().lower() in ('1', 'true', 'yes')
                           for field in ('RawFound', 'EligiblePositive'))
            if (not eligible or not annot.name.lower().endswith('-annot.fif') or
                    raw != annot.with_name(annot.name[:-len('-annot.fif')] + '.fif')):
                raise ValueError('Audit row %d is not an eligible exact annotation/raw pair' % number)
            study = pairs[(subject, token)]
            if annot not in study:
                study[annot] = raw
                total += 1
                missing += not (annot.is_file() and raw.is_file())
    if not total:
        raise ValueError('Audit CSV contains no eligible annotation/raw pairs')
    return pairs, {'audit_pairs_listed': total, 'audit_pairs_missing_files': missing}


def discover_runs(root, start_date, end_date, spontaneous_only=True, audited_pairs=None):
    """Filter study folders BEFORE recursing into sss; no whole-archive walk."""
    candidates = []
    study_count = 0
    fit_count = 0
    no_bdip = run_filtered = 0
    selected_subjects = {subject for subject, _ in (audited_pairs or ())}
    patient_entries = sorted(os.scandir(root), key=lambda entry: entry.name)
    for patient_index, patient_entry in enumerate(patient_entries):
        if not patient_entry.is_dir() or patient_entry.name.lower().startswith(('test_', 'test ')):
            continue
        patient = Path(patient_entry.path)
        if audited_pairs is not None and patient.name not in selected_subjects:
            continue
        if patient_index and patient_index % 100 == 0:
            print('Discovery: checked %d patient folders; %d recent sss studies.' %
                  (patient_index, study_count), flush=True)
        for study_entry in sorted(os.scandir(patient), key=lambda entry: entry.name):
            try:
                study_date = parse_study_date(study_entry.name)
            except ValueError:
                continue
            study_key = (patient.name, study_entry.name)
            if not study_entry.is_dir():
                continue
            if audited_pairs is None and not start_date <= study_date <= end_date:
                continue
            if audited_pairs is not None and study_key not in audited_pairs:
                continue
            study = Path(study_entry.path)
            sss = study / 'sss'
            if not sss.is_dir():
                continue
            study_count += 1
            fits, annotations = [], []
            exact = None if audited_pairs is None else audited_pairs[study_key]
            if exact is not None:
                annotations = [annot for annot, raw in exact.items() if annot.is_file() and raw.is_file()]
            for folder, _, names in os.walk(sss):
                for name in names:
                    path = Path(folder) / name
                    if path.suffix.lower() in ('.bdip', '.bpid') and path.stat().st_size > 0:
                        fits.append(path)
                    elif exact is None and name.lower().endswith('-annot.fif'):
                        annotations.append(path)
            fit_count += len(fits)
            if not fits:
                no_bdip += len(annotations)
                continue
            for annot in annotations:
                relative = annot.relative_to(sss)
                run_folder = next((part for part in relative.parts[:-1]
                                   if re.match(r'^Run\d+(?:_|$)', part, re.I)), None)
                if run_folder is None or (spontaneous_only and 'spont' not in run_folder.lower()):
                    run_filtered += 1
                    continue
                run_id = next(iter(run_numbers(run_folder)))
                run_dir = sss / run_folder
                relevant_fits = []
                for fit in fits:
                    # Combined fits may mention Run04 while stored under Run02/xfit.
                    # Only eligibility is shared; onset times always come from
                    # this run's OWN annotation/raw pair.
                    filename_runs = run_numbers(fit.name)
                    under_this_run = run_dir in fit.parents
                    if run_id in filename_runs or (not filename_runs and under_this_run):
                        relevant_fits.append(fit)
                if not relevant_fits:
                    no_bdip += 1
                    continue
                raw = (annot.with_name(annot.name[:-len('-annot.fif')] + '.fif')
                       if exact is None else exact[annot])
                fit_codes = sorted({int(code) for fit in relevant_fits
                                    for code in FIT_EVENT_RE.findall(fit.name)})
                row = {
                    'subject': patient.name, 'study_date': study_date.isoformat(),
                    'study_token': study.name, 'run': run_folder, 'run_number': run_id,
                    'annotation_file': str(annot), 'raw_file': str(raw),
                    'raw_found': raw.is_file(),
                    'bdip_files': json.dumps([str(fit) for fit in sorted(relevant_fits)]),
                    'bdip_event_codes': json.dumps(fit_codes),
                    'bdip_in_same_run_directory': any(run_dir in fit.parents for fit in relevant_fits),
                    'processing_rank': processing_rank(annot),
                }
                candidates.append(row)

    groups = defaultdict(list)
    for row in candidates:
        groups[(row['subject'], row['study_date'], row['run_number'])].append(row)
    for rows in groups.values():
        rows.sort(key=lambda x: (not x['raw_found'], x['processing_rank'], x['annotation_file']))
        selected = next((row for row in rows if row['raw_found']), None)
        for row in rows:
            row['selected_pair'] = row is selected
            row['processing_variants_found'] = len(rows)
            row['pair_status'] = ('selected' if row is selected else
                                  'alternate_processing_variant' if row['raw_found'] else 'missing_exact_raw_pair')
    summary = {'recent_sss_studies_scanned': study_count, 'nonempty_bdip_or_bpid_files': fit_count}
    if audited_pairs is not None:
        summary.update(audit_pairs_without_relevant_bdip=no_bdip,
                       audit_pairs_excluded_by_run_filter=run_filtered,
                       audit_pairs_eligible_for_variant_selection=len(candidates))
    return candidates, summary


def utc_seconds(value):
    if isinstance(value, datetime):
        if value.tzinfo is None:
            value = value.replace(tzinfo=timezone.utc)
        return value.timestamp()
    if isinstance(value, (tuple, list, np.ndarray)) and len(value) == 2:
        return float(value[0]) + float(value[1]) * 1e-6
    return float(value)


def annotation_relative_onsets(raw, annotations, none_origin='reject'):
    """Return local seconds plus a status; never guess an ambiguous origin."""
    stored = np.asarray(annotations.onset, dtype=float)
    if annotations.orig_time is not None:
        if raw.info['meas_date'] is None:
            return np.full(stored.shape, np.nan), 'missing_raw_measurement_date'
        offset = utc_seconds(annotations.orig_time) - utc_seconds(raw.info['meas_date'])
        local = stored + offset - raw.first_samp / raw.info['sfreq']
        # Independent MNE clock conversion must agree to half a sample.
        mne_local = raw.time_as_index(stored, use_rounding=True,
                                      origin=annotations.orig_time)
        assert np.all(np.abs(mne_local / raw.info['sfreq'] - local) <=
                      0.5001 / raw.info['sfreq']), 'MNE/explicit timing conversion disagree'
        return local, 'absolute_annotation_origin_verified'
    if raw.first_samp == 0:
        return stored.copy(), 'relative_origin_zero_first_sample'
    if none_origin == 'local':
        return stored.copy(), 'relative_origin_explicit_local_override'
    if none_origin == 'sample-clock':
        return stored - raw.first_samp / raw.info['sfreq'], 'relative_origin_explicit_sample_clock_override'
    return np.full(stored.shape, np.nan), 'ambiguous_missing_annotation_origin'


def read_marked_events(raw, mark_file, none_origin='reject'):
    """Inspect actual file contents; a '-annot.fif' suffix is not sufficient."""
    try:
        event_array = mne.read_events(mark_file, verbose='ERROR')
    except Exception as event_error:
        event_array = None
    else:
        if event_array.ndim != 2 or event_array.shape[1] != 3:
            raise ValueError('Unexpected event FIF shape')
    if event_array is not None:
        result = []
        for ordinal, event in enumerate(event_array):
            sample, previous, code = map(int, event)
            result.append({'mark_index': ordinal + 1,
                           'source_format': 'event_fif',
                           'description': str(code), 'event_code': code,
                           'previous_event_value': previous,
                           'stored_onset_seconds': sample / raw.info['sfreq'],
                           'original_event_sample': sample, 'duration_seconds': 0.0,
                           'annotation_origin': '',
                           'onset_local_seconds': (sample - raw.first_samp) / raw.info['sfreq'],
                           'timing_status': 'event_absolute_samples_minus_first_samp'})
        return result

    annotations = mne.read_annotations(mark_file)
    local, status = annotation_relative_onsets(raw, annotations, none_origin)
    result = []
    for ordinal, (stored, duration, desc, onset) in enumerate(zip(
            annotations.onset, annotations.duration, annotations.description, local)):
        result.append({'mark_index': ordinal + 1, 'source_format': 'annotation_fif',
                       'description': str(desc),
                       'event_code': int(desc) if re.fullmatch(r'\d+', str(desc)) else '',
                       'previous_event_value': '', 'stored_onset_seconds': float(stored),
                       'original_event_sample': '', 'duration_seconds': float(duration),
                       'annotation_origin': str(annotations.orig_time or ''),
                       'onset_local_seconds': float(onset), 'timing_status': status})
    return result


def read_matlab_strings(f, name):
    node = f[name]
    refs = node[()].ravel(order='F')
    result = []
    for ref in refs:
        units = np.asarray(f[ref], dtype='<u2').ravel(order='F')
        result.append(units.tobytes().decode('utf-16le').rstrip('\0'))
    return result


def cohort_roles(dataset_file):
    if dataset_file is None:
        return {}, False
    with h5py.File(dataset_file, 'r') as f:
        roles = {}
        for split in ('train', 'val', 'test'):
            for name in read_matlab_strings(f, 'subject_id_' + split):
                key = subject_key(name)
                if key in roles and roles[key] != split:
                    raise ValueError('Existing dataset has a subject in multiple splits')
                roles[key] = split
    return roles, True


def classify_mark(mark, fit_codes, explicit_descriptions):
    desc = mark['description'].strip()
    if EXCLUDED_LABEL_RE.match(desc) or mark['event_code'] == 0:
        return False, 'excluded_bad_boundary_or_zero_code'
    if desc.casefold() in {value.casefold() for value in explicit_descriptions}:
        return True, 'explicit_description_allowlist'
    if mark['event_code'] != '' and mark['event_code'] in fit_codes:
        return True, 'mark_code_matches_bdip_event_code_pending_visual_qc'
    if re.search(r'\b(spike|ied|epileptiform)\b', desc, re.I):
        return True, 'spike_description_pending_visual_qc'
    return False, 'description_requires_confirmation'


def write_csv(path, rows, fallback_fields):
    fields = list(dict.fromkeys(key for row in rows for key in row)) or list(fallback_fields)
    with path.open('w', newline='', encoding='utf-8-sig') as stream:
        writer = csv.DictWriter(stream, fields, extrasaction='raise')
        writer.writeheader()
        writer.writerows(rows)


def audit_pairs(pairs, roles, roles_known, explicit_descriptions=(), none_origin='reject'):
    marks, errors, timings = [], [], []
    selected = [row for row in pairs if row['selected_pair']]
    for index, pair in enumerate(selected):
        print('Reading headers/marks %d/%d: %s | %s | %s' %
              (index + 1, len(selected), pair['subject'], pair['study_token'], pair['run']), flush=True)
        raw = None
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                raw = mne.io.read_raw_fif(pair['raw_file'], preload=False, verbose='ERROR')
                source_marks = read_marked_events(raw, pair['annotation_file'], none_origin)
            sfreq = float(raw.info['sfreq'])
            first_time = raw.first_samp / sfreq
            last_time = (raw.n_times - 1) / sfreq
            role = roles.get(subject_key(pair['subject']), 'new_patient' if roles_known else 'unknown')
            fit_codes = set(json.loads(pair['bdip_event_codes']))
            seen = set()
            run_marks = []
            for mark in source_marks:
                onset = mark['onset_local_seconds']
                timing_ok = bool(np.isfinite(onset) and 0 <= onset <= last_time)
                sample_local = int(np.rint(onset * sfreq)) if timing_ok else ''
                if sample_local != '' and sample_local >= raw.n_times:
                    timing_ok = False
                sample_absolute = sample_local + raw.first_samp if timing_ok else ''
                selected_mark, selection_reason = classify_mark(mark, fit_codes, explicit_descriptions)
                # Different report codes can label the same physical event.
                # Unconfirmed/nonspike marks must not suppress a valid spike.
                key = sample_local if timing_ok and selected_mark else None
                duplicate = key is not None and key in seen
                if key is not None:
                    seen.add(key)
                onset_id = '%s|%s|%s|%s|%s' % (pair['subject'], pair['study_token'],
                                               pair['run_number'], sample_local, mark['mark_index'])
                uid = hashlib.sha256(onset_id.encode()).hexdigest()[:16]
                row = dict(pair)
                row.update(mark)
                row.update({'event_uid': uid, 'native_sfreq': sfreq,
                            'raw_first_sample': int(raw.first_samp),
                            'raw_first_time_seconds': first_time,
                            'raw_n_samples': int(raw.n_times),
                            'raw_measurement_date': str(raw.info['meas_date'] or ''),
                            'sample_local_zero_based': sample_local if timing_ok else '',
                            'sample_local_matlab_one_based': sample_local + 1 if timing_ok else '',
                            'sample_absolute': sample_absolute,
                            'onset_in_recording': timing_ok,
                            'epoch_m250_p500_in_bounds': bool(timing_ok and onset >= .25 and onset + .5 <= last_time),
                            'sample_quantization_error_ms': 1000 * (sample_local / sfreq - onset) if timing_ok else '',
                            'selected_clinical_spike_candidate': selected_mark,
                            'selection_reason': selection_reason,
                            'duplicate_mark': duplicate,
                            'existing_cohort_role': role,
                            'excluded_from_training_by_patient_overlap': role in ('val', 'test'),
                            'candidate_for_training_after_qc': bool(selected_mark and timing_ok and
                                onset >= .25 and onset + .5 <= last_time and not duplicate and
                                roles_known and role not in ('val', 'test')),
                            'training_approved': False,
                            'qc_status': 'pending_visual_onset_and_label_review'})
                marks.append(row)
                run_marks.append(row)
            pair['actual_mark_file_format'] = source_marks[0]['source_format'] if source_marks else 'empty'
            pair['n_marks'] = len(run_marks)
            pair['n_selected_spike_candidates'] = sum(row['selected_clinical_spike_candidate'] and
                                                      row['onset_in_recording'] and not row['duplicate_mark']
                                                      for row in run_marks)
            pair['existing_cohort_role'] = role
            pair['read_status'] = 'ok'
            timings.append({'subject': pair['subject'], 'study_date': pair['study_date'],
                            'run': pair['run'], 'raw_file': pair['raw_file'],
                            'annotation_file': pair['annotation_file'],
                            'source_format': pair['actual_mark_file_format'],
                            'native_sfreq': sfreq, 'first_samp': int(raw.first_samp),
                            'first_time_seconds': first_time, 'n_marks': len(run_marks),
                            'n_invalid_or_ambiguous_onsets': sum(not row['onset_in_recording'] for row in run_marks),
                            'timing_statuses': '|'.join(sorted({row['timing_status'] for row in run_marks})),
                            'warnings': ' | '.join(str(item.message) for item in caught)})
        except Exception as error:
            pair['read_status'] = 'error'
            pair['error'] = str(error)
            errors.append({'raw_file': pair['raw_file'], 'annotation_file': pair['annotation_file'],
                           'error_type': type(error).__name__, 'message': str(error)})
        finally:
            if raw is not None:
                raw.close()
    return marks, timings, errors


def plot_one_onset(row, output_file):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from scipy.signal import butter, sosfiltfilt

    raw = mne.io.read_raw_fif(row['raw_file'], preload=False, verbose='ERROR')
    try:
        picks = mne.pick_types(raw.info, meg='mag', eeg=False, exclude=[])
        if len(picks) == 0:
            picks = mne.pick_types(raw.info, meg=True, eeg=False, exclude=[])
        if len(picks) == 0:
            raise ValueError('No MEG channels available for QA plot')
        sfreq = float(raw.info['sfreq'])
        onset = float(row['onset_local_seconds'])
        centers = [(onset, 'Corrected: recording-relative onset')]
        # Display the common erroneous interpretation alongside the correct one.
        naive = float(row['stored_onset_seconds'])
        if abs(naive - onset) > 1 / sfreq and 1 <= naive < (raw.n_times - 1) / sfreq - 1:
            centers.append((naive, 'Comparison: stored time used without origin correction'))
        fig, axes = plt.subplots(2, len(centers), figsize=(8 * len(centers), 7),
                                 squeeze=False, gridspec_kw={'height_ratios': [3, 1]})
        for column, (center, title) in enumerate(centers):
            start = max(0, int(np.floor((center - 2) * sfreq)))
            stop = min(raw.n_times, int(np.ceil((center + 2) * sfreq)) + 1)
            values = raw.get_data(picks=picks, start=start, stop=stop)
            times = np.arange(start, stop) / sfreq - center
            sos = butter(4, [5, 50], btype='bandpass', fs=sfreq, output='sos')
            filtered = sosfiltfilt(sos, values, axis=1)
            show = np.abs(times) <= 1
            near = np.abs(times) <= .15
            score = np.max(np.abs(filtered[:, near]), axis=1)
            strongest = np.argsort(score)[-10:][::-1]
            scale = np.percentile(np.max(np.abs(filtered[:, show]), axis=1), 75)
            scale = max(scale, np.finfo(float).tiny)
            for offset, channel in enumerate(strongest):
                axes[0, column].plot(times[show], filtered[channel, show] / scale + offset * 2.2,
                                     color='#245b91', linewidth=.7)
            axes[0, column].set_yticks(np.arange(len(strongest)) * 2.2)
            axes[0, column].set_yticklabels([raw.ch_names[picks[i]] for i in strongest], fontsize=8)
            axes[0, column].set_title(title, fontsize=10)
            axes[0, column].set_ylabel('Strongest magnetometers, common display scale')
            rms = np.sqrt(np.mean(filtered ** 2, axis=0)) * 1e15
            axes[1, column].plot(times[show], rms[show], color='#222222', linewidth=1)
            axes[1, column].set_ylabel('Mag RMS (fT)')
            axes[1, column].set_xlabel('Seconds relative to proposed onset')
            for axis in axes[:, column]:
                axis.axvline(0, color='#c53932', linewidth=1.2, label='Imported onset')
                axis.axvspan(-.25, .5, color='#dce7f2', alpha=.4, zorder=-1)
                axis.set_xlim(-1, 1)
                axis.grid(alpha=.15)
        fig.suptitle('%s | %s | %s | mark %s / label %s\n'
                     'stored %.6f s -> local %.6f s; first_samp=%d, Fs=%.1f Hz; no peak snapping' %
                     (row['subject'], row['study_token'], row['run'], row['mark_index'],
                      row['description'], row['stored_onset_seconds'], onset,
                      row['raw_first_sample'], sfreq), fontsize=11)
        fig.tight_layout(rect=(0, 0, 1, .91))
        fig.savefig(output_file, dpi=150, bbox_inches='tight')
        plt.close(fig)
    finally:
        raw.close()


def make_qc_examples(marks, out_dir, preferred_subject, max_runs=3, per_run=2):
    groups = defaultdict(list)
    for row in marks:
        if row['selected_clinical_spike_candidate'] and row['epoch_m250_p500_in_bounds'] and not row['duplicate_mark']:
            groups[row['raw_file']].append(row)
    ordered = sorted(groups, key=lambda path: (
        subject_key(groups[path][0]['subject']) != subject_key(preferred_subject),
        groups[path][0]['raw_first_sample'] == 0, path))
    chosen, used_subjects = [], set()
    # Spread checks across subjects, instead of inspecting only one patient.
    for path in ordered:
        sid = groups[path][0]['subject']
        if sid not in used_subjects:
            chosen.append(path)
            used_subjects.add(sid)
        if len(chosen) >= max_runs:
            break
    qc_rows = []
    for path in chosen:
        rows = sorted(groups[path], key=lambda row: row['onset_local_seconds'])
        indices = np.unique(np.rint(np.linspace(0, len(rows) - 1, min(per_run, len(rows)))).astype(int))
        for idx in indices:
            row = rows[idx]
            output = out_dir / ('QC_%02d_%s.png' % (len(qc_rows) + 1, row['event_uid']))
            try:
                plot_one_onset(row, output)
                status = 'plotted_pending_visual_review'
                message = ''
            except Exception as error:
                status = 'plot_error'
                message = str(error)
            qc_rows.append({'event_uid': row['event_uid'], 'subject': row['subject'],
                            'study_date': row['study_date'], 'run': row['run'],
                            'description': row['description'],
                            'onset_local_seconds': row['onset_local_seconds'],
                            'stored_onset_seconds': row['stored_onset_seconds'],
                            'raw_first_sample': row['raw_first_sample'],
                            'plot_file': str(output) if status.startswith('plotted') else '',
                            'raw_file': row['raw_file'], 'annotation_file': row['annotation_file'],
                            'timing_alignment_reviewed': '', 'label_reviewed': '',
                            'reviewer': '', 'review_notes': '', 'status': status, 'error': message})
    return qc_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--audit-file', type=Path, help='Pool exact pairs from a Step0i CSV')
    parser.add_argument('--start-date', type=date.fromisoformat)
    parser.add_argument('--end-date', type=date.fromisoformat, default=date.today())
    parser.add_argument('--months', type=int, default=3)
    parser.add_argument('--manoj-dataset', type=Path)
    parser.add_argument('--spike-description', action='append', default=[])
    parser.add_argument('--none-origin', choices=('reject', 'local', 'sample-clock'), default='reject')
    parser.add_argument('--include-nonspontaneous', action='store_true')
    parser.add_argument('--qa-subject', default='magolan_thomas')
    parser.add_argument('--qa-runs', type=int, default=3)
    parser.add_argument('--qa-per-run', type=int, default=2)
    args = parser.parse_args()
    start = args.start_date or months_before(args.end_date, args.months)
    if not args.root.is_dir() or (args.audit_file is None and start > args.end_date):
        parser.error('Invalid date window or clinical root')
    if args.out.exists():
        parser.error('Output folder already exists; choose a fresh output folder')
    audited_pairs, audit_summary = None, {}
    if args.audit_file is None:
        print('Clinical BDIP-backed marked-event pool: %s through %s' % (start, args.end_date), flush=True)
    else:
        args.root = args.root.absolute()
        try:
            audited_pairs, audit_summary = read_audit_pairs(args.audit_file, args.root)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        print('Clinical BDIP-backed marked-event pool from %d exact audit pairs.'
              % audit_summary['audit_pairs_listed'], flush=True)
    args.out.mkdir(parents=True)
    mne.set_log_level('ERROR')
    pairs, discovery_summary = discover_runs(args.root, start, args.end_date,
                                            spontaneous_only=not args.include_nonspontaneous,
                                            audited_pairs=audited_pairs)
    print('Found %d candidate annotation/raw pairs; %d selected runs.' %
          (len(pairs), sum(row['selected_pair'] for row in pairs)), flush=True)
    roles, roles_known = cohort_roles(args.manoj_dataset)
    marks, timings, errors = audit_pairs(pairs, roles, roles_known,
                                         args.spike_description, args.none_origin)
    pooled = [row for row in marks if row['selected_clinical_spike_candidate'] and
              row['onset_in_recording'] and not row['duplicate_mark']]
    counts = Counter((row['source_format'], row['description'], row['selection_reason']) for row in marks)
    description_rows = [{'source_format': key[0], 'description': key[1],
                         'selection_reason': key[2], 'count': count}
                        for key, count in sorted(counts.items())]
    write_csv(args.out / 'clinical_run_pairs.csv', pairs, ['subject', 'raw_file', 'annotation_file'])
    write_csv(args.out / 'all_clinical_marks.csv', marks, ['event_uid', 'onset_local_seconds'])
    write_csv(args.out / 'pooled_clinical_spike_candidates_PENDING_QC.csv', pooled,
              ['event_uid', 'onset_local_seconds', 'training_approved'])
    write_csv(args.out / 'annotation_description_counts.csv', description_rows,
              ['source_format', 'description', 'selection_reason', 'count'])
    write_csv(args.out / 'timing_audit.csv', timings, ['raw_file', 'first_samp', 'timing_statuses'])
    write_csv(args.out / 'read_errors.csv', errors, ['raw_file', 'error_type', 'message'])
    qc_dir = args.out / 'onset_QA'
    qc_dir.mkdir()
    qc_rows = make_qc_examples(marks, qc_dir, args.qa_subject, args.qa_runs, args.qa_per_run)
    write_csv(args.out / 'onset_QA_review_queue.csv', qc_rows, ['event_uid', 'plot_file', 'timing_alignment_reviewed'])
    summary = dict(discovery_summary, **audit_summary)
    summary.update({'audit_file': str(args.audit_file) if args.audit_file is not None else None,
                    'start_date_inclusive': start.isoformat() if audited_pairs is None else None,
                    'end_date_inclusive': args.end_date.isoformat() if audited_pairs is None else None,
                    'clinical_root': str(args.root), 'output_folder': str(args.out),
                    'selected_runs': sum(row['selected_pair'] for row in pairs),
                    'successfully_read_runs': sum(row.get('read_status') == 'ok' for row in pairs),
                    'all_marks': len(marks), 'pooled_spike_candidates_pending_qc': len(pooled),
                    'unique_subjects_with_pooled_candidates': len({row['subject'] for row in pooled}),
                    'timing_invalid_or_ambiguous_marks': sum(not row['onset_in_recording'] for row in marks),
                    'candidate_marks_from_existing_validation_or_test_patients': sum(
                        row['excluded_from_training_by_patient_overlap'] for row in pooled),
                    'candidate_training_marks_after_future_qc': sum(row['candidate_for_training_after_qc'] for row in pooled),
                    'qa_figures': sum(row['status'].startswith('plotted') for row in qc_rows),
                    'read_errors': len(errors), 'mne_version': mne.__version__,
                    'source_data_modified': False, 'training_started': False,
                    'note': 'Pending visual onset/label QC. Unmarked data are not negative labels. No waveform epoch training dataset has been built.'})
    with (args.out / 'pool_summary.json').open('w', encoding='utf-8') as stream:
        json.dump(summary, stream, indent=2)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == '__main__':
    main()
