#!/usr/bin/env bash
set -euo pipefail

# Keep this wrapper beside movemegOngoing_ecg_megnet_light_x03.sh.
# No Conda activation is needed; the pipeline uses its shared MEGnet Python.
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
pipeline="${MEGNET_PIPELINE_SCRIPT:-$script_dir/movemegOngoing_ecg_megnet_light_x03.sh}"
data_root="${MEGNET_DATA_ROOT:-/MEG_data/epilepsy}"

usage() {
  printf 'Usage: bash %s\n' "$(basename -- "$0")"
  cat <<'HELP'

Choose a mode from the menu:
  1  MEGnet only on ECG-cleaned spontaneous, PN and DFNM recordings.
  2  Full pipeline: copy data, MATLAB cleanup, then MEGnet.
  3  MEGnet only on one selected raw FIF (including raw samples or PN).

For option 1, enter a full folder path or a subject folder under
/MEG_data/epilepsy, for example: test_Vahab/260208
The search includes subfolders. Cleaned FIF, summary and log are kept
beside each input FIF. Existing results are protected from overwriting.
Option 1 requires ecgClean plus spont, _PN_ or _DFNM_ in filenames.
For option 3, select one primary file ending raw.fif. Its name does
not need spont or ecgClean. This mode runs MEGnet without MATLAB cleanup.

Optional settings:
  MEGNET_DATA_ROOT        Parent folder for relative subject paths.
  MEGNET_PIPELINE_SCRIPT  Full path to the pipeline script.
HELP
}

if [[ $# -gt 0 ]]; then
  case "$1" in
    -h|--help) usage; exit 0 ;;
    *) usage >&2; exit 2 ;;
  esac
fi

if [[ ! -f "$pipeline" || ! -r "$pipeline" ]]; then
  printf 'ERROR: Cannot read pipeline script: %s\n' "$pipeline" >&2
  printf 'Place both scripts in the same folder.\n' >&2
  exit 1
fi

while true; do
  printf '\nPX03 preprocessing\n'
  printf '  1) MEGnet only on ECG-cleaned Spont / PN / DFNM recordings\n'
  printf '  2) Full pipeline: copy + MATLAB cleanup + MEGnet\n'
  printf '  3) MEGnet only on one selected raw FIF (sample / PN)\n'
  printf '  q) Exit\n\n'
  if ! read -r -p 'Choose 1, 2, 3 or q: ' choice; then
    printf '\n'
    exit 0
  fi
  case "$choice" in
    1)
      printf '\nEnter a full folder path, or a folder under %s.\n' "$data_root"
      printf 'Example: test_Vahab/260208\n'
      printf 'Leave blank to return to the menu.\n'
      while true; do
        if ! read -e -r -p 'Existing data folder: ' folder; then
          printf '\n'
          exit 0
        fi
        [[ -z "$folder" ]] && break
        case "$folder" in
          /*) input_folder="$folder" ;;
          '~') input_folder="$HOME" ;;
          '~/'*) input_folder="$HOME/${folder:2}" ;;
          .|..|./*|../*) input_folder="$folder" ;;
          *) input_folder="$data_root/$folder" ;;
        esac
        if [[ ! -d "$input_folder" ]]; then
          printf 'Folder not found: %s\n' "$input_folder" >&2
          continue
        fi
        if ! input_folder="$(cd -- "$input_folder" && pwd -P)"; then
          printf 'Cannot access that folder. Please try another path.\n' >&2
          continue
        fi
        printf '\nStarting MEGnet only in: %s\n' "$input_folder"
        exec bash "$pipeline" --megnet-only "$input_folder"
      done
      ;;
    2)
      printf '\nStarting the full pipeline. Follow its input/output prompts.\n'
      exec bash "$pipeline"
      ;;
    3)
      if [[ "$(< "$pipeline")" != *'# MEGNET_SINGLE_FILE_MODE=1'* ]]; then
        printf 'ERROR: This pipeline version does not support single-file mode.\n' >&2
        printf 'Replace the pipeline with the updated file: %s\n' "$pipeline" >&2
        exit 1
      fi
      printf '\nEnter one primary FIF path ending raw.fif.\n'
      printf 'Relative paths are resolved under %s.\n' "$data_root"
      printf 'The filename does not need spont or ecgClean.\n'
      printf 'Leave blank to return to the menu.\n'
      while true; do
        if ! read -e -r -p 'Input FIF file: ' fif; then
          printf '\n'
          exit 0
        fi
        [[ -z "$fif" ]] && break
        case "$fif" in
          /*) input_file="$fif" ;;
          '~') input_file="$HOME" ;;
          '~/'*) input_file="$HOME/${fif:2}" ;;
          .|..|./*|../*) input_file="$fif" ;;
          *) input_file="$data_root/$fif" ;;
        esac
        if [[ ! -f "$input_file" ]]; then
          printf 'File not found: %s\n' "$input_file" >&2
          continue
        fi
        input_file="$(cd -- "$(dirname -- "$input_file")" && printf '%s/%s' "$(pwd -P)" "$(basename -- "$input_file")")"
        printf '\nStarting MEGnet only on: %s\n' "$input_file"
        exec bash "$pipeline" --megnet-file "$input_file"
      done
      ;;
    q|Q) exit 0 ;;
    *) printf 'Please enter 1, 2, 3 or q.\n' >&2 ;;
  esac
done
