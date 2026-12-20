#!/usr/bin/env bash
# Apply the QE 8 / dm-qe port overlay to a dm_qe checkout.
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "usage: $0 /path/to/dm_qe" >&2
  exit 2
fi

QE_DIR=$1
FORK_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
OVERLAY="$FORK_DIR/src/qe8-overlay"

if [[ ! -d "$QE_DIR/PHonon/PH" ]]; then
  echo "error: $QE_DIR does not look like a QE tree" >&2
  exit 1
fi

cp -v "$OVERLAY/PHonon/PH/epic.f90" \
      "$OVERLAY/PHonon/PH/frohlich.f90" \
      "$OVERLAY/PHonon/PH/tau.epic.f90" \
      "$QE_DIR/PHonon/PH/"

apply_patch() {
  local patch_file=$1
  if patch -R --dry-run --silent -p1 -d "$QE_DIR" < "$patch_file" >/dev/null 2>&1; then
    echo "already applied: $(basename "$patch_file")"
  elif patch --dry-run --silent -p1 -d "$QE_DIR" < "$patch_file" >/dev/null 2>&1; then
    patch -p1 -d "$QE_DIR" < "$patch_file"
  else
    echo "error: cannot apply $patch_file to $QE_DIR" >&2
    echo "       resolve the context mismatch manually" >&2
    exit 1
  fi
}

apply_patch "$OVERLAY/PHonon/PH/Makefile.patch"
apply_patch "$OVERLAY/PHonon/PH/phq_readin.patch"
apply_patch "$OVERLAY/install/makedeps.patch"

echo "overlay applied to $QE_DIR"
echo "next: make -C \"$QE_DIR/PHonon/PH\" epic.x tau.epic.x frohlich.x ph.x"
