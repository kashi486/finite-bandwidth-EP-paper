#!/usr/bin/env bash
# review-and-update.sh — run paper-review.sh, then merge the final branch into the
# current branch and rebuild the PDF.
#
# Usage (inside tmux, from the repo root):
#   scripts/review-and-update.sh [-d DIRECTION.md] [TEX_FILE]
# Default TEX_FILE: 循环/iteration 9/source/paper.tex
#
# Stops without merging if the review run fails or the merge conflicts.

set -euo pipefail
export PATH="/opt/homebrew/bin:/Library/TeX/texbin:$PATH"

DIR_ARGS=()
if [ "${1:-}" = "-d" ]; then DIR_ARGS=(-d "$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"); shift 2; fi
FILE="${1:-循环/iteration 9/source/paper.tex}"
REPO=$(git rev-parse --show-toplevel)
cd "$REPO"
RUN=$(date +%m%d-%H%M)
mkdir -p reviews

echo "== Review run ${RUN} on ${FILE} =="
# --resume with a fresh id behaves like a new run but fixes the id in advance.
PR_CLAUDE="${PR_CLAUDE:-claude-auto}" PR_CODEX="${PR_CODEX:-codex-auto}" PR_AGY="${PR_AGY:-agy-auto}" \
  scripts/paper-review.sh --resume "${RUN}" -f "${FILE}" ${DIR_ARGS[@]+"${DIR_ARGS[@]}"} 2>&1 | tee -a "reviews/pipeline-${RUN}.log"

FINAL="clarity-agy-${RUN}"
git rev-parse --verify -q "${FINAL}" >/dev/null || { echo "Final branch ${FINAL} not found; not merging."; exit 1; }

echo "== Merging ${FINAL} into $(git branch --show-current) =="
if ! git merge --no-edit -m "Merge branch '${FINAL}'" "${FINAL}"; then
  git merge --abort || true
  echo "Merge conflicted and was aborted. Review and merge ${FINAL} by hand."
  exit 1
fi

echo "== Building PDF =="
SRC_DIR=$(dirname "${FILE}")
TEX=$(basename "${FILE}")
( cd "${SRC_DIR}" && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build "${TEX}" >"build-${RUN}.out" 2>&1 ) \
  && echo "PDF: ${SRC_DIR}/build/${TEX%.tex}.pdf" \
  || { echo "LaTeX build failed; see ${SRC_DIR}/build-${RUN}.out"; exit 1; }
rm -f "${SRC_DIR}/build-${RUN}.out"
grep -E 'Output written' "${SRC_DIR}/build/${TEX%.tex}.log" || true

echo "== Done. Notes: reviews/${RUN}/  Cleanup: scripts/paper-review.sh --cleanup ${RUN} =="
