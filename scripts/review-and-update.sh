#!/usr/bin/env bash
# review-and-update.sh — run paper-review.sh, then merge the final branch into the
# current branch and rebuild the PDF.
#
# Usage (inside tmux, from the repo root):
#   scripts/review-and-update.sh [-d DIRECTION.md] [--editor] [--related FILE ...]
#                                [--consistency] [--decided FILE]
#                                [--final] [--no-merge] [TEX_FILE]
#   --editor / --related  passed to paper-review.sh (independent editor step)
#   --consistency         passed to paper-review.sh (cross-manuscript consistency check)
#   --decided FILE        passed to paper-review.sh (default there: decisions.md)
#   --final               also run the clarity rewrite (use on the last round only)
#   --no-merge            stop after the review run; merge and build by hand. Use this
#                         when several runs go in parallel, so they do not merge at once.
#   --keep                keep the run's worktrees and windows after a successful merge
#                         (by default they are removed; branches are always kept)
# Default TEX_FILE: optical/source/paper.tex
#
# Stops without merging if the review run fails or the merge conflicts.

set -euo pipefail
export PATH="/opt/homebrew/bin:/Library/TeX/texbin:$PATH"

DIR_ARGS=()
FINAL_ROUND=0
NO_MERGE=0
KEEP=0
while [ $# -gt 0 ]; do
  case "$1" in
    -d) DIR_ARGS+=(-d "$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"); shift 2 ;;
    --editor) DIR_ARGS+=(--editor); shift ;;
    --related) DIR_ARGS+=(--related "$2"); shift 2 ;;
    --final) DIR_ARGS+=(--final); FINAL_ROUND=1; shift ;;
    --consistency) DIR_ARGS+=(--consistency); shift ;;
    --decided) DIR_ARGS+=(--decided "$2"); shift 2 ;;
    --no-merge) NO_MERGE=1; shift ;;
    --keep) KEEP=1; shift ;;
    *) break ;;
  esac
done
FILE="${1:-optical/source/paper.tex}"
REPO=$(git rev-parse --show-toplevel)
cd "$REPO"
RUN=$(date +%m%d-%H%M)
mkdir -p reviews

echo "== Review run ${RUN} on ${FILE} =="
# --resume with a fresh id behaves like a new run but fixes the id in advance.
PR_CLAUDE="${PR_CLAUDE:-claude-auto}" PR_CODEX="${PR_CODEX:-codex-auto}" PR_AGY="${PR_AGY:-agy-auto}" \
  scripts/paper-review.sh --resume "${RUN}" -f "${FILE}" ${DIR_ARGS[@]+"${DIR_ARGS[@]}"} 2>&1 | tee -a "reviews/pipeline-${RUN}.log"

if [ "$FINAL_ROUND" = 1 ]; then FINAL="clarity-agy-${RUN}"; else FINAL="fix-${RUN}"; fi
git rev-parse --verify -q "${FINAL}" >/dev/null || { echo "Final branch ${FINAL} not found; not merging."; exit 1; }

if [ "$NO_MERGE" = 1 ]; then
  SRC_DIR=$(dirname "${FILE}")
  echo "== Not merging (--no-merge). When ready, merge and build one run at a time: =="
  echo "  git merge ${FINAL}"
  echo "  (cd \"${SRC_DIR}\" && latexmk -pdf -interaction=nonstopmode -outdir=build $(basename "${FILE}"))"
  echo "== Notes: reviews/${RUN}/  Cleanup: scripts/paper-review.sh --cleanup ${RUN} =="
  exit 0
fi

echo "== Merging ${FINAL} into $(git branch --show-current) =="
if ! git merge --no-edit -m "Merge branch '${FINAL}'" "${FINAL}"; then
  git merge --abort || true
  echo "Merge conflicted and was aborted. Review and merge ${FINAL} by hand."
  exit 1
fi

if [ "$KEEP" = 1 ]; then
  echo "== Keeping worktrees (--keep). Remove later: scripts/paper-review.sh --cleanup ${RUN} =="
else
  echo "== Removing the run's worktrees and windows (branches are kept) =="
  scripts/paper-review.sh --cleanup "${RUN}" || echo "Cleanup failed; run it by hand: scripts/paper-review.sh --cleanup ${RUN}"
fi

echo "== Building PDF =="
SRC_DIR=$(dirname "${FILE}")
TEX=$(basename "${FILE}")
( cd "${SRC_DIR}" && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build "${TEX}" >"build-${RUN}.out" 2>&1 ) \
  && echo "PDF: ${SRC_DIR}/build/${TEX%.tex}.pdf" \
  || { echo "LaTeX build failed; see ${SRC_DIR}/build-${RUN}.out"; exit 1; }
rm -f "${SRC_DIR}/build-${RUN}.out"
grep -E 'Output written' "${SRC_DIR}/build/${TEX%.tex}.log" || true

echo "== Done. Notes: reviews/${RUN}/ =="
