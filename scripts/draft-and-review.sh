#!/usr/bin/env bash
# draft-and-review.sh — have an agent write a first draft from a brief, merge it,
# then run review-and-update.sh on the new paper.
#
# Usage (inside tmux, from the repo root):
#   scripts/draft-and-review.sh BRIEF.md TARGET.tex [AGENT]
# Example:
#   scripts/draft-and-review.sh microwave/BRIEF.md microwave/source/paper.tex
#
# AGENT defaults to codex-auto (a named agent in ~/.config/workmux/config.yaml).
# The brief must tell the agent to create _reviews/draft.done when finished.

set -euo pipefail
export PATH="/opt/homebrew/bin:/Library/TeX/texbin:$PATH"

BRIEF="${1:?brief file}"
TARGET="${2:?target .tex path}"
AGENT="${3:-codex-auto}"
TIMEOUT="${DRAFT_TIMEOUT:-21600}"   # 6 h

REPO=$(git rev-parse --show-toplevel)
cd "$REPO"
[ -n "${TMUX:-}" ] || { echo "Run this inside tmux."; exit 1; }
[ -f "$BRIEF" ] || { echo "Brief not found: $BRIEF"; exit 1; }
git ls-files --error-unmatch "$BRIEF" >/dev/null 2>&1 || { echo "Commit $BRIEF first (agents only see committed files)."; exit 1; }

NAME="draft-$(date +%m%d-%H%M)"
log() { printf '\033[1;36m[%s]\033[0m %s\n' "$(date +%H:%M:%S)" "$*"; }

log "Starting $AGENT in worktree $NAME"
workmux add "$NAME" -a "$AGENT" --base "$(git branch --show-current)" -b -P "$BRIEF"
WT=$(workmux path "$NAME")
mkdir -p "$WT/_reviews"

start=$(date +%s); last=0
while [ ! -f "$WT/_reviews/draft.done" ]; do
  sleep 15
  now=$(date +%s)
  [ $((now - start)) -lt "$TIMEOUT" ] || { echo "Draft timed out. Check window wm-$NAME."; exit 1; }
  if [ $((now - last)) -ge 300 ]; then
    st=$(workmux status --json "$NAME" 2>/dev/null | jq -r '.agents[0].status // "-"' 2>/dev/null || echo -)
    log "  drafting ($(( (now - start) / 60 )) min, status: $st)"
    [ "$st" = waiting ] && log "  agent is waiting for input — switch to window wm-$NAME"
    last=$now
  fi
done
sleep 20
log "Draft finished."

[ -f "$WT/$TARGET" ] || { echo "Draft marker exists but $TARGET is missing. Check wm-$NAME."; exit 1; }
cp "$WT/_reviews/draft-notes.md" "$REPO/reviews/${NAME}-notes.md" 2>/dev/null || true
git -C "$WT" add -A
git -C "$WT" commit -q -m "First draft: $TARGET ($NAME)"
log "Committed draft on branch $NAME"

git merge --no-edit "$NAME" || { git merge --abort || true; echo "Merge of $NAME conflicted; merge by hand."; exit 1; }
log "Merged $NAME into $(git branch --show-current)"

SRC_DIR=$(dirname "$TARGET")
( cd "$SRC_DIR" && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build "$(basename "$TARGET")" >/dev/null 2>&1 ) \
  && log "Draft PDF: $SRC_DIR/build/$(basename "${TARGET%.tex}").pdf" \
  || log "Draft PDF build failed (continuing to review)."

log "Handing the draft to the review pipeline"
exec scripts/review-and-update.sh "$TARGET"
