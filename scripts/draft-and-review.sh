#!/usr/bin/env bash
# draft-and-review.sh — research first, then draft, then the review pipeline.
#
#   0. Research  Claude + Antigravity independently survey the literature and judge
#                which directions are still largely unpublished (parallel).
#   1. Draft     Codex reads both research reports, cross-checks them, records the
#                decision and novelty argument, then writes the first draft.
#                If no direction passes the novelty check, it stops here.
#   2. Review    The draft is committed, merged, compiled, and handed to
#                review-and-update.sh (review -> Codex fixes -> verify -> merge; no clarity pass).
#
# Usage (inside tmux, from the repo root):
#   scripts/draft-and-review.sh -r RESEARCH_BRIEF.md DRAFT_BRIEF.md TARGET.tex
#   scripts/draft-and-review.sh --no-research DRAFT_BRIEF.md TARGET.tex
#
# The research brief must tell agents to write _reviews/research.md and create
# _reviews/research.done. The draft brief must tell the agent to create
# _reviews/draft.done, and to write a line "NOVELTY: PASS" or "NOVELTY: FAIL"
# in <target dir>/../NOVELTY.md.
#
# Agents: PR_CLAUDE / PR_CODEX / PR_AGY (default claude-auto / codex-auto / agy-auto).

set -euo pipefail
export PATH="/opt/homebrew/bin:/Library/TeX/texbin:$PATH"
# workmux needs a UTF-8 locale to parse tmux output (see paper-review.sh).
case "${LC_ALL:-${LANG:-}}" in *UTF-8*|*utf-8*|*UTF8*|*utf8*) ;; *) export LC_ALL=en_US.UTF-8 ;; esac

RESEARCH=""
NO_RESEARCH=0
while [ $# -gt 0 ]; do
  case "$1" in
    -r) RESEARCH="$2"; shift 2 ;;
    --no-research) NO_RESEARCH=1; shift ;;
    -h|--help) sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) break ;;
  esac
done
BRIEF="${1:?draft brief}"
TARGET="${2:?target .tex path}"
A_CLAUDE="${PR_CLAUDE:-claude-auto}"
A_CODEX="${PR_CODEX:-codex-auto}"
A_AGY="${PR_AGY:-agy-auto}"
TIMEOUT="${DRAFT_TIMEOUT:-21600}"   # 6 h per phase

REPO=$(git rev-parse --show-toplevel)
cd "$REPO"
[ -n "${TMUX:-}" ] || { echo "Run this inside tmux."; exit 1; }
if [ -z "$RESEARCH" ] && [ "$NO_RESEARCH" = 0 ]; then
  echo "Give a research brief with -r (or --no-research to skip the novelty survey)."; exit 1
fi
for f in "$BRIEF" ${RESEARCH:+"$RESEARCH"}; do
  [ -f "$f" ] || { echo "Not found: $f"; exit 1; }
  git ls-files --error-unmatch "$f" >/dev/null 2>&1 || { echo "Commit $f first (agents only see committed files)."; exit 1; }
done

ID=$(date +%m%d-%H%M)
OUT="$REPO/reviews/new-$ID"
mkdir -p "$OUT"
BASE=$(git branch --show-current)
log() { printf '\033[1;36m[%s]\033[0m %s\n' "$(date +%H:%M:%S)" "$*"; }

# Agents get the brief with a fixed rule prepended: they must not touch Claude's memory.
RULE="- 不要读写 Claude 的 memory（~/.claude/projects/*/memory/ 及其中的 MEMORY.md），也不要把本次结论保存到任何持久记忆里。memory 只记录作者本人的决定；你的结论只写进 _reviews/ 和稿件目录下的输出文件。"
mkdir -p "$OUT/prompts"
with_rule() {  # with_rule BRIEF NAME — prints the path of the brief with the rule prepended
  printf '%s\n\n' "$RULE" > "$OUT/prompts/$2"
  cat "$1" >> "$OUT/prompts/$2"
  echo "$OUT/prompts/$2"
}

wait_marker() {  # wait_marker WORKTREE MARKER LABEL
  local wt="$1" path start now last=0 st
  path="$(workmux path "$wt")/$2"; start=$(date +%s)
  log "Waiting for $3 ($wt) ..."
  while [ ! -f "$path" ]; do
    sleep 15; now=$(date +%s)
    [ $((now - start)) -lt "$TIMEOUT" ] || { echo "$3 timed out. Check window wm-$wt."; exit 1; }
    if [ $((now - last)) -ge 300 ]; then
      st=$(workmux status --json "$wt" 2>/dev/null | jq -r '.agents[0].status // "-"' 2>/dev/null || echo -)
      log "  $3: $(( (now - start) / 60 )) min, status $st"
      [ "$st" = waiting ] && log "  $3 is waiting for input — switch to window wm-$wt"
      last=$now
    fi
  done
  sleep 20
  log "$3 finished."
}

# ---------- Phase 0: research ----------
SEED=""
if [ -n "$RESEARCH" ]; then
  log "== Phase 0: literature and novelty survey (Claude + Antigravity) =="
  RS_C="rs-claude-$ID"; RS_A="rs-agy-$ID"
  RP=$(with_rule "$RESEARCH" research.md)
  workmux add "$RS_C" -a "$A_CLAUDE" --base "$BASE" -b -P "$RP"
  workmux add "$RS_A" -a "$A_AGY"    --base "$BASE" -b -P "$RP"
  wait_marker "$RS_C" "_reviews/research.done" "Claude research"
  wait_marker "$RS_A" "_reviews/research.done" "Antigravity research"
  cp "$(workmux path "$RS_C")/_reviews/research.md" "$OUT/0-research-claude.md" 2>/dev/null || log "Claude wrote no research.md"
  cp "$(workmux path "$RS_A")/_reviews/research.md" "$OUT/0-research-agy.md"    2>/dev/null || log "Antigravity wrote no research.md"
  SEED="$OUT/seed"; mkdir -p "$SEED"
  cp "$OUT/0-research-claude.md" "$SEED/research-claude.md" 2>/dev/null || true
  cp "$OUT/0-research-agy.md"    "$SEED/research-agy.md"    2>/dev/null || true
fi

# ---------- Phase 1: decide + draft ----------
NAME="draft-$ID"
log "== Phase 1: Codex decides the direction and drafts =="
BP=$(with_rule "$BRIEF" draft.md)
if [ -n "$SEED" ]; then
  env WM_SEED_DIR="$SEED" workmux add "$NAME" -a "$A_CODEX" --base "$BASE" -b -P "$BP"
else
  workmux add "$NAME" -a "$A_CODEX" --base "$BASE" -b -P "$BP"
fi
WT=$(workmux path "$NAME")
wait_marker "$NAME" "_reviews/draft.done" "Codex draft"
cp "$WT/_reviews/draft-notes.md" "$OUT/1-draft-notes.md" 2>/dev/null || true

PAPER_DIR=$(dirname "$(dirname "$TARGET")")
NOV="$WT/$PAPER_DIR/NOVELTY.md"
[ -f "$NOV" ] && cp "$NOV" "$OUT/1-NOVELTY.md"
if [ ! -f "$NOV" ] || ! grep -q '^NOVELTY:[[:space:]]*PASS' "$NOV"; then
  log "Novelty check did not pass (see $PAPER_DIR/NOVELTY.md in wm-$NAME). Stopping before review."
  log "Notes: reviews/new-$ID/"
  exit 2
fi
[ -f "$WT/$TARGET" ] || { echo "Draft marker exists but $TARGET is missing. Check wm-$NAME."; exit 1; }

git -C "$WT" add -A
git -C "$WT" commit -q -m "First draft: $TARGET ($NAME)"
git merge --no-edit "$NAME" || { git merge --abort || true; echo "Merge of $NAME conflicted; merge by hand."; exit 1; }
log "Merged $NAME into $BASE"

SRC_DIR=$(dirname "$TARGET")
( cd "$SRC_DIR" && latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build "$(basename "$TARGET")" >/dev/null 2>&1 ) \
  && log "Draft PDF: $SRC_DIR/build/$(basename "${TARGET%.tex}").pdf" \
  || log "Draft PDF build failed (continuing to review)."

log "== Phase 2: review pipeline =="
log "Research and decision notes: reviews/new-$ID/"
exec scripts/review-and-update.sh "$TARGET"
