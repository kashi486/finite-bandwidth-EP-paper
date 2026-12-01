#!/usr/bin/env bash
# paper-review.sh — multi-agent review pipeline for the paper, driven by workmux.
#
#   1. Review   Claude + Antigravity review the paper independently (parallel, read-only)
#   2. Fix      Codex revises the paper based on both reviews
#   3. Verify   Claude + Antigravity check Codex's changes; Codex fixes again until
#               both approve or the round limit is reached
#   4. Clarity  Claude rewrites for clarity, then Antigravity polishes on top of it
#
# Each step runs in its own git worktree / tmux window. Agents only read and write
# inside their own worktree (under _reviews/); this script moves files between
# them and makes the git commits, so no agent needs access outside its sandbox.
# Nothing is merged into your branch: the script ends by printing how to review
# and merge the final branch.
#
# Usage (inside tmux, from anywhere in the repo):
#   scripts/paper-review.sh [options]
#
# Options:
#   -f FILE        File to review (default: paper.tex)
#   -r N           Max verify/fix rounds (default: 2)
#   -t SECONDS     Timeout per step (default: 10800 = 3h)
#   -d FILE        Author direction (markdown); added to every prompt as the top priority
#   --no-clarity   Stop after the verify step
#   --dry-run      Print the plan and commands without running anything
#   --resume RUN   Continue an interrupted run (e.g. 1130-1126); finished phases are skipped
#   --cleanup RUN  Close the windows and remove the worktrees of run RUN (e.g. 1130-1420).
#                  Branches are kept, so merged or unmerged results are not lost.
#   -h             Show this help
#
# Environment: PR_CLAUDE / PR_CODEX / PR_AGY pick the workmux agent for each role
# (default claude / codex / agy), e.g. named agents with auto-approval settings.

set -euo pipefail

FILE="paper.tex"
MAX_ROUNDS=2
STEP_TIMEOUT=10800
DO_CLARITY=1
DRY_RUN=0
CLEANUP=""
RESUME=""
DIRECTION=""

usage() { sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

while [ $# -gt 0 ]; do
  case "$1" in
    -f) FILE="$2"; shift 2 ;;
    -r) MAX_ROUNDS="$2"; shift 2 ;;
    -t) STEP_TIMEOUT="$2"; shift 2 ;;
    -d) DIRECTION="$2"; shift 2 ;;
    --no-clarity) DO_CLARITY=0; shift ;;
    --dry-run) DRY_RUN=1; shift ;;
    --cleanup) CLEANUP="$2"; shift 2 ;;
    --resume) RESUME="$2"; shift 2 ;;
    -h|--help) usage 0 ;;
    *) echo "Unknown option: $1" >&2; usage 1 ;;
  esac
done

export PATH="/opt/homebrew/bin:$PATH"

# ---------- helpers ----------
log()  { printf '\033[1;36m[%s]\033[0m %s\n' "$(date +%H:%M:%S)" "$*"; }
warn() { printf '\033[1;33m[%s] %s\033[0m\n' "$(date +%H:%M:%S)" "$*" >&2; }
die()  { printf '\033[1;31mError: %s\033[0m\n' "$*" >&2; exit 1; }

run() {
  if [ "$DRY_RUN" = 1 ]; then printf '  $'; printf ' %q' "$@"; printf '\n'; else "$@"; fi
}

REPO=$(git rev-parse --show-toplevel 2>/dev/null) || die "Run this inside the git repository."
cd "${REPO}"

if [ -n "$CLEANUP" ]; then
  for wt in rv-claude rv-agy fix clarity-claude clarity-agy; do
    name="$wt-$CLEANUP"
    path=$(git worktree list --porcelain | awk -v n="/$name" '/^worktree /{p=substr($0,10)} p ~ n"$" {print p; exit}')
    [ -n "$path" ] || continue
    workmux close "$name" >/dev/null 2>&1 || true
    # Remove the shared-cache symlink first so nothing can touch the real lean/.lake.
    [ -L "$path/lean/.lake" ] && rm "$path/lean/.lake"
    rm -rf "$path/_reviews"
    if git worktree remove --force "$path"; then log "Removed worktree $name (branch kept)"; fi
  done
  log "Branches are kept. Delete them when no longer needed:"
  git branch --list "*-$CLEANUP" | sed 's/^[* +]*/  git branch -D /'
  exit 0
fi
[ -f "${FILE}" ] || die "File not found: ${REPO}/${FILE}"
if [ "$DRY_RUN" = 0 ]; then
  [ -n "${TMUX:-}" ] || die "Run this inside tmux (start one with: tmux new -s paper)."
  for c in workmux claude codex agy jq; do
    command -v "$c" >/dev/null || die "Missing command: $c"
  done
fi

BASE=$(git branch --show-current)
[ -n "${BASE}" ] || die "Not on a branch (detached HEAD)."
if [ -n "$(git status --porcelain -- "${FILE}")" ]; then
  warn "${FILE} has uncommitted changes; agents will see the last committed version on '${BASE}'."
fi

# Agent commands (override to use named workmux agents, e.g. PR_CODEX=codex-auto)
A_CLAUDE="${PR_CLAUDE:-claude}"
A_CODEX="${PR_CODEX:-codex}"
A_AGY="${PR_AGY:-agy}"

RUN="${RESUME:-$(date +%m%d-%H%M)}"
OUT="${REPO}/reviews/${RUN}"
PROMPTS="${OUT}/prompts"

RV_CLAUDE="rv-claude-${RUN}"
RV_AGY="rv-agy-${RUN}"
FIX="fix-${RUN}"
CL_CLAUDE="clarity-claude-${RUN}"
CL_AGY="clarity-agy-${RUN}"

wt_exists() { git worktree list --porcelain | grep -q "/$1\$"; }

wt_path() {
  if [ "$DRY_RUN" = 1 ]; then echo "${REPO}/../$(basename "${REPO}")__worktrees/$1"; else workmux path "$1"; fi
}

agent_status() {  # prints working|waiting|done|- for a worktree (best effort)
  workmux status --json "$1" 2>/dev/null | jq -r '.agents[0].status // "-"' 2>/dev/null || echo "-"
}

# wait_for WORKTREE MARKER_RELPATH LABEL
wait_for() {
  local wt="$1" marker="$2" label="$3"
  if [ "$DRY_RUN" = 1 ]; then echo "  (wait for $wt:$marker)"; return 0; fi
  local path start now last_note=0 st
  path="$(wt_path "$wt")/$marker"
  start=$(date +%s)
  log "Waiting for $label ($wt) ..."
  while [ ! -f "$path" ]; do
    sleep 10
    now=$(date +%s)
    if [ $((now - start)) -ge "$STEP_TIMEOUT" ]; then
      die "$label timed out after ${STEP_TIMEOUT}s. Check window wm-$wt; rerun later or finish by hand."
    fi
    if [ $((now - last_note)) -ge 120 ]; then
      st=$(agent_status "$wt")
      if [ "$st" = "waiting" ]; then
        warn "$label is waiting for your input — switch to tmux window wm-$wt."
      else
        log "  $label still running (status: $st, $(( (now - start) / 60 )) min)"
      fi
      last_note=$now
    fi
  done
  # Give the agent a moment to finish its turn after writing the marker.
  local i=0
  while [ "$(agent_status "$wt")" = "working" ] && [ $i -lt 12 ]; do sleep 5; i=$((i + 1)); done
  log "$label finished."
}

# require_file WORKTREE RELPATH LABEL — warn if an expected output is missing
require_file() {
  [ "$DRY_RUN" = 1 ] && return 0
  [ -s "$(wt_path "$1")/$2" ] || warn "$3 did not write $2 (check window wm-$1)."
}

collect() {  # collect WORKTREE RELPATH DEST_NAME
  [ "$DRY_RUN" = 1 ] && { echo "  (copy $1:$2 -> reviews/${RUN}/$3)"; return 0; }
  local src; src="$(wt_path "$1")/$2"
  [ -f "$src" ] && cp "$src" "${OUT}/$3" || true
}

give() {  # give SRC_FILE WORKTREE DEST_NAME — place a file into a worktree's _reviews/
  [ "$DRY_RUN" = 1 ] && { echo "  (copy $(basename "$1") -> $2:_reviews/$3)"; return 0; }
  local dir; dir="$(wt_path "$2")/_reviews"
  mkdir -p "$dir"
  [ -f "$1" ] && cp "$1" "$dir/$3" || warn "Missing $1, not given to $2."
}

commit_in() {  # commit_in WORKTREE MESSAGE — commit the agent's edits for it
  if [ "$DRY_RUN" = 1 ]; then echo "  (git commit in $1: $2)"; return 0; fi
  local p; p="$(wt_path "$1")"
  # _reviews/ and lean/.lake are gitignored, so a plain add skips them.
  git -C "$p" add -A
  if git -C "$p" diff --cached --quiet; then
    warn "No changes to commit in $1."
  else
    git -C "$p" commit -q -m "$2"
    log "Committed in $1: $2"
  fi
}

add_agent() {  # add_agent WORKTREE AGENT BASE PROMPT_FILE [SEED_DIR]
  # SEED_DIR's files are copied into the new worktree's _reviews/ by the post_create
  # hook in .workmux.yaml, i.e. before the agent starts.
  log "Starting $2 in worktree $1 (from $3)"
  if [ -n "${5:-}" ]; then
    run env WM_SEED_DIR="$5" workmux add "$1" -a "$2" --base "$3" -b -P "$4"
  else
    run workmux add "$1" -a "$2" --base "$3" -b -P "$4"
  fi
  if [ "$DRY_RUN" = 0 ]; then mkdir -p "$(wt_path "$1")/_reviews"; fi
}

seed() {  # seed NAME SRC:DEST [SRC:DEST ...] — build a seed dir, print its path
  local dir="${OUT}/seed/$1" pair; shift
  mkdir -p "$dir"
  for pair in "$@"; do
    if [ -f "${pair%%:*}" ] || [ "$DRY_RUN" = 1 ]; then cp "${pair%%:*}" "$dir/${pair#*:}" 2>/dev/null || true
    else warn "Missing ${pair%%:*}"; fi
  done
  echo "$dir"
}

send_agent() {  # send_agent WORKTREE PROMPT_FILE — retries while the agent is busy
  log "Sending next task to $1"
  if [ "$DRY_RUN" = 1 ]; then run workmux send "$1" -f "$2"; return 0; fi
  local tries=0
  until workmux send "$1" -f "$2"; do
    tries=$((tries + 1))
    [ $tries -ge 60 ] && die "Could not send to $1 for 30 min. Check window wm-$1."
    warn "Agent in $1 is not ready (waiting on a dialog?) — retrying in 30s. Check window wm-$1."
    sleep 30
  done
}

verdict_of() {  # prints APPROVE / CHANGES / UNKNOWN from a verify file
  [ "$DRY_RUN" = 1 ] && { echo "CHANGES"; return; }
  local f="$1"
  if [ -f "$f" ] && grep -qi '^VERDICT:[[:space:]]*APPROVE' "$f"; then echo APPROVE
  elif [ -f "$f" ] && grep -qi '^VERDICT:[[:space:]]*CHANGES' "$f"; then echo CHANGES
  else echo UNKNOWN; fi
}

mkdir -p "${PROMPTS}"

# ---------- prompts ----------
COMMON="你在一个独立的 git worktree 里工作。要审阅/修改的文件是 ${FILE}（当前目录下）。
规则：
- 只在当前 worktree 内读写文件；输出文件一律写到当前目录的 _reviews/ 下。
- 不要运行 git commit / git push，提交由外部脚本完成。
- 用中文写意见；改论文时保持论文原有语言。
- 补充脚本和数据放在论文同目录的 supplement/ 文件夹里，不要嵌入或附加到 .tex 文件中。
- 完成后最后一步必须创建标记文件（见下），否则流程会一直等待。"
if [ -n "${DIRECTION}" ]; then
  [ -f "${DIRECTION}" ] || die "Direction file not found: ${DIRECTION}"
  COMMON="${COMMON}

## 作者指定的修改方向（最高优先级，审稿、修改、复核、润色都必须围绕它）
$(cat "${DIRECTION}")"
fi

cat > "${PROMPTS}/p1-review.md" <<EOF
$COMMON

任务：以严格的期刊审稿人身份审阅 ${FILE}，只写意见，不修改任何论文文件。
重点检查：
1. 推导与公式是否正确、记号是否前后一致；
2. 论证逻辑是否完整，结论是否被结果支撑；
3. 表述是否清晰，结构是否合理；
4. 引用是否准确、是否缺失关键文献；
5. 新颖性：上网检索与本文核心结论最接近的已发表工作（期刊论文与 arXiv），判断重合程度。若论文目录或其上一级有 NOVELTY.md，核对其中的论证是否成立。在审稿意见开头单独写一节"新颖性"，列出最接近的工作（含可核实的链接）和重合点；重合较大时标为严重问题。不要凭记忆编造文献。
每条意见写明：位置（章节/公式/行）、问题、建议的改法、严重程度（严重/重要/次要）。
按严重程度排序，写到 _reviews/review.md。
完成后创建空文件 _reviews/p1.done
EOF

cat > "${PROMPTS}/p2-fix.md" <<EOF
$COMMON

任务：根据两位审稿人的意见修改 ${FILE}。
- 意见在 _reviews/review-claude.md 和 _reviews/review-agy.md。
- 先写 _reviews/plan.md：逐条列出每条意见，标明"采纳 / 部分采纳 / 不采纳"并给出理由。
- 然后直接修改 ${FILE} 落实采纳的意见。不要改变论文的科学结论；如需改公式，务必核对推导。
- 如本机可用 LaTeX，编译检查无报错。
完成后创建空文件 _reviews/p2.done
EOF

make_verify_prompt() {  # make_verify_prompt ROUND
  cat > "${PROMPTS}/p3-verify-$1.md" <<EOF
$COMMON

任务（第 $1 轮复核）：Codex 已根据审稿意见修改了论文，请复核它的修改。不要修改任何论文文件。
- 你之前的审稿意见：_reviews/review.md
- Codex 的处理计划：_reviews/plan.md
- Codex 修改的完整 diff：_reviews/fix.diff
检查：每条采纳的意见是否真正改到位；"不采纳"的理由是否成立；修改是否引入新错误（推导、记号、引用、LaTeX）。
把结论写到 _reviews/verify-$1.md，文件第一行必须是以下之一：
VERDICT: APPROVE
VERDICT: CHANGES
如果是 CHANGES，后面逐条列出仍需修改的地方。
完成后创建空文件 _reviews/p3-$1.done
EOF
}

make_refix_prompt() {  # make_refix_prompt ROUND
  cat > "${PROMPTS}/p2-refix-$1.md" <<EOF
$COMMON

任务：两位审稿人复核了你的修改，意见在 _reviews/verify-$1-claude.md 和 _reviews/verify-$1-agy.md。
- 逐条处理 CHANGES 中的要求，修改 ${FILE}。
- 在 _reviews/plan.md 末尾追加"第 $1 轮复核回应"一节，说明每条怎么处理的。
完成后创建空文件 _reviews/p2-refix-$1.done
EOF
}

cat > "${PROMPTS}/p4-clarity-claude.md" <<EOF
$COMMON

任务：论文内容已经过审稿和修改。现在只做"写得更清楚"的改写，修改 ${FILE}：
- 理顺段落逻辑和过渡，让每节开头说明这一节要做什么；
- 精简冗长句子，统一术语和记号的叫法；
- 让关键结果和直觉解释更突出，读者能快速抓住主线。
严禁改变：科学结论、公式内容、数值结果、引用。
把主要改动和理由写到 _reviews/clarity-claude.md。
完成后创建空文件 _reviews/p4.done
EOF

cat > "${PROMPTS}/p4-clarity-agy.md" <<EOF
$COMMON

任务：Claude 刚做过一轮"写得更清楚"的改写，diff 在 _reviews/clarity-claude.diff，说明在 _reviews/clarity-claude-notes.md。
1. 先审阅这轮改写：有没有改坏意思、改变科学内容、或反而更难读的地方，有的就改回或改好；
2. 再从读者角度做一轮润色，修改 ${FILE}，让论文整体更清楚易读。
严禁改变：科学结论、公式内容、数值结果、引用。
把你的审阅意见和改动写到 _reviews/clarity-agy.md。
完成后创建空文件 _reviews/p5.done
EOF

# ---------- pipeline ----------
log "Run ${RUN} — file: ${FILE}, base branch: ${BASE}, outputs: reviews/${RUN}/"
[ "$DRY_RUN" = 1 ] && log "DRY RUN — nothing will be started."

# Phase 1: independent reviews
log "== Phase 1: Claude + Antigravity review =="
if [ -n "$RESUME" ] && wt_exists "$RV_CLAUDE" && wt_exists "$RV_AGY"; then
  log "Resuming: reviewer worktrees already exist."
else
  add_agent "$RV_CLAUDE" "$A_CLAUDE" "${BASE}" "${PROMPTS}/p1-review.md"
  add_agent "$RV_AGY"    "$A_AGY"    "${BASE}" "${PROMPTS}/p1-review.md"
fi
wait_for "$RV_CLAUDE" "_reviews/p1.done" "Claude review"
wait_for "$RV_AGY"    "_reviews/p1.done" "Antigravity review"
require_file "$RV_CLAUDE" "_reviews/review.md" "Claude"
require_file "$RV_AGY"    "_reviews/review.md" "Antigravity"
collect "$RV_CLAUDE" "_reviews/review.md" "1-review-claude.md"
collect "$RV_AGY"    "_reviews/review.md" "1-review-agy.md"

# Phase 2: Codex fixes
log "== Phase 2: Codex revises =="
SEED=$(seed "${FIX}" "${OUT}/1-review-claude.md:review-claude.md" "${OUT}/1-review-agy.md:review-agy.md")
if [ -n "$RESUME" ] && wt_exists "${FIX}"; then
  log "Resuming: Codex worktree already exists."
else
  add_agent "${FIX}" "$A_CODEX" "${BASE}" "${PROMPTS}/p2-fix.md" "$SEED"
fi
wait_for "${FIX}" "_reviews/p2.done" "Codex revision"
require_file "${FIX}" "_reviews/plan.md" "Codex"
commit_in "${FIX}" "Revise ${FILE} per Claude + Antigravity review (${RUN})"

# Phase 3: verify loop
APPROVED=0
round=1
while [ "$round" -le "$MAX_ROUNDS" ]; do
  log "== Phase 3: verify round $round =="
  if [ -n "$RESUME" ] && [ -f "${OUT}/3-verify-$round-claude.md" ] && [ -f "${OUT}/3-verify-$round-agy.md" ]; then
    log "Resuming: verify round $round already done."
  else
    if [ "$DRY_RUN" = 0 ]; then
      git diff "${BASE}..${FIX}" -- . ':(exclude)_reviews' > "${OUT}/fix-$round.diff"
      cp "$(wt_path "${FIX}")/_reviews/plan.md" "${OUT}/2-plan.md" 2>/dev/null || true
    fi
    make_verify_prompt "$round"
    for wt in "$RV_CLAUDE" "$RV_AGY"; do
      give "${OUT}/fix-$round.diff" "$wt" "fix.diff"
      give "${OUT}/2-plan.md"       "$wt" "plan.md"
      send_agent "$wt" "${PROMPTS}/p3-verify-$round.md"
    done
    wait_for "$RV_CLAUDE" "_reviews/p3-$round.done" "Claude verify $round"
    wait_for "$RV_AGY"    "_reviews/p3-$round.done" "Antigravity verify $round"
    collect "$RV_CLAUDE" "_reviews/verify-$round.md" "3-verify-$round-claude.md"
    collect "$RV_AGY"    "_reviews/verify-$round.md" "3-verify-$round-agy.md"
  fi

  v1=$(verdict_of "${OUT}/3-verify-$round-claude.md")
  v2=$(verdict_of "${OUT}/3-verify-$round-agy.md")
  log "Verdicts — Claude: $v1, Antigravity: $v2"
  if [ "$v1" = APPROVE ] && [ "$v2" = APPROVE ]; then APPROVED=1; break; fi
  if [ "$round" -ge "$MAX_ROUNDS" ]; then
    warn "Reached $MAX_ROUNDS verify rounds without both approvals; continuing anyway. See reviews/${RUN}/3-verify-*."
    break
  fi

  log "Codex addresses round $round feedback"
  if [ -n "$RESUME" ] && [ -f "$(wt_path "${FIX}")/_reviews/p2-refix-$round.done" ]; then
    log "Resuming: Codex refix $round already done."
  else
    make_refix_prompt "$round"
    give "${OUT}/3-verify-$round-claude.md" "${FIX}" "verify-$round-claude.md"
    give "${OUT}/3-verify-$round-agy.md"    "${FIX}" "verify-$round-agy.md"
    if [ -n "$RESUME" ] && [ "$DRY_RUN" = 0 ]; then
      # An interrupted refix may have left partial edits; tell Codex to continue from them.
      printf '\n（上次处理被中断，%s 里可能已有你的部分修改，请在此基础上继续完成。）\n' "${FILE}" >> "${PROMPTS}/p2-refix-$round.md"
    fi
    send_agent "${FIX}" "${PROMPTS}/p2-refix-$round.md"
  fi
  wait_for "${FIX}" "_reviews/p2-refix-$round.done" "Codex refix $round"
  commit_in "${FIX}" "Address verify round $round feedback (${RUN})"
  round=$((round + 1))
done
collect "${FIX}" "_reviews/plan.md" "2-plan.md"

FINAL="${FIX}"
if [ "$DO_CLARITY" = 1 ]; then
  # Phase 4a: Claude clarity rewrite (branch from Codex's result)
  log "== Phase 4: clarity rewrite (Claude, then Antigravity) =="
  if [ -n "$RESUME" ] && wt_exists "$CL_CLAUDE"; then log "Resuming: Claude clarity worktree exists."
  else add_agent "$CL_CLAUDE" "$A_CLAUDE" "${FIX}" "${PROMPTS}/p4-clarity-claude.md"; fi
  wait_for "$CL_CLAUDE" "_reviews/p4.done" "Claude clarity rewrite"
  collect "$CL_CLAUDE" "_reviews/clarity-claude.md" "4-clarity-claude.md"
  commit_in "$CL_CLAUDE" "Clarity rewrite by Claude (${RUN})"

  # Phase 4b: Antigravity reviews Claude's rewrite and polishes (branch from Claude's result)
  if [ "$DRY_RUN" = 0 ]; then
    git diff "${FIX}..$CL_CLAUDE" -- . ':(exclude)_reviews' > "${OUT}/4-clarity-claude.diff"
  fi
  SEED=$(seed "$CL_AGY" "${OUT}/4-clarity-claude.diff:clarity-claude.diff" "${OUT}/4-clarity-claude.md:clarity-claude-notes.md")
  if [ -n "$RESUME" ] && wt_exists "$CL_AGY"; then log "Resuming: Antigravity polish worktree exists."
  else add_agent "$CL_AGY" "$A_AGY" "$CL_CLAUDE" "${PROMPTS}/p4-clarity-agy.md" "$SEED"; fi
  wait_for "$CL_AGY" "_reviews/p5.done" "Antigravity polish"
  collect "$CL_AGY" "_reviews/clarity-agy.md" "5-clarity-agy.md"
  commit_in "$CL_AGY" "Clarity polish by Antigravity (${RUN})"
  FINAL="$CL_AGY"
fi

# ---------- summary ----------
[ "$DRY_RUN" = 0 ] && git diff --stat "${BASE}..$FINAL" -- . ':(exclude)_reviews' > "${OUT}/final.diffstat" || true
cat <<EOF

$(log "All done.")
  Verify result : $([ "$APPROVED" = 1 ] && echo "both reviewers approved" || echo "not fully approved — read reviews/${RUN}/3-verify-*")
  Final branch  : $FINAL   (contains Codex's fixes$( [ "$DO_CLARITY" = 1 ] && echo " + both clarity passes"))
  All notes     : reviews/${RUN}/

Look at the changes:
  git diff ${BASE}..$FINAL -- ${FILE}

Merge them into ${BASE} when you're happy:
  git merge $FINAL

Close the windows and remove the worktrees afterwards (branches are kept):
  scripts/paper-review.sh --cleanup ${RUN}
EOF
