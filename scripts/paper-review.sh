#!/usr/bin/env bash
# paper-review.sh — multi-agent review pipeline for the paper, driven by workmux.
#
#   1. Review   Claude + Antigravity review the paper independently (parallel, read-only)
#   2. Fix      Codex revises the paper based on both reviews
#   3. Verify   Claude + Antigravity check Codex's changes; Codex fixes again until
#               both approve or the round limit is reached
#   4. Clarity  (only with --final) Claude rewrites for clarity, then Antigravity
#               polishes on top of it. Off by default: intermediate rounds skip it,
#               since later rounds would rewrite the polished text anyway.
#
#   0. Editor   (with --editor / --editor-only) Claude + Antigravity act as the handling
#               editor, in parallel with step 1: desk-reject risk, journal fit, cost vs.
#               gain, overlap with the author's other manuscripts (--related). This step
#               never sees the author direction (-d) and its report is NOT given to Codex:
#               it is for the author's strategic decisions, outside the fix loop.
#               It takes the decisions file (--decided) as a premise and assesses the
#               remaining risk under it instead of reopening settled choices.
#   0b. Consistency (with --consistency) Claude checks FILE against the --related
#               manuscripts and the content-ownership table in the decisions file
#               (citations, shared formulas, notation, numbers, overlap). Unlike the
#               editor report, its list of changes to FILE goes to Codex with the reviews.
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
#                  (except the editor step)
#   --editor       Also run the independent editor step (step 0) alongside the review
#   --editor-only  Run only the editor step, then stop (pre-submission / before big changes)
#   --related FILE Another manuscript by the same authors for the editor to compare
#                  (repeatable; path relative to the repo, must be committed)
#   --consistency  Also run the cross-manuscript consistency check (needs --related)
#   --decided FILE Settled decisions and content ownership (default: decisions.md
#                  in the repo root, if present); a premise for steps 0 and 0b
#   --final        Also run the clarity rewrite (step 4); use for the last round
#   --no-clarity   Skip the clarity rewrite (the default; kept for old commands)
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
DO_CLARITY=0
DRY_RUN=0
CLEANUP=""
RESUME=""
DIRECTION=""
EDITOR=0
RELATED=()
CONSISTENCY=0
DECIDED=""

usage() { sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'; exit "${1:-0}"; }

while [ $# -gt 0 ]; do
  case "$1" in
    -f) FILE="$2"; shift 2 ;;
    -r) MAX_ROUNDS="$2"; shift 2 ;;
    -t) STEP_TIMEOUT="$2"; shift 2 ;;
    -d) DIRECTION="$2"; shift 2 ;;
    --final) DO_CLARITY=1; shift ;;
    --no-clarity) DO_CLARITY=0; shift ;;
    --editor) EDITOR=1; shift ;;
    --editor-only) EDITOR=2; shift ;;
    --related) RELATED+=("$2"); shift 2 ;;
    --consistency) CONSISTENCY=1; shift ;;
    --decided) DECIDED="$2"; shift 2 ;;
    --dry-run) DRY_RUN=1; shift ;;
    --cleanup) CLEANUP="$2"; shift 2 ;;
    --resume) RESUME="$2"; shift 2 ;;
    -h|--help) usage 0 ;;
    *) echo "Unknown option: $1" >&2; usage 1 ;;
  esac
done

export PATH="/opt/homebrew/bin:$PATH"
# workmux parses tmux output that uses non-ASCII separators; without a UTF-8 locale
# tmux replaces them with "_" and every workmux status/send call fails.
case "${LC_ALL:-${LANG:-}}" in *UTF-8*|*utf-8*|*UTF8*|*utf8*) ;; *) export LC_ALL=en_US.UTF-8 ;; esac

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
  for wt in ed-claude ed-agy cs-claude rv-claude rv-agy fix clarity-claude clarity-agy; do
    name="$wt-$CLEANUP"
    path=$(git worktree list --porcelain | awk -v n="/$name" '/^worktree /{p=substr($0,10)} p ~ n"$" {print p; exit}')
    [ -n "$path" ] || continue
    workmux close "$name" >/dev/null 2>&1 || tmux kill-window -t "wm-$name" >/dev/null 2>&1 || true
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
for r in ${RELATED[@]+"${RELATED[@]}"}; do
  [ -f "$r" ] || die "Related manuscript not found: ${REPO}/$r"
  git ls-files --error-unmatch -- "$r" >/dev/null 2>&1 || die "Related manuscript is not committed (agents could not see it): $r"
  [ -n "$(git status --porcelain -- "$r")" ] && warn "$r has uncommitted changes; the editor will see the last committed version."
done
[ "${#RELATED[@]}" -gt 0 ] && [ "$EDITOR" = 0 ] && [ "$CONSISTENCY" = 0 ] && warn "--related only matters with --editor, --editor-only or --consistency."
[ "$CONSISTENCY" = 1 ] && [ "${#RELATED[@]}" -eq 0 ] && die "--consistency needs at least one --related manuscript."
[ "$CONSISTENCY" = 1 ] && [ "$EDITOR" = 2 ] && die "--consistency cannot be combined with --editor-only."
if [ -z "$DECIDED" ] && [ -f decisions.md ]; then DECIDED="decisions.md"; fi
if [ -n "$DECIDED" ]; then
  [ -f "$DECIDED" ] || die "Decisions file not found: $DECIDED"
  git ls-files --error-unmatch -- "$DECIDED" >/dev/null 2>&1 || die "Decisions file is not committed (agents could not see it): $DECIDED"
  [ -n "$(git status --porcelain -- "$DECIDED")" ] && warn "$DECIDED has uncommitted changes; agents will see the last committed version."
fi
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

ED_CLAUDE="ed-claude-${RUN}"
ED_AGY="ed-agy-${RUN}"
CS_CLAUDE="cs-claude-${RUN}"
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

agent_pane() {  # prints the tmux pane id of a worktree's agent (best effort)
  workmux status --json "$1" 2>/dev/null | jq -r '.agents[0].pane_id // empty' 2>/dev/null
}

# delivered WORKTREE MARKER — true once the agent is working on the task (or already done with it)
delivered() {
  [ "$(agent_status "$1")" = "working" ] && return 0
  [ -n "$2" ] && [ -f "$(wt_path "$1")/$2" ]
}

# send_agent WORKTREE PROMPT_FILE [MARKER_RELPATH]
# Sends a task and checks that the agent actually starts on it: a send can succeed while
# the agent, still closing its previous turn, ignores the input. Retries with workmux,
# then by typing a one-line pointer to a copy of the prompt into the agent's pane.
send_agent() {
  local wt="$1" prompt="$2" marker="${3:-}"
  log "Sending next task to $wt"
  if [ "$DRY_RUN" = 1 ]; then run workmux send "$wt" -f "$prompt"; return 0; fi
  local i=0
  # Let the agent finish its previous turn first (up to 5 min).
  while [ "$(agent_status "$wt")" = "working" ] && [ $i -lt 30 ]; do sleep 10; i=$((i + 1)); done

  local attempt tries t pane copy="_reviews/task-$(basename "$prompt")"
  for attempt in 1 2 3 4; do
    if [ "$attempt" -le 2 ]; then
      tries=0
      until workmux send "$wt" -f "$prompt"; do
        tries=$((tries + 1))
        [ $tries -ge 60 ] && die "Could not send to $wt for 30 min. Check window wm-$wt."
        warn "Agent in $wt is not ready (waiting on a dialog?) — retrying in 30s. Check window wm-$wt."
        sleep 30
      done
    else
      pane=$(agent_pane "$wt")
      if [ -z "$pane" ]; then warn "No agent pane found for $wt; cannot retype the task."; break; fi
      cp "$prompt" "$(wt_path "$wt")/$copy"
      tmux send-keys -t "$pane" -l "请阅读 ${copy} 并完整执行其中的任务，最后按要求创建完成标记文件。"
      sleep 1
      tmux send-keys -t "$pane" Enter
    fi
    t=0
    while [ $t -lt 9 ]; do  # up to 90 s for the agent to start
      sleep 10; t=$((t + 1))
      if delivered "$wt" "$marker"; then
        [ "$attempt" -gt 1 ] && log "Task reached $wt on attempt $attempt."
        return 0
      fi
    done
    warn "Agent in $wt has not started the task (attempt $attempt/4) — resending."
  done
  warn "Task may not have reached $wt. Check window wm-$wt; the pipeline keeps waiting for its marker."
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
- 完成后最后一步必须创建标记文件（见下），否则流程会一直等待。
- 不要读写 Claude 的 memory（~/.claude/projects/*/memory/ 及其中的 MEMORY.md），也不要把本次结论保存到任何持久记忆里。memory 只记录作者本人的决定；你的结论只写进 _reviews/ 下的输出文件。"
COMMON_PLAIN="${COMMON}"   # the editor step gets no author direction, so it is not anchored by it
if [ -n "${DIRECTION}" ]; then
  [ -f "${DIRECTION}" ] || die "Direction file not found: ${DIRECTION}"
  COMMON="${COMMON}

## 作者指定的修改方向（最高优先级，审稿、修改、复核、润色都必须围绕它）
$(cat "${DIRECTION}")"
fi

if [ "${#RELATED[@]}" -gt 0 ]; then
  RELATED_LIST=$(printf -- '- %s\n' "${RELATED[@]}")
  RELATED_TEXT="作者的其他相关手稿（未发表，网上搜不到，必须逐篇读完正文）：
${RELATED_LIST}"
else
  RELATED_TEXT="作者没有指定其他相关手稿。若仓库里能看到明显同源的其他手稿，在第 5 节点名并说明。"
fi

if [ -n "$DECIDED" ]; then
  DECIDED_TEXT="## 作者已定事项（前提）
${DECIDED} 记录了作者已经确定的投稿决策和三篇稿件的内容分工，先读它。把其中每一项当作给定前提：不要建议推翻，也不要把它列为致命问题或据此给出 DECISION。你的任务是评估在这些前提下还剩哪些风险，以及怎样把风险降到最低。
如果你认为某个已定事项几乎必然导致拒稿，只在报告最后单独写一节\"对已定事项的保留意见\"，不超过 5 行，不展开，不影响前面各节和 DECISION。"
else
  DECIDED_TEXT=""
fi

cat > "${PROMPTS}/p0-editor.md" <<EOF
$COMMON_PLAIN

任务：你是 APS 期刊的处理编辑，同时是该领域资深、挑剔的同行。对 ${FILE} 做投稿前的编辑部决策评估。只写评估，不修改任何论文文件。
这一步和逐条审稿是分开的：不要做公式、记号、措辞层面的纠错，只回答"这篇稿子该不该这样投、会不会死"。
不要预设作者的平台选择、定位或期刊选择是合理的；作者在文中为这些选择所做的辩护，本身就是你要评判的对象。已定事项（如有）除外，见下。

${RELATED_TEXT}

${DECIDED_TEXT}

请依次回答：
1. 编辑决定预判：直接拒稿 / 送审 / 建议转投，给出编辑信里最可能写的一句理由。
2. 期刊匹配：目标期刊 PRA。与 Phys. Rev. Applied、PRL、PRX Quantum、Optica/Optics Letters 等比较，判断最合适的去处并说明理由。
3. 核心增量：用一句话说清本文的新物理/新方法是什么；核心机制部分约占正文多少篇幅；删掉哪些部分核心结论不变。
4. 投入与回报：实现所需的实验/计算复杂度，与可测信号大小、科学增量是否相称。
5. 与相关手稿的重叠：逐项列出共用的模型、公式、方法、数值结论和论证结构；判断每篇能否独立成文、有无重复发表或拆分投稿（salami-slicing）风险；给出具体的切割或合并方案（哪篇投哪里、各自保留什么、删什么、如何互相引用）。
6. 最可能致命的三条审稿意见：模拟领域内最挑剔的审稿人逐条写出，并判断作者现有稿件能否顶住。
7. 战略层面的修改建议：标题、摘要、篇幅分配、主张强弱。不是逐句润色。
要求：引用文中数字时注明出处（公式/表/图/节号）；自己没有核实的说法标"未核实"；不要凭记忆编造文献。
写到 _reviews/editor.md，文件第一行必须是以下之一：
DECISION: SEND
DECISION: RISK
DECISION: RETARGET
（SEND = 可按现定位送审；RISK = 有较大直接拒稿或重叠风险，需先改定位/结构；RETARGET = 建议换期刊或合并/拆分稿件。若有已定事项，RETARGET 只能用于已定事项没有覆盖的方面。）
完成后创建空文件 _reviews/p0.done
EOF

if [ "$CONSISTENCY" = 1 ]; then
  cat > "${PROMPTS}/p0-consistency.md" <<EOF
$COMMON_PLAIN

任务：跨稿件一致性检查。只写报告，不修改任何文件。
本次要修改的稿件是 ${FILE}。同一批作者的其他稿件（必须逐篇读完正文）：
${RELATED_LIST}
$( [ -n "$DECIDED" ] && echo "内容归属与引用规则见 ${DECIDED}，以它为准；其中的投稿决策是前提，不要讨论。" || echo "没有内容归属文件。以较早、较一般的稿件为准，并在报告开头说明你采用的归属。" )

逐项检查 ${FILE} 与其他稿件之间：
1. 引用：是否按规则引用了其他稿件；引用键、标题、状态（submitted / in preparation）是否一致；有无遗漏或多余的互引。
2. 内容归属：${FILE} 是否完整推导了归属其他稿件的内容（应改为陈述结果并引用）；是否写入了其他提案稿独有的内容。
3. 共用公式与记号：同一个量在各稿中的符号、定义、正负号和归一化是否一致（例如 M_j、G、P 或 C、O、E 或 Q₂、s、Γ、κ 与 2π 因子）。
4. 共用数值：同一设计点或同一计算在各稿中给出的数值是否一致。
5. 交叉表述：一篇稿件对另一篇内容的描述是否准确（例如"Ref. X 给出了 …"是否真的在 X 中）。
6. 重叠：是否有段落与其他稿件近乎逐句相同。

输出写到 _reviews/consistency.md，分两部分：
## A. 需要在 ${FILE} 中修改
每条写明：位置（节/公式/行）、问题、对照稿件中的对应位置、具体改法、严重程度（严重/重要/次要）。按严重程度排序。只列能在 ${FILE} 内完成的修改。
## B. 需要在其他稿件中修改
同样格式，但只记录，不由本次修改。
找不到问题的项目写"无"。不要凭记忆编造文献或数值；对不上的数值给出各自出处。
完成后创建空文件 _reviews/p0c.done
EOF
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
- 意见在 _reviews/review-claude.md 和 _reviews/review-agy.md。$( [ "$CONSISTENCY" = 1 ] && printf '\n- 跨稿件一致性报告在 _reviews/consistency.md，其中 A 部分的条目与审稿意见同等处理，也要列入 plan.md；B 部分不属于本次修改，不要改其他稿件。' )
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
- Codex 修改的完整 diff：_reviews/fix.diff$( [ "$CONSISTENCY" = 1 ] && printf '\n- 跨稿件一致性报告：_reviews/consistency.md（其 A 部分条目也在 plan.md 中，同样要逐条复核）' )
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

decision_of() {  # prints SEND / RISK / RETARGET / UNKNOWN from an editor file
  [ "$DRY_RUN" = 1 ] && { echo "UNKNOWN"; return; }
  [ -f "$1" ] && sed -n 's/^DECISION:[[:space:]]*\([A-Z]*\).*/\1/p' "$1" | head -1 | grep . || echo UNKNOWN
}

# Phase 0: independent editor (started first so it runs alongside the reviewers)
if [ "$EDITOR" != 0 ]; then
  log "== Phase 0: Claude + Antigravity editor assessment (no author direction; not given to Codex) =="
  if [ -n "$RESUME" ] && wt_exists "$ED_CLAUDE" && wt_exists "$ED_AGY"; then
    log "Resuming: editor worktrees already exist."
  else
    add_agent "$ED_CLAUDE" "$A_CLAUDE" "${BASE}" "${PROMPTS}/p0-editor.md"
    add_agent "$ED_AGY"    "$A_AGY"    "${BASE}" "${PROMPTS}/p0-editor.md"
  fi
fi
if [ "$CONSISTENCY" = 1 ]; then
  log "== Phase 0b: Claude cross-manuscript consistency check (given to Codex) =="
  if [ -n "$RESUME" ] && wt_exists "$CS_CLAUDE"; then
    log "Resuming: consistency worktree already exists."
  else
    add_agent "$CS_CLAUDE" "$A_CLAUDE" "${BASE}" "${PROMPTS}/p0-consistency.md"
  fi
fi
finish_consistency() {
  [ "$CONSISTENCY" = 1 ] || return 0
  wait_for "$CS_CLAUDE" "_reviews/p0c.done" "Consistency check"
  require_file "$CS_CLAUDE" "_reviews/consistency.md" "Consistency check"
  collect "$CS_CLAUDE" "_reviews/consistency.md" "0-consistency.md"
}
finish_editor() {
  [ "$EDITOR" != 0 ] || return 0
  wait_for "$ED_CLAUDE" "_reviews/p0.done" "Claude editor"
  wait_for "$ED_AGY"    "_reviews/p0.done" "Antigravity editor"
  require_file "$ED_CLAUDE" "_reviews/editor.md" "Claude editor"
  require_file "$ED_AGY"    "_reviews/editor.md" "Antigravity editor"
  collect "$ED_CLAUDE" "_reviews/editor.md" "0-editor-claude.md"
  collect "$ED_AGY"    "_reviews/editor.md" "0-editor-agy.md"
  ED_V1=$(decision_of "${OUT}/0-editor-claude.md")
  ED_V2=$(decision_of "${OUT}/0-editor-agy.md")
  log "Editor decisions — Claude: $ED_V1, Antigravity: $ED_V2  (reviews/${RUN}/0-editor-*.md)"
  if [ "$ED_V1" != SEND ] || [ "$ED_V2" != SEND ]; then
    warn "An editor did not answer SEND. Read reviews/${RUN}/0-editor-*.md before merging or submitting."
  fi
}
if [ "$EDITOR" = 2 ]; then
  finish_editor
  log "Editor-only run done. Reports: reviews/${RUN}/0-editor-claude.md, reviews/${RUN}/0-editor-agy.md"
  log "Clean up afterwards: scripts/paper-review.sh --cleanup ${RUN}"
  exit 0
fi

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
finish_editor
finish_consistency

# Phase 2: Codex fixes
log "== Phase 2: Codex revises =="
if [ "$CONSISTENCY" = 1 ]; then
  SEED=$(seed "${FIX}" "${OUT}/1-review-claude.md:review-claude.md" "${OUT}/1-review-agy.md:review-agy.md" "${OUT}/0-consistency.md:consistency.md")
else
  SEED=$(seed "${FIX}" "${OUT}/1-review-claude.md:review-claude.md" "${OUT}/1-review-agy.md:review-agy.md")
fi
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
      [ "$CONSISTENCY" = 1 ] && give "${OUT}/0-consistency.md" "$wt" "consistency.md"
      send_agent "$wt" "${PROMPTS}/p3-verify-$round.md" "_reviews/p3-$round.done"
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
    send_agent "${FIX}" "${PROMPTS}/p2-refix-$round.md" "_reviews/p2-refix-$round.done"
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
$( [ "$EDITOR" != 0 ] && echo "  Editor        : Claude ${ED_V1:-?}, Antigravity ${ED_V2:-?} — read reviews/${RUN}/0-editor-*.md (not acted on by Codex)")
  Final branch  : $FINAL   (contains Codex's fixes$( [ "$DO_CLARITY" = 1 ] && echo " + both clarity passes" || echo "; no clarity pass — add --final on the last round"))
  All notes     : reviews/${RUN}/

Look at the changes:
  git diff ${BASE}..$FINAL -- ${FILE}

Merge them into ${BASE} when you're happy:
  git merge $FINAL

Close the windows and remove the worktrees afterwards (branches are kept):
  scripts/paper-review.sh --cleanup ${RUN}
EOF
