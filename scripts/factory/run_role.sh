#!/usr/bin/env bash
# Launch one factory role (odd/tasks/cpp-port-factory.md, T2).
#
#   scripts/factory/run_role.sh <team a|b|c|d> <role coder|tester|builder> [round]
#
# Runs pi directly in the team worktree, authorised to write files and commit on
# the team branch. PCC's `execution run` kills a runtime after 900 s (fixed
# DEFAULT_TIMEOUT_SECONDS, no option to change it), which cut long roles
# (L10); pi runs without that limit here. The JSON event stream is kept in
# $TN_FACTORY_DIR/artifacts/<id>.jsonl, and the tokens and cost pi reports are
# summed into $TN_FACTORY_DIR/budget.tsv. Every run is billable.
set -euo pipefail

# The whole body is a function so bash parses it before running: editing this file
# while a role runs must not break the running launcher (L14).
main() {
local here
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
FACTORY=${TN_FACTORY_DIR:-$HOME/dev/tochnog-factory}
WORKTREES=${TN_WORKTREES_DIR:-$HOME/dev/tochnog-worktrees}
local team=${1:?team a|b|c|d}
role=${2:?role coder|tester|builder}
round=${3:-1}
# Wave 1 teams use team-<t>; later waves set TN_FACTORY_WAVE=<n> and use w<n>-team-<t>
# (worktree, branch port/w<n>-team-<t>, team file odd/factory/w<n>-team-<t>.md).
wave=${TN_FACTORY_WAVE:-1}
[[ $wave =~ ^[0-9]+$ ]] || { echo "TN_FACTORY_WAVE must be a number" >&2; exit 2; }
unit=team-$team
(( wave > 1 )) && unit=w$wave-team-$team
[[ $team =~ ^[abcd]$ ]] || { echo "team must be a, b, c or d" >&2; exit 2; }
[[ $role =~ ^(coder|tester|builder)$ ]] || { echo "role must be coder, tester or builder" >&2; exit 2; }
[[ $round =~ ^[0-9]+$ ]] || { echo "round must be a number" >&2; exit 2; }

wt="$WORKTREES/$unit"
[[ -d $wt ]] || { echo "worktree $wt missing" >&2; exit 2; }
TEAM=${team^^}
ROLE=${role^^}
stamp=$(date +%Y%m%d%H%M%S)
id="W$wave-TEAM$TEAM-$ROLE-R$round-$stamp"
mkdir -p "$FACTORY/artifacts" "$FACTORY/logs"

# Model per agent (models tested 2026-12-22, L6, L9 and L13): coder and tester of a
# team come from different families; builders are cheap.
case "$wave-$TEAM-$ROLE" in
  # Wave 10, the user manual as a book (odd/factory/w10-team-*.md; same ping as wave 9).
  10-A-CODER|10-B-TESTER|10-D-CODER) model=kimi-coding/k3.1-pro ;;
  10-A-TESTER|10-B-CODER|10-C-TESTER|10-D-TESTER) model=minimax/MiniMax-M3 ;;
  10-C-CODER)                    model=kimi-coding/k3.1-pro ;;  # Gemini quota exhausted in r1
  # Wave 11, keyword reference rewrite (odd/factory/w11-team-*.md; ping 2026-12-25: Kimi, MiniMax, deepseek-flash, Gemini OK).
  11-A-CODER|11-C-CODER|11-E-CODER|11-G-CODER) model=kimi-coding/k3.1-pro ;;
  11-B-CODER|11-D-CODER|11-F-CODER|11-H-CODER) model=minimax/MiniMax-M3 ;;
  11-A-TESTER|11-C-TESTER|11-E-TESTER|11-G-TESTER) model=minimax/MiniMax-M3 ;;
  11-B-TESTER|11-F-TESTER) model=kimi-coding/k3.1-pro ;;
  11-D-TESTER|11-H-TESTER) model=deepseek/deepseek-flash ;;
  # Wave 9, documentation (odd/tasks/docs-audit-gnu-style.md; pinged 2026-12-23: deepseek-v4-pro
  # and Nemotron fail, Kimi, MiniMax, Gemini and deepseek-flash answer).
  9-A-CODER|9-B-TESTER|9-D-CODER) model=kimi-coding/k3.1-pro ;;
  9-A-TESTER|9-B-CODER|9-C-TESTER|9-D-TESTER) model=minimax/MiniMax-M3 ;;
  9-C-CODER)                     model=agy/gemini-4-carbon-high ;;
  # Wave 7 (L30; all pinged OK 2026-12-23): MiniMax keeps the hard tester seat; Gemini gets a docs coder seat.
  7-A-CODER|7-C-TESTER)          model=kimi-coding/k3.1-pro ;;
  7-A-TESTER)                    model=minimax/MiniMax-M3 ;;
  7-B-CODER)                     model=nvidia/nvidia/nemotron-3-ultra-550b-a55b ;;
  7-B-TESTER)                    model=deepseek/deepseek-v4-pro ;;
  7-C-CODER)                     model=agy/gemini-4-carbon-high ;;
  # Wave 6 (L24, L26; all pinged OK 2026-12-23): one model pair per unit to compare providers.
  6-A-CODER|6-C-TESTER)          model=kimi-coding/k3.1-pro ;;
  6-A-TESTER)                    model=minimax/MiniMax-M3 ;;  # L28: Gemini quota exhausted 2026-12-23
  6-B-CODER)                     model=minimax/MiniMax-M3 ;;
  6-B-TESTER)                    model=deepseek/deepseek-v4-pro ;;
  6-C-CODER)                     model=nvidia/nvidia/nemotron-3-ultra-550b-a55b ;;
  # Wave 5 (L22): A codemod on Codex; Kimi (quota plan) and DeepSeek v4 pro elsewhere.
  # Codex stopped A after 4 minutes in rounds 2 and 3 with the codemod unwritten: A moved to Kimi / DeepSeek.
  5-A-CODER|5-B-CODER|5-C-TESTER) model=kimi-coding/k3.1-pro ;;
  5-C-CODER|5-B-TESTER)          model=deepseek/deepseek-v4-pro ;;
  5-A-TESTER)                    model=agy/gemini-4-carbon-high ;;
  # Wave 4 (all pinged OK 2026-12-22, L18).
  # The Alibaba token plan ran out of its monthly quota at 19:05 (resets 2026-12-29, L19):
  # its roles moved to DeepSeek v4 pro (pay per token) and Kimi (quota plan).
  4-A-CODER)                     model=openai-codex/gpt-6.1-terra ;;
  4-B-CODER|4-D-CODER|4-A-TESTER|4-C-TESTER) model=kimi-coding/k3.1-pro ;;
  4-C-CODER|4-B-TESTER|4-D-TESTER) model=deepseek/deepseek-v4-pro ;;
  # Wave 3 (pinged 2026-12-22, L16; Codex answers again).
  3-B-CODER)                     model=openai-codex/gpt-6.1-terra ;;
  3-C-CODER|3-A-TESTER|3-B-TESTER) model=kimi-coding/k3.1-pro ;;
  3-D-TESTER)                    model=kimi-coding/k3 ;;
  3-D-CODER)                     model=alibaba-openai/qwen4-max ;;
  3-A-CODER|3-C-TESTER)          model=alibaba-openai/glm-5.4 ;;
  *-A-CODER|*-B-TESTER|*-D-CODER) model=kimi-coding/k3.1-pro ;;
  # Codex (GPT) hit its plan usage limit on 2026-12-22 (L13): its wave 2 roles moved to
  # the Alibaba token plan, keeping coder and tester of a team in different families.
  *-B-CODER)                     model=alibaba-openai/qwen4-max ;;
  *-A-TESTER|*-C-CODER|*-D-TESTER) model=alibaba-openai/glm-5.4 ;;
  *-C-TESTER|*-BUILDER)          model=deepseek/deepseek-flash ;;
  *) echo "no model for $TEAM-$ROLE in wave $wave" >&2; exit 2 ;;
esac

if (( wave >= 9 )); then
objective="You are the $role of team $team (wave $wave) in the Tochnog documentation factory. Working directory: $wt (branch port/$unit). \
Read odd/factory/RULES.md first and follow it, with the documentation overrides in your team file, then AGENTS.md, \
ProjectDocs/style/documentation-style.md, ProjectDocs/report/documentation-audit-2026-12-23.md, \
odd/tasks/docs-audit-gnu-style.md up to its Log, and odd/factory/$unit.md including its Log. This is round $round. \
Do the $role work for the unit in odd/factory/$unit.md, taking into account what earlier log entries report. \
Never run scripts/factory/gate.sh or scripts/factory/docs_gate.sh yourself: the orchestrator runs the gates and \
writes each report path into the team Log. Coder: write, commit, log. Tester: review the diff against the unit, \
the style guide and the source code; fix what you find or report it; give a verdict per acceptance criterion based \
on your own checks and the latest gate report in the Log. Builder: diagnose the failed gate report named in the Log. \
Never report a check as passing unless you ran it. There is no time limit on your run, but do not go silent: when \
the work is long, add a progress entry to the team Log. Always end with your work and your log entry committed on \
port/$unit and with the STATUS line the rules define."
else
objective="You are the $role of team $team (wave $wave) in the Tochnog C++ port factory. Working directory: $wt (branch port/$unit). \
Read odd/factory/RULES.md first and follow it exactly, then AGENTS.md, ProjectDocs/MODERNIZATION-MILESTONES.md Part 2, \
odd/tasks/cpp-port-factory.md up to its Log, and odd/factory/$unit.md including its Log. This is round $round. \
Do the $role work for the unit in odd/factory/$unit.md, taking into account what earlier log entries report. \
PROTOCOL OVERRIDE (newer than RULES.md): never run scripts/factory/gate.sh yourself. The orchestrator runs the \
gates outside the agents and writes each report path into the team Log; read the latest report named there. \
Coder: implement, commit, log. Tester: review and add tests, base your verdict on the latest gate report in the Log \
(if the Log names none, say so). Builder: diagnose the failed gate report named in the Log down to file and line. \
Never report a test as passing unless you ran it; the unit file says which compile checks you may run yourself. \
There is no time limit on your run, but do not go silent: when the work is long, add a progress entry to the team \
Log (what is done, what remains, your estimate). If much remains, commit what is finished and keep going; if little \
remains, finish it before committing. Always end with your work and your log entry committed on port/$unit \
and with the STATUS line the rules define."
fi

out="$FACTORY/artifacts/$id.jsonl"
cd "$wt"
rc=0
if [[ $model == agy/* ]]; then
  # Antigravity CLI (owner's Gemini plan, L23): pi cannot use the subscription.
  # One JSON object on stdout; a status other than SUCCESS is a failed run.
  agy -p "$objective" --output-format json --model "${model#agy/}" --dangerously-skip-permissions \
    > "$out" 2> "$FACTORY/logs/$id.stderr" || rc=$?
  if [[ $rc -eq 0 ]] && ! grep -q '"status":"SUCCESS"' "$out"; then rc=1; fi
else
  pi -p --mode json --no-session --model "$model" "$objective" > "$out" 2> "$FACTORY/logs/$id.stderr" || rc=$?
fi

"$here/account_run.sh" "$id" "$model" "$rc" "$out"
exit $rc
}

main "$@"
