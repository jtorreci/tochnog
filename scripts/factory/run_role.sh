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

FACTORY=${TN_FACTORY_DIR:-$HOME/dev/tochnog-factory}
WORKTREES=${TN_WORKTREES_DIR:-$HOME/dev/tochnog-worktrees}
team=${1:?team a|b|c|d}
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
case "$TEAM-$ROLE" in
  A-CODER|B-TESTER|D-CODER) model=kimi-coding/k3.1-pro ;;
  # Codex (GPT) hit its plan usage limit on 2026-12-22 (L13): its roles moved to the
  # Alibaba token plan, keeping coder and tester of a team in different families.
  B-CODER)                  model=alibaba-openai/qwen4-max ;;
  A-TESTER|C-CODER|D-TESTER) model=alibaba-openai/glm-5.4 ;;
  C-TESTER|*-BUILDER)       model=deepseek/deepseek-flash ;;
  *) echo "no model for $TEAM-$ROLE" >&2; exit 2 ;;
esac

objective="You are the $role of team $team (wave $wave) in the Tochnog C++ port factory. Working directory: $wt (branch port/$unit). \
Read odd/factory/RULES.md first and follow it exactly, then AGENTS.md, ProjectDocs/MILESTONES_MIO.md Part 2, \
odd/tasks/cpp-port-factory.md up to its Log, and odd/factory/$unit.md including its Log. This is round $round. \
Do the $role work for the unit in odd/factory/$unit.md, taking into account what earlier log entries report. \
PROTOCOL OVERRIDE (newer than RULES.md): never run scripts/factory/gate.sh yourself. The orchestrator runs the \
gates outside the agents and writes each report path into the team Log; read the latest report named there. \
Coder: implement, commit, log. Tester: review and add tests, base your verdict on the latest gate report in the Log \
(if the Log names none, say so). Builder: diagnose the failed gate report named in the Log down to file and line. \
There is no time limit on your run, but do not go silent: when the work is long, add a progress entry to the team \
Log (what is done, what remains, your estimate). If much remains, commit what is finished and keep going; if little \
remains, finish it before committing. Always end with your work and your log entry committed on port/$unit \
and with the STATUS line the rules define."

out="$FACTORY/artifacts/$id.jsonl"
cd "$wt"
rc=0
pi -p --mode json --no-session --model "$model" "$objective" > "$out" 2> "$FACTORY/logs/$id.stderr" || rc=$?

summary=$(python3 - "$out" <<'EOF'
import json, sys
tokens = cost = 0.0
messages = 0
for line in open(sys.argv[1], errors='replace'):
    try:
        e = json.loads(line)
    except ValueError:
        continue
    m = e.get('message') or {}
    if e.get('type') == 'message_end' and m.get('role') == 'assistant':
        u = m.get('usage') or {}
        tokens += u.get('totalTokens') or 0
        cost += (u.get('cost') or {}).get('total') or 0
        messages += 1
print(f"{int(tokens)}\t{cost:.6f}\t{messages}")
EOF
)
IFS=$'\t' read -r tokens cost messages <<< "$summary"
[[ -f $FACTORY/budget.tsv ]] || printf "date\tid\tmodel\texit\ttokens\tcost_usd\tmessages\n" > "$FACTORY/budget.tsv"
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$(date -Is)" "$id" "$model" "$rc" "$tokens" "$cost" "$messages" >> "$FACTORY/budget.tsv"
echo "{\"id\": \"$id\", \"model\": \"$model\", \"exit_code\": $rc, \"tokens\": $tokens, \"cost_usd\": $cost, \"artifact\": \"$out\"}"
exit $rc
