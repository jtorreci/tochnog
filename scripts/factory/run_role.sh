#!/usr/bin/env bash
# Launch one factory role through PCC (odd/tasks/cpp-port-factory.md, T2).
#
#   scripts/factory/run_role.sh <team a|b|c|d> <role coder|tester|builder> [round]
#
# Runs the agent AGENT-<TEAM>-<ROLE> of PROFILE-TOCHNOG-FACTORY-PI (pi) or
# PROFILE-TOCHNOG-FACTORY-OC (opencode), in the
# team worktree, authorised to write files and commit on the team branch. Every
# run is billable and is recorded as a PCC receipt under
# $TN_FACTORY_DIR/receipts; the response is kept under $TN_FACTORY_DIR/artifacts.
set -euo pipefail

FACTORY=${TN_FACTORY_DIR:-$HOME/dev/tochnog-factory}
WORKTREES=${TN_WORKTREES_DIR:-$HOME/dev/tochnog-worktrees}
team=${1:?team a|b|c|d}
role=${2:?role coder|tester|builder}
round=${3:-1}
[[ $team =~ ^[abcd]$ ]] || { echo "team must be a, b, c or d" >&2; exit 2; }
[[ $role =~ ^(coder|tester|builder)$ ]] || { echo "role must be coder, tester or builder" >&2; exit 2; }
[[ $round =~ ^[0-9]+$ ]] || { echo "round must be a number" >&2; exit 2; }

wt="$WORKTREES/team-$team"
[[ -d $wt ]] || { echo "worktree $wt missing" >&2; exit 2; }
TEAM=${team^^}
ROLE=${role^^}
stamp=$(date +%Y%m%d%H%M%S)
id="TEAM$TEAM-$ROLE-R$round-$stamp"
mkdir -p "$FACTORY/receipts" "$FACTORY/artifacts" "$FACTORY/logs"

objective="You are the $role of team $team in the Tochnog C++ port factory. Working directory: $wt (branch port/team-$team). \
Read odd/factory/RULES.md first and follow it exactly, then AGENTS.md, ProjectDocs/MILESTONES_MIO.md Part 2, \
odd/tasks/cpp-port-factory.md up to its Log, and odd/factory/team-$team.md including its Log. This is round $round. \
Do the $role work for the unit in odd/factory/team-$team.md, taking into account what earlier log entries report. \
PROTOCOL OVERRIDE (newer than RULES.md): never run scripts/factory/gate.sh yourself. The orchestrator runs the \
gates outside the agents and writes each report path into the team Log; read the latest report named there. \
Coder: implement, commit, log. Tester: review and add tests, base your verdict on the latest gate report in the Log \
(if the Log names none, say so). Builder: diagnose the failed gate report named in the Log down to file and line. \
Commit your work and your log entry on port/team-$team, and end with the STATUS line the rules define."

# MiniMax-M4 is reachable only through opencode's coding plan; every other
# agent runs on pi (models tested 2026-12-22, odd/tasks/cpp-port-factory.md L6).
# PCC's opencode adapter passes --pure, which opencode 2.0.15 rejects
# ("Unrecognized flag: --pure", L8): those roles run opencode directly and keep
# the JSON event stream as their artifact, without a PCC receipt.
case "$TEAM-$ROLE" in
  C-TESTER|D-CODER)
    cd "$wt"
    out="$FACTORY/artifacts/$id.opencode.jsonl"
    rc=0
    opencode run --auto --format json --model minimax-coding-plan/MiniMax-M4 "$objective" > "$out" || rc=$?
    echo "{\"execution_id\": \"EXEC-$id\", \"runtime\": \"opencode\", \"pcc_receipt\": null, \"exit_code\": $rc, \"artifact\": \"$out\"}"
    exit $rc ;;
  *) profile=PROFILE-TOCHNOG-FACTORY-PI; runtime=pi ;;
esac

exec pcc execution run \
  --profile-id "$profile" --runtime "$runtime" --agent "AGENT-$TEAM-$ROLE" \
  --task-id "TASK-$id" --project tochnog --kind "$role" --objective "$objective" \
  --execution-id "EXEC-$id" --receipt-id "RECEIPT-$id" \
  --side-effect git_write --storage local --receipt-root "$FACTORY/receipts" \
  --artifact-root "$FACTORY/artifacts" --cwd "$wt" --confirm --json
