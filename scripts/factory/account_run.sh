#!/usr/bin/env bash
# Sum the tokens and cost pi (or agy) reported in one run's JSON event stream and append
# a row to $TN_FACTORY_DIR/budget.tsv (odd/tasks/cpp-port-factory.md, Budget).
#
#   scripts/factory/account_run.sh <id> <model> <exit-code> <artifact.jsonl>
#
# Also used to backfill a run whose launcher died before accounting.
set -euo pipefail
FACTORY=${TN_FACTORY_DIR:-$HOME/dev/tochnog-factory}
id=${1:?id}; model=${2:?model}; rc=${3:?exit code}; out=${4:?artifact}
summary=$(python3 - "$out" <<'PY'
import json, sys
tokens = cost = 0.0
messages = 0
for line in open(sys.argv[1], errors='replace'):
    try:
        e = json.loads(line)
    except ValueError:
        continue
    if 'status' in e and isinstance(e.get('usage'), dict):
        # agy (Antigravity) print-mode result: plan quota, no per-token price
        tokens += e['usage'].get('total_tokens') or 0
        messages += e.get('num_turns') or 0
        continue
    m = e.get('message') or {}
    if e.get('type') == 'message_end' and m.get('role') == 'assistant':
        u = m.get('usage') or {}
        tokens += u.get('totalTokens') or 0
        cost += (u.get('cost') or {}).get('total') or 0
        messages += 1
print(f"{int(tokens)}\t{cost:.6f}\t{messages}")
PY
)
IFS=$'\t' read -r tokens cost messages <<< "$summary"
[[ -f $FACTORY/budget.tsv ]] || printf "date\tid\tmodel\texit\ttokens\tcost_usd\tmessages\n" > "$FACTORY/budget.tsv"
printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$(date -Is)" "$id" "$model" "$rc" "$tokens" "$cost" "$messages" >> "$FACTORY/budget.tsv"
echo "{\"id\": \"$id\", \"model\": \"$model\", \"exit_code\": $rc, \"tokens\": $tokens, \"cost_usd\": $cost, \"artifact\": \"$out\"}"
