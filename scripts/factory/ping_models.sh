#!/usr/bin/env bash
# Ping models with a one-line prompt and no tools (odd/tasks/cpp-port-factory.md L6).
#
#   scripts/factory/ping_models.sh [runtime:provider/model ...]
#
# runtime is pi or oc (opencode). Without arguments it pings the models that
# failed on 2026-12-22. Prints one line per model: OK, or FAIL with the end of
# the error message. Each ping is a real (tiny) request to the provider.
set -uo pipefail
models=("$@")
if [[ ${#models[@]} -eq 0 ]]; then
  models=(
    pi:qwen-token-plan/qwen3.8-max
    pi:alibaba-openai/qwen3.8-max
    oc:alibaba-token-plan/qwen3.8-max
    oc:alibaba-token-plan/kimi-k3.1-pro
    oc:alibaba-token-plan/deepseek-v4.1-flash
    pi:google/gemini-3.1-pro-preview
    oc:google/gemini-3.1-pro-preview
    pi:zai/glm-5-turbo
    oc:zhipuai-coding-plan/glm-5.3
    pi:minimax/MiniMax-M3
    pi:openai/gpt-5.5
    oc:openai/gpt-5.5
  )
fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
i=0
for spec in "${models[@]}"; do
  rt=${spec%%:*}; m=${spec#*:}; i=$((i+1))
  (
    if [[ $rt == pi ]]; then
      timeout 180 pi -p --no-session --no-tools --model "$m" "Reply with exactly: OK" > "$tmp/$i.out" 2> "$tmp/$i.err"
    else
      timeout 180 opencode run -m "$m" "Reply with exactly: OK" > "$tmp/$i.out" 2> "$tmp/$i.err"
    fi
    rc=$?
    if [[ $rc -eq 0 ]] && grep -q OK "$tmp/$i.out"; then
      echo "OK    $spec"
    else
      echo "FAIL  $spec (rc $rc): $(tail -c 200 "$tmp/$i.err" | tr '\n' ' ' | sed 's/\x1b\[[0-9;]*m//g')"
    fi
  ) &
done
wait
