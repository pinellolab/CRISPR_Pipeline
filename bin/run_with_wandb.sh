#!/usr/bin/env bash
# Run Nextflow with the canonical local execution dashboard and optional W&B upload.
set -Eeuo pipefail

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export WANDB_DASHBOARD_RENDERER_REVISION="$(git -C "$PIPELINE_DIR" rev-parse HEAD 2>/dev/null || echo unknown)"
PYTHON_BIN="${WANDB_PYTHON:-python}"
RUN_NAME="${WANDB_RUN_NAME:-crispr_$(date -u +%Y%m%dT%H%M%SZ)}"
RUN_ID="${WANDB_SOURCE_RUN_ID:-$(date -u +%Y%m%dT%H%M%SZ)-$$}"
STATE_DIR="${WANDB_STATE_DIR:-$PWD/.wandb_telemetry/$RUN_ID}"
WANDB_ENABLED="${WANDB_ENABLED:-true}"
case "${WANDB_ENABLED,,}" in
  1|true|yes) WANDB_ENABLED=true ;;
  0|false|no) WANDB_ENABLED=false ;;
  *) echo "WANDB_ENABLED must be true or false" >&2; exit 2 ;;
esac
OUTDIR="${WANDB_OUTDIR:-}"
WANDB_SERIES_ID="${WANDB_RUN_ID:-$(printf '%s' "$RUN_NAME" | sha256sum | cut -c1-20)}"
TRACE_FILE="$STATE_DIR/nextflow_trace.tsv"
NEXTFLOW_LOG="$STATE_DIR/nextflow.log"
STATUS_FILE="$STATE_DIR/status.json"
DASHBOARD_HTML="$STATE_DIR/pipeline_execution.html"

mkdir -p "$STATE_DIR"
printf '{"status":"running"}\n' > "$STATUS_FILE"
[[ $# -ge 2 && "$(basename "$1")" == "nextflow" ]] || {
  echo "usage: WANDB_OUTDIR=... run_with_wandb.sh nextflow run <pipeline> [options]" >&2
  exit 2
}

NEXTFLOW_BIN="$1"
shift
HAS_RUN=false
for argument in "$@"; do
  [[ "$argument" == "run" ]] && HAS_RUN=true
done
[[ "$HAS_RUN" == "true" ]] || {
  echo "run_with_wandb.sh requires a Nextflow run command" >&2
  exit 2
}

MONITOR_PID=""
[[ -n "$OUTDIR" ]] || { echo "Set WANDB_OUTDIR to the Nextflow output directory" >&2; exit 2; }
"$PYTHON_BIN" "$PIPELINE_DIR/bin/wandb_html_monitor.py" \
    --project "${WANDB_PROJECT:-crispr-pipeline}" \
    --entity "${WANDB_ENTITY:-}" \
    --token-env "${WANDB_TOKEN_ENV:-WB_IGVF}" \
    --run-name "$RUN_NAME" --source-run-id "$RUN_ID" \
    --wandb-run-id "$WANDB_SERIES_ID" \
    --replace-run "${WANDB_REPLACE_RUN:-true}" \
    --publish-live-html "${WANDB_PUBLISH_LIVE_HTML:-true}" \
    --upload "$WANDB_ENABLED" \
    --outdir "$OUTDIR" --trace "$TRACE_FILE" --nextflow-log "$NEXTFLOW_LOG" \
    --status-file "$STATUS_FILE" --dashboard-html "$DASHBOARD_HTML" \
    --poll-seconds "${WANDB_POLL_SECONDS:-30}" \
    --max-total-bytes "${WANDB_MAX_BYTES:-2000000000}" \
    --max-final-html-bytes "${WANDB_MAX_FINAL_HTML_BYTES:-100000000}" \
    --max-image-bytes "${WANDB_MAX_IMAGE_BYTES:-38000000}" &
MONITOR_PID=$!

write_status() {
  local status="$1"
  local exit_code="$2"
  printf '{"status":"%s","exit_code":%s}\n' "$status" "$exit_code" > "$STATUS_FILE"
}

finish_monitor() {
  local wrapper_exit=$?
  if [[ ! -f "$STATUS_FILE" ]] || grep -q '"status":"running"' "$STATUS_FILE"; then
    write_status interrupted "$wrapper_exit"
  fi
  if [[ -n "$MONITOR_PID" ]]; then
    wait "$MONITOR_PID" || echo "WARN: W&B HTML telemetry stopped; Nextflow exit code is unchanged" >&2
  fi
}
trap finish_monitor EXIT

CONFIG_ARGS=()
if [[ "$WANDB_ENABLED" == true ]]; then
  CONFIG_ARGS=(-c "$PIPELINE_DIR/conf/wandb.config")
fi
set +e
"$NEXTFLOW_BIN" -log "$NEXTFLOW_LOG" ${CONFIG_ARGS[@]+"${CONFIG_ARGS[@]}"} "$@" -with-trace "$TRACE_FILE"
NEXTFLOW_EXIT=$?
set -e

RUN_STATUS=failed
[[ "$NEXTFLOW_EXIT" -eq 0 ]] && RUN_STATUS=completed
write_status "$RUN_STATUS" "$NEXTFLOW_EXIT"

if [[ -n "$MONITOR_PID" ]]; then
  wait "$MONITOR_PID" || true
fi
trap - EXIT
exit "$NEXTFLOW_EXIT"
