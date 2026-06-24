#!/usr/bin/env bash
# ============================================================
# Common helper functions for Bash scripts
# ============================================================

set -euo pipefail

get_yaml_value() {
  local yaml_file="$1"
  local key="$2"
  python - "$yaml_file" "$key" <<'PY'
import sys, yaml
path, key = sys.argv[1], sys.argv[2]
with open(path, "r", encoding="utf-8") as f:
    cfg = yaml.safe_load(f)
value = cfg
for part in key.split("."):
    value = value[part]
print(value)
PY
}

make_dir() {
  mkdir -p "$1"
}
