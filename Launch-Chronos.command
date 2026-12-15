#!/bin/zsh
set -eu
cd "$(dirname "$0")"
address="http://127.0.0.1:18736"
mkdir -p work/chronos-m
if ! curl -fsS --max-time 2 "$address/api/status" >/dev/null 2>&1; then
  nohup work/env/bin/python -B outputs/Chronos-M/server.py </dev/null >>work/chronos-m/server.log 2>&1 &!
  for step in {1..40}; do
    if curl -fsS --max-time 2 "$address/api/status" >/dev/null 2>&1; then break; fi
    sleep 0.25
  done
fi
if curl -fsS --max-time 3 "$address/api/status" >/dev/null 2>&1; then
  open "$address"
else
  echo "Server failed to start. See work/chronos-m/server.log"
  exit 1
fi
