#!/bin/bash
# Start: ./run.sh   (Headless-Smoke-Test: ./run.sh --smoke)
cd "$(dirname "$0")"
exec python3 -m blackhole.app "$@"
