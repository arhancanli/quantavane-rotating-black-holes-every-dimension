#!/bin/sh
# Runs all programs and checks the result lines. Exit code 1 if anything is wrong. Needs Python 3 only.
cd "$(dirname "$0")/programs" || exit 1
PY=${PYTHON:-python3}
OUT=$(for a in "check_identities.py" "check_identities.py control" "check_linearised.py" "check_linearised.py control" "check_linearised.py control2"; do $PY $a; done)
echo "$OUT"
[ "$(echo "$OUT" | grep -c '^RESULT')" -eq 5 ] && [ "$(echo "$OUT" | grep -c '^RESULT.*PASSED$')" -eq 5 ] && { echo "ALL PASSED"; exit 0; }
echo "SOMETHING IS WRONG"; exit 1
