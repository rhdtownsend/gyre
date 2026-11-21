#!/bin/bash
#
# Update the copyright notices in GYRE's source files, so that they
# read 'Copyright 2013-YEAR'. YEAR defaults to the current year.
#
# Usage:
#
#   tools/release/fix_copyrights.sh [YEAR]
#
# Only files tracked by git below src/ are changed; the ForUM
# submodule (src/forum) is left alone.

set -euo pipefail

year=${1:-$(date +%Y)}

if [[ ! $year =~ ^[0-9]{4}$ ]]; then
    echo "Usage: $0 [YEAR]" >&2
    exit 1
fi

cd "$(git -C "$(dirname "$0")" rev-parse --show-toplevel)"

tmp=$(mktemp)
trap 'rm -f "$tmp"' EXIT

# Use awk (writing to a temporary file) rather than sed -i, whose
# syntax differs between macOS and GNU/Linux. Interval expressions
# like [0-9]{4} aren't supported by every awk, so the digits are
# spelled out. Symbolic links are skipped, so that their targets are
# only processed once.

D='[0-9][0-9][0-9][0-9]'

git ls-files -z -- src ':!src/forum' | \
    while IFS= read -r -d '' f; do
        if [[ -f $f && ! -L $f ]] && grep -q "Copyright $D" "$f"; then
            awk -v year="$year" -v d="$D" '
                {
                    gsub("Copyright " d "-" d, "Copyright 2013-" year)
                    gsub("Copyright " d " ", "Copyright 2013-" year " ")
                    print
                }' "$f" > "$tmp"
            if ! cmp -s "$tmp" "$f"; then
                echo "$f"
                cat "$tmp" > "$f"
            fi
        fi
    done
