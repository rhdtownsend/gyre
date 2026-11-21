#!/bin/bash
#
# Create a source tarball of GYRE, including the ForUM submodule.
# (GitHub's automatically generated source archives leave submodules
# out.)
#
# Usage:
#
#   tools/release/make-tarball.sh [TREEISH [NAME]]
#
# TREEISH is the commit, tag or branch to archive (default: HEAD).
# NAME is the name of the top-level folder in the tarball, and of the
# tarball itself; it defaults to gyre-X.Y when TREEISH is a tag vX.Y,
# and to gyre-dev otherwise. The tarball NAME.tar.gz is written to the
# current directory.
#
# Files and folders marked export-ignore in .gitattributes are left
# out of the tarball. Submodules are archived at the commit recorded
# in TREEISH, regardless of what is checked out.

set -euo pipefail

treeish=${1:-HEAD}

if [[ $# -ge 2 ]]; then
    name=$2
elif [[ $treeish =~ ^v[0-9] ]]; then
    name=gyre-${treeish#v}
else
    name=gyre-dev
fi

out=$PWD/$name.tar.gz
top=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

cd "$top"

# Extract the superproject into a staging folder

mkdir "$tmp/$name"
git archive "$treeish" | tar -xf - -C "$tmp/$name"

# Add each submodule, at the commit recorded in TREEISH

git ls-tree -r "$treeish" | awk '$2 == "commit" {print $3, $4}' | \
    while read -r commit path; do
        mkdir -p "$tmp/$name/$path"
        git -C "$path" archive "$commit" | tar -xf - -C "$tmp/$name/$path"
    done

# Create the tarball (COPYFILE_DISABLE stops macOS tar adding ._*
# metadata files)

COPYFILE_DISABLE=1 tar -cf - -C "$tmp" "$name" | gzip -9 > "$out"

echo "Created $out"
