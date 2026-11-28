#!/usr/bin/env bash
set -euo pipefail
package=$1
executable=$(command -v "$2")
prefix=$(cd "$(dirname "$executable")/.." && pwd)
version=''
for record in "$prefix/conda-meta/$package-"*.json; do
    [[ -f "$record" ]] || continue
    name=$(sed -n 's/^[[:space:]]*"name": "\([^"]*\)".*/\1/p' "$record")
    [[ "$name" == "$package" ]] || continue
    candidate=$(sed -n 's/^[[:space:]]*"version": "\([^"]*\)".*/\1/p' "$record")
    [[ -n "$candidate" && -z "$version" ]] || { echo "Ambiguous metadata for $package" >&2; exit 1; }
    version=$candidate
done
if [[ -z "$version" ]]; then
    echo "No installed package metadata for $executable; reporting unknown" >&2
    version=unknown
fi
printf '%s\n' "$version"
