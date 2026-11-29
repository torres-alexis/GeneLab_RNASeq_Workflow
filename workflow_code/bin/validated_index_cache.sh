#!/usr/bin/env bash
set -euo pipefail

# Resource arguments after the recipe are deliberately excluded from identity.
# The recipe must create ./index; all index-affecting options belong in its text.
if (( $# < 6 )); then
    echo "Usage: validated_index_cache.sh STORE TOOL FASTA GTF RUNTIME RECIPE [RESOURCE_ARGS...]" >&2
    exit 2
fi
store=$1 tool=$2 fasta=$3 gtf=$4 runtime=$5 recipe=$6
shift 6
fail() { echo "Index cache: $*" >&2; exit 1; }
[[ -d "$store" ]] || fail "cache store is not a directory: $store"
[[ -s "$fasta" && -s "$gtf" && -s "$recipe" ]] || fail "missing FASTA, GTF, or build recipe"
[[ ! -e index && ! -L index ]] || fail "task output index already exists; refusing to overwrite it"
store=$(cd "$store" && pwd -P)
if command -v sha256sum >/dev/null 2>&1; then
    sha=(sha256sum)
elif command -v shasum >/dev/null 2>&1; then
    sha=(shasum -a 256)
else
    fail "SHA-256 support requires sha256sum or shasum"
fi
digest() { "${sha[@]}" < "$1" | cut -d ' ' -f 1; }
case "$tool" in
    star)
        executables=(STAR)
        version=$(STAR --version)
        ;;
    bowtie2)
        executables=(bowtie2-build bowtie2-build-s bowtie2-build-l)
        version=$(bowtie2-build --version)
        ;;
    rsem)
        executables=(rsem-prepare-reference rsem-extract-reference-transcripts rsem-synthesis-reference-transcripts rsem-preref)
        version=$(rsem-calculate-expression --version)
        ;;
    *) fail "unsupported index tool: $tool" ;;
esac
scratch=$(mktemp -d .index-cache.XXXXXX)
lock_owned=false
pending=''
cleanup() {
    [[ -z "$pending" ]] || rm -rf -- "$pending"
    if "$lock_owned"; then
        rm -f -- "$lock/owner"
        rmdir -- "$lock"
    fi
    rm -rf -- "$scratch"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
identity="$scratch/identity.txt"
fasta_hash=$(digest "$fasta") || fail "cannot hash FASTA: $fasta"
gtf_hash=$(digest "$gtf") || fail "cannot hash GTF: $gtf"
recipe_hash=$(digest "$recipe") || fail "cannot hash build recipe: $recipe"
validator_hash=$(digest "${BASH_SOURCE[0]}") || fail "cannot hash cache validator"
{
    printf 'schema=1\ntool=%s\nversion=%s\nruntime=%s\n' "$tool" "$version" "$runtime"
    printf 'fasta=%s\ngtf=%s\nrecipe=%s\nvalidator=%s\n' "$fasta_hash" "$gtf_hash" "$recipe_hash" "$validator_hash"
    for executable in "${executables[@]}"; do
        executable_path=$(command -v "$executable") || fail "missing builder: $executable"
        executable_hash=$(digest "$executable_path") || fail "cannot hash builder: $executable"
        printf '%s=%s\n' "$executable" "$executable_hash"
    done
    if [[ "$tool" == rsem ]]; then
        prepare_script=$(perl -MCwd=abs_path -e 'print abs_path($ARGV[0])' -- "$(command -v rsem-prepare-reference)")
        utils=$(perl -I "$(dirname "$prepare_script")" -Mrsem_perl_utils -e 'print $INC{"rsem_perl_utils.pm"}')
        [[ -s "$utils" ]] || fail "missing RSEM Perl utilities: $utils"
        utils_hash=$(digest "$utils") || fail "cannot hash RSEM Perl utilities"
        printf 'rsem_perl_utils=%s\n' "$utils_hash"
    fi
} > "$identity"
key=$(digest "$identity")
parent="$store/$tool"
entry="$parent/$key"
lock="$parent/.$key.lock"
mkdir -p -- "$parent"

# Reject links and require the files consumed by the downstream tool. The full
# inventory is hashed too, including extra files and permitted empty tables.
required_files() {
    local directory=$1 file prefix extension invalid_files
    [[ -d "$directory" && ! -L "$directory" ]] || return 1
    invalid_files=$(find "$directory" ! -type f ! -type d -print) || return 1
    [[ -z "$invalid_files" ]] || return 1
    case "$tool" in
        star)
            for file in Genome SA SAindex chrName.txt chrLength.txt chrStart.txt chrNameLength.txt genomeParameters.txt geneInfo.tab transcriptInfo.tab exonInfo.tab exonGeTrInfo.tab; do
                [[ -f "$directory/$file" && -s "$directory/$file" ]] || return 1
            done
            ;;
        bowtie2)
            # ALIGN_BOWTIE2 currently discovers small (.bt2) indexes only.
            for file in 1 2 3 4 rev.1 rev.2; do
                [[ -f "$directory/reference.$file.bt2" && -s "$directory/reference.$file.bt2" ]] || return 1
            done
            ;;
        rsem)
            local prefixes=("$directory"/*.grp)
            [[ ${#prefixes[@]} == 1 && -s "${prefixes[0]}" ]] || return 1
            prefix=${prefixes[0]%.grp}
            for extension in grp ti seq idx.fa n2g.idx.fa transcripts.fa chrlist; do
                [[ -f "$prefix.$extension" && -s "$prefix.$extension" ]] || return 1
            done
            ;;
    esac
}
inventory() {
    (cd "$1" && find . -type f -print0 | LC_ALL=C sort -z | while IFS= read -r -d '' file; do
        "${sha[@]}" "$file" || exit 1
    done)
}
validate_entry() {
    [[ -d "$entry" && ! -L "$entry" ]] || return 1
    [[ ! -L "$entry/identity.txt" && ! -L "$entry/files.sha256" ]] || return 1
    [[ -s "$entry/identity.txt" && -s "$entry/files.sha256" ]] || return 1
    cmp -s "$identity" "$entry/identity.txt" || return 1
    required_files "$entry/index" || return 1
    inventory "$entry/index" > "$scratch/current.sha256" || return 1
    cmp -s "$entry/files.sha256" "$scratch/current.sha256"
}
if [[ -e "$entry" || -L "$entry" ]]; then
    validate_entry || fail "invalid or changed cache entry: $entry; preserved for inspection, not reused"
    ln -s -- "$entry/index" index
    echo "Index cache HIT: $entry"
    exit 0
fi
# An atomic directory lock also works in the pinned RSEM image, without flock.
# Never guess whether a lock is stale or delete another writer's lock.
if ! mkdir -- "$lock" 2>/dev/null; then
    fail "cache is locked: $lock; another builder may be active or interrupted. Retry after it finishes; inspect ownership before removing a stale lock"
fi
lock_owned=true
printf 'host=%s\npid=%s\n' "$(hostname)" "$$" > "$lock/owner"
# Another writer may have published between the initial lookup and our lock.
if [[ -e "$entry" || -L "$entry" ]]; then
    validate_entry || fail "invalid or changed cache entry: $entry; preserved for inspection, not reused"
    ln -s -- "$entry/index" index
    echo "Index cache HIT: $entry"
    exit 0
fi
echo "Index cache BUILD: $entry"
bash "$recipe" "$@"
required_files index || fail "build did not produce a complete $tool index; nothing published"
pending=$(mktemp -d "$parent/.build-$key.XXXXXX")
cp -R -- index "$pending/index"
cp -- "$identity" "$pending/identity.txt"
inventory index > "$pending/files.sha256"
required_files "$pending/index" || fail "incomplete copy; nothing published"
inventory "$pending/index" > "$scratch/copied.sha256"
cmp -s "$pending/files.sha256" "$scratch/copied.sha256" || fail "copy checksum mismatch; nothing published"
# Inputs must remain unchanged throughout the build.
[[ "fasta=$(digest "$fasta")" == "$(grep '^fasta=' "$identity")" ]] || fail "FASTA changed during build; nothing published"
[[ "gtf=$(digest "$gtf")" == "$(grep '^gtf=' "$identity")" ]] || fail "GTF changed during build; nothing published"
mv -- "$pending" "$entry"
pending=''
rm -rf -- index
ln -s -- "$entry/index" index
echo "Index cache READY: $entry"
