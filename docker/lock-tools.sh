#!/usr/bin/env bash
# Regenerate the explicit conda lock files of the external aligners.
# usage: docker/lock-tools.sh [spec...]
set -euo pipefail
cd "$(dirname "$0")"

specs=("$@")
[ "${#specs[@]}" -gt 0 ] || specs=(blast=2.17.0 bowtie=1.3.1 samtools=1.25)
image=$(sed -n 's/^FROM \(mambaorg[^ ]*\).*/\1/p' ../Dockerfile)

for platform in linux-64 linux-aarch64; do
    {
        echo "# ${specs[*]} for ${platform}; regenerate with docker/lock-tools.sh"
        echo "@EXPLICIT"
        docker run --rm "$image" micromamba create --yes --quiet --dry-run --json --name tools \
            --platform "$platform" --strict-channel-priority \
            --channel conda-forge --channel bioconda "${specs[@]}" |
            python3 -c 'import json, sys
for package in json.load(sys.stdin)["actions"]["LINK"]:
    print(package["url"] + "#" + package["md5"])'
    } >"tools-${platform}.lock.tmp"
    mv "tools-${platform}.lock.tmp" "tools-${platform}.lock"
done
