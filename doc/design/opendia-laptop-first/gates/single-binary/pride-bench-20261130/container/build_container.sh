#!/usr/bin/env bash
# OpenDIA container for the PRIDE benchmark: the evshare tools image (with .NET for Thermo .raw) plus the OpenDIA
# binary built from the PR stack head (pr/opendia-06-doc-cleanup), lib/ and the PeptDeep models.
set -euo pipefail
here=$HOME/.jcode/scratch/pridebench/container
name=opendia-bench-20261130
repo=/home/singjc/Documents/github/OpenMS-r1-sparse-experiment
build=/home/singjc/Documents/github/OpenMS-r1-full-ninja-build
cd "$here"
test ! -e "$name.sif"
test -z "$(git -C "$repo" status --porcelain -- src/topp/OpenDIA src/openms)"
git -C "$repo" rev-parse HEAD > source_commit.txt
sha256sum "$build/bin/OpenDIA" > binary.sha256
rm -rf lib models && mkdir -p models
cp "$build/bin/OpenDIA" OpenDIA
cp "$build/bin/FileConverter" FileConverter
cp -a "$build/lib" lib
cp "$build"/share/OpenMS/models/peptdeep_*_dynamic.onnx models/
sha256sum models/* > models.sha256
cat > Dockerfile <<EOD
FROM opendia-evshare-20261126:tools
COPY OpenDIA $build/bin/OpenDIA
COPY FileConverter $build/bin/FileConverter
COPY lib/ $build/lib/
COPY models/ $build/share/OpenMS/models/
EOD
docker build -t "$name:tools" .
docker run --rm "$name:tools" bash -c 'set -euo pipefail; sha256sum "$(which OpenDIA)"; OpenDIA --help 2>&1 | grep -c -- "-fasta "; FileConverter --help 2>&1 | grep -m1 Converts || true' > image_check.txt
grep -q "^$(cut -d' ' -f1 binary.sha256) " image_check.txt
singularity build "$name.sif" "docker-daemon://$name:tools" > sif_build.log 2>&1
sha256sum "$name.sif" > container.sha256
singularity exec --cleanenv "$name.sif" bash -c 'sha256sum "$(which OpenDIA)"' > sif_binary.sha256
grep -q "^$(cut -d' ' -f1 binary.sha256) " sif_binary.sha256
rm -rf lib OpenDIA FileConverter
cat source_commit.txt binary.sha256 container.sha256
