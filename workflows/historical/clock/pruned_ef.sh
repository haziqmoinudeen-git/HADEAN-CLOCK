#!/bin/bash
set -eu
p=$PWD
base=$(mktemp -d "${TMPDIR:-/tmp}/ef.XXXXXX")
echo "$base"
trap 'rm -r -- "$base"' EXIT
D=$p/software/LUCA-divtimes/01_PAML/01_CODEML/out_CODEML/Hessian_part/2/prepare_codeml
src=$p/software/paml/src
sed 's/SetSeed(-1, 0);/SetSeed(127731, 0);/' "$src/codeml.c" > "$base/codeml.c"
gcc -O3 -I"$src" "$base/codeml.c" "$src/tools.o" -lm -o "$base/codeml"
dest=$p/runs/EF_pruned
mkdir -p "$dest"
cd "$base"
export PATH="$base:$src:$PATH"
ln -s "$p/runs/checked/EF/lg" lg
ln -s "$p/runs/checked/EF/tree" tree
awk 'BEGIN{print "197 232"} NR>1 && $2~/[A-Z]/{print $1"  "$2}' "$p/runs/checked/EF/aln" > aln
sed -e 's/usedata = 2 .*/usedata = 3/' -e 's/clock = 2$/clock = 1/' "$p/runs/checked/EF/run.ctl" > prep.ctl
cp "$p/runs/checked/EF/run.ctl" sample.ctl
for stage in prep sample; do
 /usr/bin/time -f "%e\t%U\t%S\t%M\t%x" -o "$stage.time" mcmctree "$stage.ctl" > "$stage.log" 2>&1 || { tail "$stage.log";exit 1; }
 cp "$stage."{ctl,time,log} "$dest/"
 if [[ $stage = prep ]];then
  cp tmp0001.{out,ctl,trees} aln out.BV "$dest/"
  ln -s out.BV bv
 fi
done
gzip -c mcmc.txt > "$dest/mcmc.txt.gz"
