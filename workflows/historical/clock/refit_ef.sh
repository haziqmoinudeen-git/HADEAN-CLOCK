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
mkdir -p runs/EF_cod
run_model() (
mkdir "$base/$1"
cd "$base/$1"
ln -s "$D"/tmp0001.{trees,txt} .
matrix="$p/software/LUCA-divtimes/01_PAML/00_CODEML/control_files/lg.dat"
if [[ $1 = wag ]]; then matrix=$p/software/paml/dat/wag.dat; fi
ln -s "$matrix" matrix
sed -e 's/^aaRatefile.*/aaRatefile = matrix/' -e 's/getSE = 2/getSE = 0/' "$D/tmp0001.ctl" > fit.ctl
if [[ $1 = LGconstant ]]; then sed -i 's/fix_alpha = 0/fix_alpha = 1/;s/alpha = 0.5/alpha = 0/' fit.ctl; fi
/usr/bin/time -f "$1\t127731\t%e\t%U\t%S\t%M\t%x" -o stats ../codeml fit.ctl >log 2>&1 || :
out=$p/runs/EF_cod/$1
mkdir -p "$out"
cp fit.ctl tmp0001.out stats "$out"
tail -c 2000 log > "$out/tail.log"
printf '%s\t%s\n' "$(cat stats)" "$(du -sb .|cut -f1)" >> "$p/results/EF_refit_resources.tsv"
)
printf 'configuration\tseed\twall_s\tuser_s\tsystem_s\tpeak_KiB\texit\twork_bytes\n' > results/EF_refit_resources.tsv
for fit in lg wag LGconstant;do run_model "$fit" & done
wait
