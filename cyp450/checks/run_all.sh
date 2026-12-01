#!/usr/bin/env bash
# Run every single-genome check on one CYP GFF (named <STEM>.gff).
# all/ and subset/ run on every genome (subset checks print INFO for genomes
# they have no reference for); drosophila_melanogaster/ only when the stem is DROSOPHILA_MELANOGASTER.
#   checks/run_all.sh [--quick | --slow] /fly-data/species/DROSOPHILA_MELANOGASTER/cypome-via-proteome/DROSOPHILA_MELANOGASTER.gff
# Quick checks sit in <group>/, slow ones (phmmer, ~2 min each) in <group>/slow/.
# Default runs both; --quick only the quick ones, --slow only the slow ones.
# Exit status = number of FAILed checks.
#
# Each check prints its own [PASS]/[FAIL]/[INFO] block and exits 1 only on
# FAIL (lib.report), so counting non-zero exits counts failures. INFO never
# counts. Checks run one after another so their output stays in file order.
speeds="quick slow"
case $1 in --quick) speeds=quick; shift ;; --slow) speeds=slow; shift ;; esac
gff=$1; here=$(dirname "$(readlink -f "$0")"); fails=0
# Same stem rule as lib.stem_of: the part of the file name before the first dot.
stem=$(basename "$gff"); stem=${stem%%.*}
dirs="all subset"
# drosophila_melanogaster/ checks score against FlyBase, which only exists for melanogaster.
[ "$stem" = DROSOPHILA_MELANOGASTER ] && dirs="$dirs drosophila_melanogaster"
for speed in $speeds; do
  for d in $dirs; do
    [ "$speed" = slow ] && d=$d/slow
    for c in "$here"/$d/*.py; do
      [ -e "$c" ] || continue   # this group has no checks of this speed
      # cross_method compares two GFFs, so it is run by hand.
      [ "$(basename "$c" .py)" = cross_method ] && continue
      python3 "$c" "$gff" || fails=$((fails + 1))
    done
  done
done
echo "== $fails failed"
exit $fails
