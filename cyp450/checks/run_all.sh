#!/usr/bin/env bash
# Run every single-genome check on one CYP GFF (named <STEM>.gff).
# all/ and subset/ run on every genome (subset checks print INFO for genomes
# they have no reference for); drosophila_melanogaster/ only when the stem is DROSOPHILA_MELANOGASTER.
#   checks/run_all.sh /fly-data/DROSOPHILA_MELANOGASTER/cypome/DROSOPHILA_MELANOGASTER.gff
# Exit status = number of FAILed checks.
#
# Each check prints its own [PASS]/[FAIL]/[INFO] block and exits 1 only on
# FAIL (lib.report), so counting non-zero exits counts failures. INFO never
# counts. Checks run one after another so their output stays in file order.
gff=$1; here=$(dirname "$(readlink -f "$0")"); fails=0
# Same stem rule as lib.stem_of: the part of the file name before the first dot.
stem=$(basename "$gff"); stem=${stem%%.*}
dirs="all subset"
# drosophila_melanogaster/ checks score against FlyBase, which only exists for melanogaster.
[ "$stem" = DROSOPHILA_MELANOGASTER ] && dirs="$dirs drosophila_melanogaster"
for d in $dirs; do
  for c in "$here"/$d/*.py; do
    # cross_method compares two GFFs, so it is run by hand.
    [ "$(basename "$c" .py)" = cross_method ] && continue
    python3 "$c" "$gff" || fails=$((fails + 1))
  done
done
echo "== $fails failed"
exit $fails
