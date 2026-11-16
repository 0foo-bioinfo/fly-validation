#!/usr/bin/env bash
# Run every single-genome check on one CYP GFF (named <STEM>.gff).
# The dmel_* checks run only when the stem is DROSOPHILA_MELANOGASTER.
#   ./run_all.sh /data/cypome/via-proteome/gff/DROSOPHILA_MELANOGASTER.gff
# Exit status = number of FAILed checks.
#
# Each check prints its own [PASS]/[FAIL]/[INFO] block and exits 1 only on
# FAIL (lib.report), so counting non-zero exits counts failures. INFO never
# counts. Checks run one after another so their output stays in file order.
gff=$1; here=$(dirname "$(readlink -f "$0")"); fails=0
# Same stem rule as lib.stem_of: the part of the file name before the first dot.
stem=$(basename "$gff"); stem=${stem%%.*}
for c in "$here"/checks/*.py; do
  n=$(basename "$c" .py)
  # cross_method compares two GFFs, so it is run by hand.
  # dmel_* checks score against FlyBase, which only exists for melanogaster.
  case $n in cross_method) continue;; dmel_*) [ "$stem" = DROSOPHILA_MELANOGASTER ] || continue;; esac
  python3 "$c" "$gff" || fails=$((fails + 1))
done
echo "== $fails failed"
exit $fails
