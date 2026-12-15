#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
./ani.sh
Rscript --vanilla breadth.R candidates.zip
Rscript --vanilla sensitivity.R
Rscript --vanilla supplement.R
Rscript --vanilla tree.R
Rscript --vanilla legends.R
pdfunite S{1..10}.pdf Supplement.pdf
pdfunite Figure-7.pdf Supplement.pdf Complete.pdf
pdfunite Complete.pdf Legends.pdf Review.pdf
test "$(pdfinfo Complete.pdf | awk '/^Pages:/{print $2}')" = 11
test "$(pdfinfo Legends.pdf | awk '/^Pages:/{print $2}')" = 4
test "$(pdfinfo Review.pdf | awk '/^Pages:/{print $2}')" = 15
