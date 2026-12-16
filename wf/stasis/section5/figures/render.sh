#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
./ani.sh
Rscript --vanilla breadth.R candidates.zip
Rscript --vanilla sensitivity.R
Rscript --vanilla supplement.R
Rscript --vanilla tree.R
bash recruitment-test.sh
Rscript --vanilla legends.R
pdfunite S{1..11}.pdf Supplement.pdf
pdfunite Figure-7.pdf Supplement.pdf Complete.pdf
pdfunite Complete.pdf Legends.pdf Review.pdf
test "$(pdfinfo Complete.pdf | awk '/^Pages:/{print $2}')" = 12
test "$(pdfinfo Legends.pdf | awk '/^Pages:/{print $2}')" = 5
test "$(pdfinfo Review.pdf | awk '/^Pages:/{print $2}')" = 17
