#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
case "$1" in
O) raw=48138051d5a42b9c562197f9d84bb4ee13f9f376f0ba822247a86a4149820b9b
   call=ee0c1b42b0ed4f3882cf4fc420248f4f410ebc54ee12a94509582b91aaf3ea15 ;;
U) raw=21b5576daf4209510f93a87ea85e599fba6ff0c3b8cf0403b77a0b034af8b45c
   call=b665fced1b7e17ae825cbacc02486e2663a334e810e870d6fec20fcb959e5bf0 ;;
*) exit 2 ;;
esac
echo "$raw  $2" | sha256sum -c -
if [[ $# == 3 ]]; then echo "$call  $3" | sha256sum -c -; fi
