#!/usr/bin/env bash
set -euo pipefail
export TMPDIR="$PWD"
case "$1" in
O) raw=48138051d5a42b9c562197f9d84bb4ee13f9f376f0ba822247a86a4149820b9b
   call=ee0c1b42b0ed4f3882cf4fc420248f4f410ebc54ee12a94509582b91aaf3ea15 ;;
U) raw=21b5576daf4209510f93a87ea85e599fba6ff0c3b8cf0403b77a0b034af8b45c
   call=b665fced1b7e17ae825cbacc02486e2663a334e810e870d6fec20fcb959e5bf0 ;;
U_review) raw=21b5576daf4209510f93a87ea85e599fba6ff0c3b8cf0403b77a0b034af8b45c
   call=cf3b6c555152a6951f300fc01e4b811daa3729f3e688290f9d2e50b0a73a8d23 ;;
X_review) raw=bd1222f0353fe499fa6522a333d3e4adff67e9df400a677a6e68145bd51c3abc
   call=4d4d2a0de865ec597881e5986838a553229aa63045bf2c2d850f9e2534981379 ;;
*) exit 2 ;;
esac
echo "$raw  $2" | sha256sum -c -
if [[ $# == 3 ]]; then echo "$call  $3" | sha256sum -c -; fi
