#!/usr/bin/env bash
# Stage the two community archives and the five revision archives in a new directory.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
publication="$here/../../wf/stasis/section5/publication"
community=$(realpath "${1:?Community data, results and manuscript/tables directory required}")
revision=$(realpath "${2:?Directory containing the five revision archives required}")
mkdir "${3:?New destination required}"
out=$(realpath "$3")
(cd "$revision"; sha256sum --quiet -c "$publication/archives.sha256")
while read -r _ file; do cp "$revision/$file" "$out/$file"; done < "$publication/archives.sha256"
(cd "$community"; sha256sum --quiet -c "$here/community.sha256")
archive() {
    local group=$1
    (
        cd "$community"
        # Include only the reviewed files. Do not follow links to other analyses.
        awk -v group="$group" '{
            name = substr($0,67)
            if ((name ~ /^results\// ? "results" : "data") == group) print name
        }' "$here/community.sha256" |
        tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner --no-recursion \
            -cf - --verbatim-files-from -T - | gzip -n -3 > "$out/community-$group.tar.gz"
    )
}
archive data &
pid=$!
archive results
wait "$pid"
(
    cd "$out"
    sha256sum --quiet -c "$publication/archives.sha256"
    cp "$here/community.sha256" community.sha256
    cp "$here/DATA.md" README.md
    cp "$here/index.html" "$here/clock-viewer.html" "$here/anvio-GPL-3.0.txt" .
    sha256sum -- *.tar.gz community.sha256 README.md index.html clock-viewer.html anvio-GPL-3.0.txt > SHA256SUMS
    sha256sum --quiet -c "$here/v4.sha256"
)
