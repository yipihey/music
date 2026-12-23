#!/bin/bash
# usage: unpack.sh <directory>     Unpacks the CLASS tables there and verifies them.
set -e
HERE=$(cd "$(dirname "$0")" && pwd); mkdir -p "$1"; cd "$1"
tar -xJf "$HERE/p13_tables.tar.xz"; cp "$HERE/run_p13.ini" .
sha256sum --quiet -c "$HERE/SHA256SUMS" && echo "CLASS tables OK in $PWD"
