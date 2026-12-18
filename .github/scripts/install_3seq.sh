#!/usr/bin/env bash
set -euo pipefail

# 3SEQ by Lam, Ratmann and Boni (CC BY-NC-SA 4.0, doi:10.1093/molbev/msx263).
dest=$(realpath -m "${1:?Expected an installation directory}")
rev=4533f17b2b6c827957b4cf8f9bcdad4d648a201b
sha=d67e3bdab8337fa00223b13515bf8a630809cacf661117b85a3bdf09ad27e807
mkdir -p "$dest"
work=$(mktemp -d "$dest/.build.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
cd "$work"
export HOME="$work"
curl -fsSL --retry 2 --connect-timeout 15 --max-time 90 --proto '=https' \
    "https://gitlab.com/lamhm/3seq/-/archive/$rev/3seq-$rev.tar.gz" -o source.tgz
echo "$sha  source.tgz" | sha256sum --check
tar -xzf source.tgz --strip-components=1
make -j2 > build.log || { tail -30 build.log; exit 1; }
./3seq -version > version.txt
grep 'Version 1.9.1 beta' version.txt
timeout 300 ./3seq -gen-p ptable 500 <<<Y > generation.log
test "$(stat -c %s ptable)" = 166666024
mv LICENSE.md version.txt ptable 3seq "$dest/"
