#!/usr/bin/env bash
# Yan Y et al., Nature (2026), doi 10.1038/s41586-026-10469-9, Fig. 5g–k.
# © The Author(s) 2026, https://creativecommons.org/licenses/by/4.0/
# Preserve the credit in assets/publication/atlas31_article/README.md with reuse.
set -euo pipefail
cd "$(dirname "$0")/.."
work=$(mktemp -d)
trap 'rm -f "$work"/{source,g,hi,j,k,top,bottom}.png; rmdir "$work"' EXIT
src="$work/source.png"
url='https://media.springernature.com/full/springer-static/image/art%3A10.1038%2Fs41586-026-10469-9/MediaObjects/41586_2026_10469_Fig5_HTML.png'
if [[ $# == 1 ]]; then cp "$1" "$src"; else curl -fsSL "$url" -o "$src"; fi
echo "805de3e7b7fcb53178612b4435f1738b476e916f9b965e35dfcb1c51755a009c  $src" | sha256sum -c -
crop() { convert "$src" -crop "$1" +repage "$work/$2.png"; }
crop 730x728+480+1346 g
crop 962x800+1205+714 hi
crop 962x285+1205+1514 j
crop 962x275+1205+1799 k
convert "$work/g.png" "$work/hi.png" -background white -gravity center +append "$work/top.png"
convert "$work/j.png" "$work/k.png" -background white -gravity center +append "$work/bottom.png"
convert "$work/top.png" "$work/bottom.png" -background white -gravity center -append -bordercolor white -border 16 -strip assets/publication/atlas31_article/fig4a.png
