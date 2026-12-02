#!/usr/bin/env bash
# Refresh the offline copy of the ANT website in doc/website.
#
# The ANT website repository is the single source of the documentation shared
# by ANT.Gaussian09 and ANT.Gaussian16. Run this script before each release so
# that the copy inside the release matches the website at that point:
#
#   tools/sync-website.sh            # latest main of the website
#   tools/sync-website.sh <ref>      # a branch, tag or commit of the website
#
# ANT_WEBSITE_REPO selects the website repository (URL or local clone);
# ANT_WEBSITE_DEST overrides the destination (default doc/website).
# The script replaces doc/website with the website files, then writes
# start.html (opens the documentation of this code) and README.txt (records the
# website commit). Review the result with git status and git diff, then commit.
set -euo pipefail

CODE=gaussian09                    # this repository: gaussian09 or gaussian16
REF=${1:-main}
REPO=${ANT_WEBSITE_REPO:-https://github.com/juanjosepalacios/ANT.git}
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
DEST=${ANT_WEBSITE_DEST:-$ROOT/doc/website}

case $CODE in
  gaussian16) NAME=ANT.Gaussian16; START='doc/ant_g03.html?code=gaussian16' ;;
  gaussian09) NAME=ANT.Gaussian09; START='doc/ant_g03.html' ;;
  *) echo "unknown CODE $CODE" >&2; exit 1 ;;
esac

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

git clone --quiet "$REPO" "$TMP/repo"
git -C "$TMP/repo" checkout --quiet "$REF"
COMMIT=$(git -C "$TMP/repo" rev-parse --short=7 HEAD)
DATE=$(git -C "$TMP/repo" log -1 --format=%cs HEAD)

mkdir "$TMP/site"
git -C "$TMP/repo" archive HEAD | tar -x -C "$TMP/site"
# Repository files that are not part of the site
rm -f "$TMP/site/README.md" "$TMP/site/.nojekyll"
rm -rf "$TMP/site/.github"

cat > "$TMP/site/start.html" <<EOF
<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="refresh" content="0; url=$START">
<title>$NAME documentation</title></head>
<body><p><a href="$START">$NAME documentation</a> · <a href="index.html">ANT home page</a></p></body></html>
EOF

cat > "$TMP/site/README.txt" <<EOF
Offline copy of the ANT website, for $NAME.
Open start.html in your browser for the $NAME documentation, or index.html for
the ANT home page. No server is required.
Bundled documentation, figures and example inputs work offline.
External repositories and package downloads require internet access.
Snapshot: ANT website commit $COMMIT, $DATE.
Refreshed with tools/sync-website.sh before each release.
EOF

mkdir -p "$DEST"
rsync -a --delete "$TMP/site/" "$DEST/"

echo "doc/website now matches ANT website commit $COMMIT ($DATE)."
git -C "$ROOT" status --short -- "$DEST" 2>/dev/null | head -20 || true
