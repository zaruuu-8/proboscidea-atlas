#!/usr/bin/env bash
# Install the official IQ-TREE 2.4.0 binary into ./tools, verifying a pinned SHA-256.
# Source: https://github.com/iqtree/iqtree2/releases/tag/v2.4.0 (GPL-2.0). Not redistributed here.
set -euo pipefail
cd "$(dirname "$0")/.."
VERSION=2.4.0
case "$(uname -s)-$(uname -m)" in
  Darwin-arm64)  ASSET="iqtree-${VERSION}-macOS-arm.zip";     SHA=e3a2cc1f11ea61b4508b8f6bee7bea78186ce27864f7924af3fcbbdda76e0b81 ;;
  Linux-x86_64)  ASSET="iqtree-${VERSION}-Linux-intel.tar.gz"; SHA=49c58e26f192dd5e0045110cee0af151203dfa0bd79fa03d01fcfc3e44ca2f1b ;;
  *) echo "No pinned IQ-TREE checksum for $(uname -s)-$(uname -m). Install IQ-TREE ${VERSION} manually and set IQTREE=/path/to/iqtree2" >&2; exit 1 ;;
esac
DIR="tools/${ASSET%.zip}"; DIR="${DIR%.tar.gz}"
if [ -x "$DIR/bin/iqtree2" ]; then echo "IQ-TREE already installed: $DIR/bin/iqtree2"; exit 0; fi
mkdir -p tools
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
curl -fsSL -o "$TMP/$ASSET" "https://github.com/iqtree/iqtree2/releases/download/v${VERSION}/${ASSET}"
GOT=$( (shasum -a 256 "$TMP/$ASSET" 2>/dev/null || sha256sum "$TMP/$ASSET") | awk '{print $1}')
if [ "$GOT" != "$SHA" ]; then echo "Checksum mismatch for $ASSET: got $GOT, expected $SHA" >&2; exit 1; fi
case "$ASSET" in *.zip) unzip -q "$TMP/$ASSET" -d tools ;; *) tar xzf "$TMP/$ASSET" -C tools ;; esac
"$DIR/bin/iqtree2" --version | head -1
