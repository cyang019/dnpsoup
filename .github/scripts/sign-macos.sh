#!/usr/bin/env bash
# Signs every Mach-O file in macOS release bundles with a Developer ID and,
# when the App Store Connect API key is given, notarizes them. Each
# dnpsoup-<version>-macos-<arch>.tar.gz is replaced in place.
#
# usage: sign-macos.sh <signing identity> <bundle.tar.gz>...
#   Notarization runs when APPLE_API_KEY_PATH, APPLE_API_KEY_ID and
#   APPLE_API_ISSUER_ID are set. Identity "-" signs ad hoc (for testing).
#
# A bare executable cannot carry a stapled ticket, so macOS checks the
# notarization online the first time a downloaded copy runs.
set -euo pipefail

identity=$1
shift
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

for archive in "$@"; do
  archive=$(cd "$(dirname "$archive")" && pwd)/$(basename "$archive")
  name=$(basename "$archive" .tar.gz)
  echo "== $name"
  rm -rf "${work:?}/$name"
  tar -C "$work" -xzf "$archive"
  bundle="$work/$name"

  # Libraries first: signing the executable checks the libraries it loads.
  machos=()
  while IFS= read -r -d '' f; do
    if file -b "$f" | grep -q 'Mach-O'; then machos+=("$f"); fi
  done < <(find "$bundle" -type f -name '*.dylib' -print0)
  machos+=("$bundle/dnpsoup_exec")

  # Notarization needs the hardened runtime and a secure timestamp. Under the
  # hardened runtime, dnpsoup_exec loads only libraries with its own Team ID,
  # which ad hoc signatures lack, so test runs ("-") sign without either.
  opts=(--timestamp --options runtime)
  [[ "$identity" == "-" ]] && opts=(--timestamp=none)
  for f in "${machos[@]}"; do
    codesign --force "${opts[@]}" --sign "$identity" "$f"
    codesign --verify --strict --verbose=2 "$f"
  done
  # one runner signs both architectures; run the one this Mac can
  if [[ " $(lipo -archs "$bundle/dnpsoup_exec") " == *" $(uname -m) "* ]]; then
    "$bundle/dnpsoup_exec" --version
  fi

  if [[ -n "${APPLE_API_KEY_PATH:-}" ]]; then
    zip="$work/$name.zip"
    ditto -c -k --keepParent "$bundle" "$zip"
    result=$(xcrun notarytool submit "$zip" \
      --key "$APPLE_API_KEY_PATH" --key-id "$APPLE_API_KEY_ID" --issuer "$APPLE_API_ISSUER_ID" \
      --wait --timeout 30m --output-format json)
    echo "$result"
    status=$(plutil -extract status raw - <<< "$result")
    if [[ "$status" != Accepted ]]; then
      id=$(plutil -extract id raw - <<< "$result")
      xcrun notarytool log "$id" \
        --key "$APPLE_API_KEY_PATH" --key-id "$APPLE_API_KEY_ID" --issuer "$APPLE_API_ISSUER_ID" || true
      echo "::error::notarization of $name ended with status $status"
      exit 1
    fi
    rm -f "$zip"
  fi

  tar -C "$work" -czf "$archive" "$name"
  echo "signed $archive"
done
