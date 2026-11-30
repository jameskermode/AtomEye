#!/bin/sh
# Attach files to the GitHub release named after the tag being built,
# creating the release first if no other workflow has yet.
#   usage: release.sh <file>...        (needs GH_TOKEN, and the gh CLI)
# Tags with a letter after the number (3.1.0a1, 3.1.0rc1) are pre-releases.
set -e
tag=${GITHUB_REF_NAME:?not run for a tag}
here=$(dirname "$0")
case "$tag" in
    v*[0-9][a-z]*) prerelease=--prerelease ;;
    *) prerelease= ;;
esac
if ! gh release view "$tag" > /dev/null 2>&1; then
    # (another workflow may create it at the same moment: then this fails,
    # and the upload below still finds the release)
    gh release create "$tag" $prerelease --verify-tag \
        --title "AtomEye ${tag#v}" --notes-file "$here/release-notes.md" || true
fi
for attempt in 1 2 3 4 5; do
    if gh release upload "$tag" "$@" --clobber; then exit 0; fi
    sleep 10
done
echo "could not attach $* to release $tag"
exit 1
