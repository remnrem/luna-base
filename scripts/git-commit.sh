#!/bin/sh
# Print the git commit of the source tree, for 'luna --version' and results files:
#   d40ce21f0a             tracked sources match the commit
#   d40ce21f0a-dirty.8f3a1c2b   uncommitted source changes; the suffix is their hash
# Prints nothing outside a git checkout. Only files that affect the build count
# as changes; untracked files count if named as arguments (the compiled sources).
# Set LUNA_GIT_COMMIT for 'make' to bypass this script.
[ -e .git ] || exit 0
commit=$(git rev-parse --short=10 HEAD 2>/dev/null) || exit 0
changes() {
  git diff --no-ext-diff --no-color --binary HEAD -- '*.cpp' '*.cc' '*.c' '*.h' '*.hpp' Makefile Makefile.inc Makefile.sources
  [ $# -eq 0 ] || git ls-files --others -- "$@" | while IFS= read -r f; do echo "$f"; cat "$f"; done
}
if [ -n "$(changes "$@" 2>/dev/null | head -c 1 | tr '\0' x)" ]; then
  commit="$commit-dirty.$(changes "$@" 2>/dev/null | git hash-object --stdin | cut -c1-8)"
fi
echo "$commit"
