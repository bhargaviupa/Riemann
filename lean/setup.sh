#!/bin/sh
# Sets up Lean 4 and the prebuilt Mathlib for this directory. Run from the lean/ directory.
# Needs network access to github.com and cache.mathlib.org.
# TauCeti modules that the project imports are compiled from source on first use (slow).
# If elan cannot download the toolchain (its release host may be blocked), fetch
# lean-4.38.0-rc2-linux.tar.zst from the leanprover/lean4 GitHub release, unpack it, and run
#   elan toolchain link local438 <unpacked dir> && elan override set local438
set -e
command -v elan >/dev/null || curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain none
export PATH="$HOME/.elan/bin:$PATH"
lake exe cache get
lake build
