#!/usr/bin/env bash
# Run at the root of a fresh copy. A matching Lean installation is required.
set -euo pipefail
lean --version
lake --version
lake exe cache get Mathlib.Data.Real.Basic Mathlib.Data.Real.Archimedean Mathlib.Tactic.Linarith Mathlib.Tactic.Positivity Mathlib.Tactic.FieldSimp Mathlib.Tactic.Ring Mathlib.Tactic.NormNum Mathlib.Tactic.LinearCombination
lake build BellamThree
lake env lean Audit.lean
