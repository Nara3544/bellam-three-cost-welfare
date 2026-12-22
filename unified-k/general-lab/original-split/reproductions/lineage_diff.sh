#!/bin/bash
# Normalized (comments/whitespace stripped) pairwise diffs of the four
# order-split cover sources, showing the exact lineage differences.
# Read-only on the repo.
set -u
UK="$(cd "$(dirname "$0")/../../.." && pwd)"
norm() { sed 's/\/\/.*$//; s/^[ \t]*//; s/[ \t]*$//' "$1" | grep -v '^$'; }
W="$(mktemp -d)"
norm "$UK/wave3/teamB_localization/verify_order_split.cpp" > "$W/teamb.norm"
norm "$UK/eight-lab/order-split-milestone/verify_order_split_milestone_directed_bits.cpp" > "$W/milestone.norm"
norm "$UK/eight-lab/order-split-witness-cap/verify_order_split_witness_cap.cpp" > "$W/witcap.norm"
norm "$UK/general-lab/drop-uniform/verify_order_split_drop_uniform.cpp" > "$W/dropuni.norm"
echo "### teamb (Dec-20 original) vs milestone (hardened + inv7 + cap K0) ###"
diff "$W/teamb.norm" "$W/milestone.norm"
echo "### milestone vs witness-cap (cap K0 -> K+) ###"
diff "$W/milestone.norm" "$W/witcap.norm"
echo "### witness-cap vs drop-uniform (inv7 removed, cap -> 448146/100000) ###"
diff "$W/witcap.norm" "$W/dropuni.norm"
echo "### teamb vs drop-uniform (full original-vs-variant diff) ###"
diff "$W/teamb.norm" "$W/dropuni.norm"
rm -rf "$W"
