# Nine seller costs: current proof status

The global minimum within the true diagonal threshold-tree family is now identified by a [computer-assisted cover](k9-middle/README.md), relative to the inherited statements it lists. The unrestricted exact guarantee $\gamma_9$ remains open here. Currently $\gamma_9<0.817566823906901486$ follows from the [exact feasible upper witness](local-sharp/NINE_LOCAL.md).

## Verified results

| Result | Scope |
| --- | --- |
| [Local stationary root and improved feasible upper bound](local-sharp/NINE_LOCAL.md) | Unique stationary root in a specified rational box; exact 70-decimal local enclosure. An explicit rational feasible witness improves the earlier upper bound; it is not a lower bound. |
| [Candidate chamber and strict ordering](ordered-candidate/README.md) | Every global minimizing diagonal belongs to a bounded chamber with strictly increasing hazards. |
| [First-tilted stationary moment](first-stationary-moment/NINE_FIRST_STATIONARY_MOMENT.md) | Additional necessary constraint on the ordered diagonal chamber. |
| [Wider stationary capture](local-capture-wide/NINE_CAPTURE.md) | A stationary candidate inside the specified radius $1/32$ maps into the isolated root's box; no conclusion about all exterior candidates. |
| [Verified exterior bands and top-gap bounds](k9-exterior/README.md) | Ordered minimizing diagonals outside the isolated local neighborhood must have $0.090<a_8<0.248$; no global identification. |
| [Diagonal exterior closed](k9-middle/README.md) | Covers all $a_8\in[0.045,0.300]$: every global minimizing nine-cost diagonal is the isolated stationary root. Supersedes the remaining range in the previous row. Relative to its listed inputs; AI review only. |
| [Inactive transfer](general-inactive-transfer/README.md) | For an attaining normalized unrestricted adverse pair, four to seven inactive positive ranks are excluded; eight inactive ranks give zero score. |
| [Five-live transfer](five-live-transfer/README.md) | Excludes exactly three inactive positive ranks; combined with the earlier transfer, every minimizing nine-cost seller has at least six live positive ranks. |
| [One-inactive exclusion](one-inactive/K9_ONE_INACTIVE.md) | Rules out exactly one inactive positive rank. Two inactive ranks remain open. |
| [Inactive mass floors](../../continuous/general-inactive-collapse/README.md) | Additional rigorous necessary constraints on the remaining inactive cases. |
| [Compatible first/top projection](../../continuous/compatible-projection/JOINT_FIRST_TOP.md) | Strong convexity on specified two-coordinate sections; not global minimization. |

## What remains to prove

- Exclude all remaining inactive configurations (exactly two inactive positive ranks).
- Establish the remaining unrestricted active-to-diagonal reduction at the relevant cap.

A local root, an upper bound, or a partial candidate exclusion must not be described as the sharp unrestricted guarantee. Refer to each proof and associated audit for its precise conditions and replay commands.

Earlier capture radius $1/45$ is retained [here](local-capture/NINE_CAPTURE.md). Other ongoing or historical experiments remain in the repository only when accompanied by explicit scope; the latest independently checked claims are linked above.
