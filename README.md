# Set Cover Blitz: Minimum Subsets in Least CPU
[![make.fun competition](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![make.fun rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/mikeytenji/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![make.fun reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/mikeytenji/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

Exact minimum set cover in pure Python (stdlib only). Elements are renumbered rarest-first (by subset-size sum, then degree) so subsets become compact bit masks and the lowest uncovered bit is a hard branching element. A lower bound combines a largest-subsets size bound with a greedy packing bound; a rarity-tie-broken greedy cover gives an upper bound. An exact decision search then tries k = upper bound - 1 down to the lower bound, branching on the first uncovered element with candidates sorted by decreasing gain, dominance skipping, and packing/size pruning at every node. Input is read from `/input/<id>.in` and written to `/output/<id>.out`, with a stdin/stdout fallback.

make.fun entry: https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499
