# Token usage & cost log — MuSSIC → Dissolve port

> Local-only, per the project's standing rule for `docs/ai-context/*.md`. Computed
> 2026-12-07 by parsing Claude Code's local session transcripts directly
> (`~/.claude/projects/-home-kc1806-projects-dissolve-fork/`,
> `-home-kc1806-projects-MuSSIC/`) — not estimated, not pulled from the
> never-populated `cost-dashboard.html` template. The `cost-dashboard.html`
> file's `SESSION_DATA` array was left as a stub (`[]`) throughout the project;
> this file is the real accounting that should have fed it.

## Grand totals (deduplicated, all files, all models)

| | Input | Output | Cache write | Cache read |
|---|---|---|---|---|
| **Total** | 3,452 | 1,339,916 | 21,716,870 | 737,325,824 |

Per model:

| Model | Input | Output | Cache write | Cache read |
|---|---|---|---|---|
| `claude-sonnet-5` | 3,438 | 1,335,433 | 21,664,479 | 737,066,554 |
| `claude-fable-5` | 14 | 4,483 | 52,391 | 259,270 |

No `opus` or `haiku-5-5` usage found in any transcript via the primary
(assistant-message) parsing method. A handful of Claude-Code-internal
`claude-haiku-4-5` conversation-title/checkpoint calls were found separately
(<2K tokens total across all files) — negligible, not folded into the totals
above, noted for completeness.

## Estimated USD cost (reference only — see caveats)

Anthropic first-party API list pricing applied to the totals above:

| Source | Model | Estimated cost |
|---|---|---|
| Session 1 (`19ebdbd6`, Nov 10 and earlier) | `claude-sonnet-5` | ≈ $7.44 |
| Session 2 (`8f068442`, main/current session, Oct 8 – Dec 7) | `claude-sonnet-5` | ≈ $197.30 |
| MuSSIC-directory session (`c6923593`, Oct 12) | `claude-sonnet-5` | ≈ $0.23 |
| 12 subagent/fork transcripts (spawned during Session 2) | `claude-sonnet-5` | ≈ $9.96 |
| **Total (priced models only)** | | **≈ $214.94** |

`claude-fable-5` usage (14 in / 4,483 out / 52,391 cache-write / 259,270
cache-read tokens) is excluded from the dollar total — its raw model ID doesn't
match any row in the reference pricing table (`claude-fable-5-2`), and no price
was guessed for it.

## Per-file breakdown

| File | Model | Input | Output | Cache-write | Cache-read | Date range |
|---|---|---|---|---|---|---|
| session1 (`19ebdbd6`, dissolve-fork) | claude-sonnet-5 | 228 | 71,742 | 1,312,693 | 17,213,049 | 2026-10-12 → 2026-11-10 |
| session1 (`19ebdbd6`) | claude-fable-5 | 14 | 4,483 | 52,391 | 259,270 | same session |
| session2 (`8f068442`, MAIN) | claude-sonnet-5 | 2,800 | 1,082,728 | 19,332,414 | 690,698,505 | 2026-10-08 → 2026-12-07 (live at time of measurement) |
| mussic (`c6923593`) | claude-sonnet-5 | 14 | 1,795 | 72,338 | 164,217 | 2026-10-12, single ~30s burst |
| 12 subagent files (combined) | claude-sonnet-5 | 396 | 179,168 | 947,034 | 28,990,783 | 3 clusters: Oct 8, Nov 29, Dec 6-7 |

Subagent files individually (all `claude-sonnet-5`, in/out/cache-write/cache-read):

| File | Date | Input | Output | Cache-write | Cache-read |
|---|---|---|---|---|---|
| a305eb349866c031e | Oct 8 | 60 | 15,469 | 50,913 | 4,107,282 |
| a4abaaac713d7a285 | Oct 8 | 32 | 9,354 | 64,440 | 1,101,147 |
| a6eb9437802d668e5 | Oct 8 | 28 | 11,019 | 16,422 | 683,621 |
| afc3f8c6ddb58dde3 | Oct 8 | 44 | 28,658 | 111,344 | 1,961,175 |
| a9f31820749f7fb9f | Nov 29 | 30 | 9,227 | 359,801 | 4,925,533 |
| a5a46e037be95896a | Nov 29 | 16 | 4,263 | 40,538 | 131,540 |
| a62767d28e27008df | Nov 29 | 20 | 27,011 | 44,257 | 1,475,964 |
| a6a96ce6f5a4cae37 | Nov 29 | 32 | 15,886 | 64,399 | 685,104 |
| a1f7b56abf71002ef | Nov 29 | 22 | 5,515 | 48,172 | 227,195 |
| a15b4252d8c850f2d | Nov 29 | 26 | 8,327 | 10,916 | 8,124,881 |
| a58152b699c6eb249 | Dec 6 | 48 | 23,414 | 59,014 | 4,963,898 |
| aa1884708e6aa38fa | Dec 7 | 38 | 21,025 | 76,818 | 603,443 |

## Caveats (material — do not quote the headline number without these)

1. **This is a list-price ESTIMATE, not actual billing.** Real usage went
   through an org-provisioned Vertex AI account (per the project's own ground
   rules), which has separate, not-locally-known pricing — actual spend could
   differ materially from $214.94.
2. **Activity was not continuous.** Confirmed active dates: Oct 8, 12, 13, 19,
   20, 26, 30; Nov 2, 10, 20, 23, 29, 30; Dec 6, 7 — biggest single-day volumes
   Oct 26 and Nov 29/30. No evidence of any pre-Oct-8 session in the files that
   exist locally; if planning happened earlier than that, it isn't captured
   here.
3. **Session 2 (the main/current session) was still live during this
   measurement** — its last timestamp advanced between two parsing passes
   during the accounting task itself, and one subagent file is plausibly this
   accounting task's own transcript. The totals above are a snapshot as of
   2026-12-07 ~10:23 UTC and slightly **undercount** the true total once this
   session itself ends.
4. **An unresolved internal inconsistency was found and is reported rather than
   silently resolved**: session2's own internal Claude-Code `cost-state`
   checkpoint shows `input_tokens: 45,487` vs. 2,800 computed by direct
   parsing of `assistant`-type message lines. Every other category
   (output/cache-write/cache-read) and every other file's cost-state checkpoint
   is consistent with (a slightly stale, lower, as expected) version of the
   directly-parsed totals — this one input-token mismatch for session2 is the
   one exception and was not explained.
5. **Deduplication was required and applied**: Claude Code splits one API
   response into multiple JSONL lines (one per content block), and each
   repeats that response's full usage numbers. Naively summing every
   `assistant` line overcounts by ~1.8x. Totals above are deduplicated by
   message ID, verified against 944 duplicate-ID groups with zero mismatching
   usage values.
6. Checked for and ruled out double-counting between the main session file and
   the 12 subagent transcripts (string/message-ID cross-check; zero matches;
   zero `isSidechain`-flagged lines in the main file) — subagent costs are
   genuinely additional, not already included in the main session's own total.
