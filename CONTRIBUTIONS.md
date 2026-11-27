# Contributions

This is an independent educational project. It is not an institutional collaboration, and no endorsement by any
organisation named in the brief or the literature is implied.

## AI assistance (be explicit about this)

The initial implementation was produced in a session with an AI coding assistant (Claude, Anthropic), working from
the owner's project brief (`BRIEF.md`). The assistant:

- verified the suggested NCBI records against live NCBI data and PubMed, found the duplicated Asian elephant specimen,
  and proposed the EF588275.2 replacement and the mastodon/dugong outgroup design;
- wrote the Python pipeline, tests, IQ-TREE/MAFFT integration, determinism check, report generator and figures;
- wrote the React/TypeScript atlas and its tests, and inspected it in a browser at desktop and mobile widths;
- drafted `DECISIONS.md`, `SOURCES.md`, the report text and `docs/MENTOR_GUIDE.md`.

Commits in this repository were made by the assistant with a placeholder author and carry a `Co-Authored-By: Claude`
trailer.

## Owner contributions

*To be completed honestly by the owner.* Suggested evidence of your own work:

- [ ] Wrote the project brief and chose the scientific question (`BRIEF.md`).
- [ ] Reviewed and accepted (or changed) the decisions marked "owner review" in `DECISIONS.md` (D1, D2).
- [ ] Re-ran `make setup && make analyze && make verify && make test` on a clean clone and recorded the result.
- [ ] Worked through `docs/MENTOR_GUIDE.md`, including the quiz, without looking at the answers.
- [ ] Made at least one change of your own, e.g. added independent Asian elephant mitogenomes or an AU topology test,
      and documented it in `DECISIONS.md`.

In interviews, describe the AI's role plainly and explain any part of the code in your own words. The mentor guide is
written to make that possible.
