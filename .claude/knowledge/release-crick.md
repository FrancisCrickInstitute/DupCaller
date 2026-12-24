# Releasing crick · type: gotcha
**Rule:** a release is a tag `vX.Y.Z-crick.N` on `crick`, pushed after the pull request that set
`manifest.version` to it has merged. `release-crick.yml` tests it and makes the GitHub release; the
pipeline runs upstream's published image.
**Why:**
- A plain `vX.Y.Z` tag is upstream's: on this fork `release.yml` skips every job, so no release is made.
- A PR that carries an upstream merge goes into `crick` with a merge commit, never a squash. A
  squash drops `upstream/main` from `crick`'s history, so the next `main` into `crick` merge
  re-applies the same changes and conflicts again.
- `Closes <ops issue>` does not fire, because `crick` is not the default branch (`main` is): close
  the ops issue by hand after the merge.
- `test.yml` runs on draft PRs too, so `gh pr ready` starts no second CI run.
**Applies to:** every merge into `crick` and any tag on this repo. First applied 2026-12-15 (PR #2,
ops#167).
