# Releasing crick · type: gotcha
**Rule:** until ops#161 settles a Crick tag scheme, a release is a merge into `crick` and nothing
else: no tag, no GitHub release; the pipeline runs upstream's published image.
**Why:**
- `release.yml` fires on any `v*` tag and publishes to `ghcr.io/alexandrovlab`, which the fork
  cannot write: a tag pushed here fails the release.
- A PR that carries an upstream merge goes into `crick` with a merge commit, never a squash. A
  squash drops `upstream/main` from `crick`'s history, so the next `main` into `crick` merge
  re-applies the same changes and conflicts again.
- `Closes <ops issue>` does not fire, because `crick` is not the default branch (`main` is): close
  the ops issue by hand after the merge.
- `test.yml` runs on draft PRs too, so `gh pr ready` starts no second CI run.
**Applies to:** every merge into `crick` and any tag on this repo. First applied 2026-12-15 (PR #2,
ops#167).
