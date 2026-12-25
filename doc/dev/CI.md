# CI: workflow, concurrency and required checks

`.github/workflows/ci.yml` runs on every pull request (stacked ones too), on pushes to
`master` and by hand (`workflow_dispatch`).

## Concurrency

```yaml
concurrency:
  group: ${{ github.workflow }}-${{ github.event_name == 'pull_request' && github.event.pull_request.number || github.sha }}
  cancel-in-progress: ${{ github.event_name == 'pull_request' }}
```

- Pull requests: one group per PR number. A new push (or "Update branch") cancels the
  run still going for the old head, so only the current head uses runners.
- `master` pushes and manual runs: one group per commit and no cancelling, so every
  merge commit on `master` is tested to the end.
- A run cancelled this way is superseded by the new run on the same PR. The merge
  scripts read the checks of the PR's *current* head, so a superseded run never blocks
  a merge.

## Required checks (proposal for the `master` ruleset)

Add these under Settings > Rules > Rulesets > master > "Require status checks to pass".
The names are the job names GitHub shows on a PR (check context = job `name:`):

| Check name | Job |
|---|---|
| `ubuntu-gcc` | build-test: make, make check (1 and 4 BLAS threads), golden-check, oracle-check |
| `ubuntu-clang` | the same with Clang |
| `golden-4threads (ubuntu-gcc)` | golden-check at 4 BLAS threads |
| `golden-4threads (ubuntu-clang)` | the same with Clang |
| `vcf-htslib (ubuntu-gcc)` | `make WITH_HTSLIB=1`, VCF tests and VCF golden cases |
| `pgen (ubuntu-gcc)` | `make WITH_PGEN=1`, pgen tests and pgen golden cases (from v10b; require it once the job has run on master) |

Optional (not required): `macos-arm64-clang` and `golden-4threads (macos-arm64-clang)`.
GitHub's macOS runners are often unavailable ("The job was not acquired by Runner ...
capacity constraints"); requiring them would block merges for reasons unrelated to the
change. The merge scripts accept PRs whose only non-passing checks are macOS checks that
GitHub cancelled.

The manual workflow (`.github/workflows/manual.yml`, v10b) runs on pull requests that change
`doc/` or `docs/` (check `manual (quarto)`: HTML and PDF render) and publishes GitHub Pages
from master. It can be required too; as it runs only when the docs change, a required
check would then wait on code-only PRs, so leave it optional or use a ruleset path filter.
