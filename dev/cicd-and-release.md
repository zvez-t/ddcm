# CI/CD, Release, and Go-to-Market Playbook

This document is the single source of truth for how `ddcm` is built,
tested, published, and grown.  It covers five areas:

1. [GitHub Actions CI/CD pipelines](#1-github-actions-cicd-pipelines)
2. [Branch protection — only you merge to `main`](#2-branch-protection)
3. [CRAN submission workflow](#3-cran-submission-workflow)
4. [Contributing infrastructure](#4-contributing-infrastructure)
5. [Go-to-market strategy](#5-go-to-market-strategy)

> **Current repo status:** `.github/workflows/` definitions are present.  Treat
> the snippets below as reference examples; the checked-in workflow files are
> the source of truth for exact triggers and action versions.

Generated documentation policy: built vignette output under `doc/` and pkgdown
output under `docs/` are treated as generated artifacts and ignored from source
packages.  The preferred publication path for pkgdown is the `gh-pages` branch;
if generated docs are intentionally committed to the source branch for a
release, update `.gitignore`, `.Rbuildignore`, and `.github/workflows/pkgdown.yaml`
in the same change.

---

## 1. GitHub Actions CI/CD Pipelines

All pipelines are **free** for public repos on GitHub.  Each workflow file
lives in `.github/workflows/`.  Create that directory if it does not exist.

```text
.github/
└── workflows/
    ├── R-CMD-check.yaml    ← proposed workflow
    ├── test-coverage.yaml
    ├── pkgdown.yaml
    └── cran-submission.yaml
```

---

### 1.1 R-CMD-check (the core gate)

Runs `R CMD check` on every push and PR across **three platforms** — the
minimum CRAN asks for.

Create `.github/workflows/R-CMD-check.yaml`:

```yaml
# .github/workflows/R-CMD-check.yaml
on:
  push:
    branches: [main]
  pull_request:
    branches: [main]

name: R-CMD-check

jobs:
  R-CMD-check:
    runs-on: ${{ matrix.config.os }}
    name: ${{ matrix.config.os }} (R ${{ matrix.config.r }})

    strategy:
      fail-fast: false
      matrix:
        config:
          - { os: ubuntu-latest, r: 'release' }
          - { os: macos-latest,  r: 'release' }
          - { os: windows-latest, r: 'release' }
          - { os: ubuntu-latest, r: 'devel' }   # catches future R breakage early

    env:
      GITHUB_PAT: ${{ secrets.GITHUB_TOKEN }}
      R_KEEP_PKG_SOURCE: yes

    steps:
      - uses: actions/checkout@v4

      - uses: r-lib/actions/setup-pandoc@v2

      - uses: r-lib/actions/setup-r@v2
        with:
          r-version: ${{ matrix.config.r }}
          use-public-rspm: true   # binary packages → fast installs

      - uses: r-lib/actions/setup-r-dependencies@v2
        with:
          extra-packages: any::rcmdcheck
          needs: check

      - uses: r-lib/actions/check-r-package@v2
        with:
          upload-snapshots: true
          build_args: 'c("--no-manual","--compact-vignettes=gs+qpdf")'
```

**Badges to add to `README.md` once the workflows are live:**

```markdown
[![R-CMD-check](https://github.com/zvez-t/ddcm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/zvez-t/ddcm/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://www.r-pkg.org/badges/version/ddcm)](https://CRAN.R-project.org/package=ddcm)
[![Codecov](https://codecov.io/gh/zvez-t/ddcm/branch/main/graph/badge.svg)](https://codecov.io/gh/zvez-t/ddcm)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
```

---

### 1.2 Test Coverage (covr + Codecov)

Codecov is **free** for public repos.  Sign in at https://codecov.io with
your GitHub account and enable the `ddcm` repo — no token needed for public
repos.

Create `.github/workflows/test-coverage.yaml`:

```yaml
# .github/workflows/test-coverage.yaml
on:
  push:
    branches: [main]
  pull_request:
    branches: [main]

name: test-coverage

jobs:
  test-coverage:
    runs-on: ubuntu-latest
    env:
      GITHUB_PAT: ${{ secrets.GITHUB_TOKEN }}

    steps:
      - uses: actions/checkout@v4

      - uses: r-lib/actions/setup-r@v2
        with:
          use-public-rspm: true

      - uses: r-lib/actions/setup-r-dependencies@v2
        with:
          extra-packages: any::covr, any::xml2
          needs: coverage

      - name: Test coverage
        run: |
          covr::codecov(
            quiet = FALSE,
            clean = FALSE,
            install_path = file.path(normalizePath(Sys.getenv("RUNNER_TEMP"), winslash = "/"), "package")
          )
        shell: Rscript {0}

      - name: Show testthat output
        if: always()
        run: |
          find '${{ runner.temp }}/package' -name 'testthat.Rout*' -exec cat '{}' \; || true
        shell: bash
```

---

### 1.3 pkgdown — Auto-Deploy Documentation Site

`pkgdown` builds a full reference website from your roxygen docs and
vignettes and deploys it to **GitHub Pages** (free).

**One-time setup:**

```r
# In R, run once locally:
install.packages("pkgdown")
usethis::use_pkgdown_github_pages()
# This creates _pkgdown.yml and enables Pages in the repo settings.
```

Create `.github/workflows/pkgdown.yaml`:

```yaml
# .github/workflows/pkgdown.yaml
on:
  push:
    branches: [main]
  release:
    types: [published]
  workflow_dispatch:

name: pkgdown

jobs:
  pkgdown:
    runs-on: ubuntu-latest
    concurrency:
      group: pkgdown-${{ github.event_name != 'pull_request' && github.sha || github.ref }}
    env:
      GITHUB_PAT: ${{ secrets.GITHUB_TOKEN }}

    permissions:
      contents: write

    steps:
      - uses: actions/checkout@v4

      - uses: r-lib/actions/setup-pandoc@v2

      - uses: r-lib/actions/setup-r@v2
        with:
          use-public-rspm: true

      - uses: r-lib/actions/setup-r-dependencies@v2
        with:
          extra-packages: any::pkgdown, local::.
          needs: website

      - name: Build site
        run: pkgdown::build_site_github_pages(new_process = FALSE, install = FALSE)
        shell: Rscript {0}

      - name: Deploy to GitHub pages
        uses: JamesIves/github-pages-deploy-action@v4
        with:
          clean: false
          branch: gh-pages
          folder: docs
```

After the first run the docs live at `https://zvez-t.github.io/ddcm/`.

---

### 1.4 CRAN Submission Helper

This workflow builds the source tarball and uploads it as an artifact for
you to download and submit manually.  It also runs `rhub` checks so you
see exactly what CRAN's win-builder will say before you submit.

Create `.github/workflows/cran-submission.yaml`:

```yaml
# .github/workflows/cran-submission.yaml
# Trigger manually from the Actions tab: "Run workflow"
on:
  workflow_dispatch:

name: cran-submission

jobs:
  cran-checks:
    runs-on: ubuntu-latest
    env:
      GITHUB_PAT: ${{ secrets.GITHUB_TOKEN }}

    steps:
      - uses: actions/checkout@v4

      - uses: r-lib/actions/setup-pandoc@v2

      - uses: r-lib/actions/setup-r@v2
        with:
          r-version: 'release'
          use-public-rspm: true

      - uses: r-lib/actions/setup-r-dependencies@v2
        with:
          extra-packages: any::rcmdcheck, any::urlchecker
          needs: check

      - name: Check URLs
        run: urlchecker::url_check()
        shell: Rscript {0}

      - name: Build package
        run: |
          R CMD build . --compact-vignettes=gs+qpdf
          ls *.tar.gz

      - name: Run R CMD check --as-cran
        run: |
          R CMD check --as-cran *.tar.gz

      - name: Upload tarball
        uses: actions/upload-artifact@v4
        with:
          name: ddcm-cran-tarball
          path: "*.tar.gz"
```

---

## 2. Branch Protection

These settings live in **GitHub → Settings → Branches → Add branch protection
rule** for the `main` branch.  No YAML needed — all UI toggles.

| Setting | Value | Why |
|---|---|---|
| **Require a pull request before merging** | ✅ ON | Nothing goes directly to `main` |
| **Required approvals** | 1 | You review your own feature branches before merge |
| **Dismiss stale reviews on new push** | ✅ ON | Prevents approval-then-sneak-edit |
| **Require status checks to pass** | ✅ ON | Block merge if CI fails |
| **Required status checks** | `R-CMD-check / ubuntu-latest (release)` | The fastest platform is the gate |
| **Require branches to be up to date** | ✅ ON | No merging behind-head branches |
| **Restrict who can push to matching branches** | ✅ ON → add only yourself | You are the only person who can merge |
| **Allow force pushes** | ❌ OFF | Protects history |
| **Allow deletions** | ❌ OFF | Prevents accidental `main` deletion |

> **Key insight:** With "Restrict who can push" set to only your GitHub
> username, even admins added to the repo cannot directly push to `main`.
> Contributors must open a PR, pass CI, and wait for your approval.

### Suggested branch workflow

```
main          ← protected; only you can merge here
  └─ dev      ← your personal integration branch; less strict
       ├─ feature/rcpp-acceleration   ← contributor feature branch
       ├─ fix/ccp-loglik-edge-case    ← contributor bugfix branch
       └─ docs/new-vignette           ← contributor docs branch
```

All PRs target `dev`.  You periodically merge `dev → main` after a release
review.  This gives you a second layer of control.

---

## 3. CRAN Submission Workflow

### 3.1 Pre-submission checklist

Run these in order locally before every submission:

```r
# 1. Update version and NEWS.md
usethis::use_version()   # bumps DESCRIPTION version; commits

# 2. Regenerate docs
devtools::document()

# 3. Run full check suite
devtools::check(args = "--as-cran", remote = TRUE, manual = TRUE)
# Zero ERRORs, zero WARNINGs, at most 1 NOTE (for new submissions: "New submission").

# 4. Check spelling
spelling::spell_check_package()
spelling::update_wordlist()

# 5. Check URLs (CRAN bots fail on 301 redirects)
urlchecker::url_check()

# 6. Check on Windows (CRAN's main gate platform)
devtools::check_win_devel()   # emails you results within ~30 min

# 7. Check on CRAN's other platforms via rhub
rhub::rhub_check(platforms = c(
  "linux",
  "macos",
  "windows",
  "ubuntu-clang"
))

# 8. Build the tarball
devtools::build(args = c("--compact-vignettes=gs+qpdf"))
```

### 3.2 What CRAN will flag — known issues to pre-empt

| Issue | Fix |
|---|---|
| `data.table` non-standard eval | `globals.R` already handles this with `utils::globalVariables()` ✅ |
| `LazyData: true` without data index | Ensure `data/bus_raw.rda` has a matching `.Rd` in `man/` ✅ |
| Example run time > 5 s | Wrap slow examples in `\donttest{}` |
| URLs returning 301 | Update all redirecting URLs to their final targets |
| `\dontrun{}` on testable code | Replace with `\donttest{}` where the code is valid but slow |

### 3.3 Submission

Go to https://cran.r-project.org/submit.html and upload the `.tar.gz` built
in step 8.  In the comments box include:

```
This is a new submission.

* Checked with R CMD check --as-cran on: Ubuntu 24.04 (R 4.4.x),
  macOS Sonoma (R 4.4.x), Windows Server (R-devel via win-builder).
* Zero ERRORs, zero WARNINGs, one NOTE: "New submission".
* The NOTE about "non-standard file/directory" refers to the dev/ folder
  which is not shipped in the built package (listed in .Rbuildignore).
```

### 3.4 After CRAN acceptance

```r
# Tag the release
usethis::use_github_release()   # creates a GitHub release from NEWS.md

# Notify the community (see §5)
```

### 3.5 `.Rbuildignore` — keep `dev/` out of the tarball

Make sure `dev/` is excluded:

```r
usethis::use_build_ignore("dev")
usethis::use_build_ignore(".github")
usethis::use_build_ignore("vignettes/*.html")
usethis::use_build_ignore("vignettes/*.R")
```

---

## 4. Contributing Infrastructure

These files make it easy for external contributors while keeping quality high.

### 4.1 Files to create

```
.github/
├── CONTRIBUTING.md
├── ISSUE_TEMPLATE/
│   ├── bug_report.md
│   └── feature_request.md
└── PULL_REQUEST_TEMPLATE.md
CODEOWNERS
```

**`.github/CONTRIBUTING.md`** — the single most important file:

```markdown
# Contributing to ddcm

Thank you for your interest!  Here is how to get started.

## Branch model
- All contributions go to the `dev` branch via a pull request.
- Do **not** open PRs against `main` directly.

## Setting up locally
```r
# Install development dependencies
install.packages(c("devtools", "testthat", "covr", "pkgdown", "spelling"))

# Install ddcm in development mode
devtools::install()

# Run all tests
devtools::test()

# Run a full CMD check
devtools::check()
```

## Code style
- Follow the [tidyverse style guide](https://style.tidyverse.org/).
- Use `data.table` idioms for any tabular operations; do not add `dplyr`
  or `tidyr` as imports.
- All new public functions must have `@export`, `@param`, `@return`, and
  at least one `@examples` block.
- Add `spelling::spell_check_package()` output to zero before opening a PR.

## Tests
Every new function or bug-fix must ship with a `testthat` test in the
appropriate `tests/testthat/test-*.R` file.  The test suite must pass
(`devtools::test()` with 0 failures) before a PR will be reviewed.

## Pull request process
1. Fork the repo and create a branch: `git checkout -b feature/my-feature`.
2. Make your changes and add tests.
3. Run `devtools::check()` — zero ERRORs and WARNINGs.
4. Open a PR against the `dev` branch, filling in the PR template.
5. The CI suite runs automatically.  Address any failures.
6. A maintainer will review and merge.
```

**`.github/CODEOWNERS`** — makes GitHub automatically request your review
on every PR:

```
# All files: only the maintainer is a required reviewer
* @zvez-t
```

**`.github/PULL_REQUEST_TEMPLATE.md`**:

```markdown
## What does this PR do?
<!-- One-paragraph summary -->

## Related issue
Closes #

## Checklist
- [ ] `devtools::test()` passes with 0 failures
- [ ] `devtools::check()` produces 0 ERRORs and 0 WARNINGs
- [ ] New public functions have roxygen docs and at least one example
- [ ] `NEWS.md` updated if this is a user-facing change
- [ ] PR targets the `dev` branch (not `main`)
```

**`.github/ISSUE_TEMPLATE/bug_report.md`**:

```markdown
---
name: Bug report
about: Something doesn't work as expected
labels: bug
---

**Describe the bug**

**Minimal reproducible example**
```r
library(ddcm)
# paste your reprex here
```

**Expected behaviour**

**Actual behaviour / error message**

**Session info**
```r
sessionInfo()
```
```

---

## 5. Go-to-Market Strategy

`ddcm` targets a well-defined scientific community: **empirical
microeconomists, IO researchers, and structural labour economists** who
estimate single-agent dynamic models.  The audience is small but
high-value — these researchers publish in top-5 journals, train PhD
students, and have strong network effects within their field.

### 5.1 Positioning

| Competitor | Weakness | ddcm advantage |
|---|---|---|
| `RustFP` (MATLAB) | Requires MATLAB licence; no CRAN | Pure R, free, CRAN |
| `ddc` / custom scripts | No unified interface; fragile | Formula API, 1,316 tests, S3 methods |
| Nevo & Rosen code snippets | Not maintained; no package | Actively maintained |
| Python `ddcm` ports | R ecosystem mismatch for most economists | Native R; `data.table` performance |

**Tag line:** *"The tidyverse of dynamic discrete choice — formula interface,
automatic dispatch, 100% R."*

---

### 5.2 Channels (ranked by effort : impact)

#### Tier 1 — highest impact, low effort

1. **CRAN publication**
   CRAN listing alone generates ~50–200 organic installs/day from
   `install.packages()` discoverability.  Every package on CRAN appears in
   the CRAN Task View search index.

2. **Econometrics Task View**
   Submit a PR to add `ddcm` to the [CRAN Task View: Econometrics](
   https://CRAN.R-project.org/view=Econometrics) under "Structural Models".
   This is the single most effective discoverability mechanism in the
   R-econometrics world.  Contact the maintainer (Achim Zeileis) with a
   one-paragraph pitch once you're on CRAN.

3. **pkgdown site (`https://zvez-t.github.io/ddcm/`)**
   Set up via §1.3 above.  The auto-built reference site with searchable
   docs and rendered vignettes dramatically lowers the barrier to adoption.
   Google indexes pkgdown sites well.

4. **Second vignette: Monte Carlo study**
   Add `vignettes/monte-carlo.Rmd` showing that `ddcm` recovers known
   parameters under simulation.  This is the standard "proof of correctness"
   in structural econometrics and signals the package is publication-grade.

#### Tier 2 — medium effort, high reach

5. **Journal of Open Source Software (JOSS)**
   Submit a short paper (~750–1000 words) at https://joss.theoj.org.
   JOSS is peer-reviewed, **free to publish**, indexed by Google Scholar
   and CrossRef, and gives the package a citable DOI.
   Economists trust JOSS papers and cite them.  Expected review time: 4–8
   weeks.  Requirements: open-source license ✅, tests ✅, docs ✅.

   Add the citation to `DESCRIPTION` after acceptance:
   ```dcf
   BugReports: https://github.com/zvez-t/ddcm/issues
   URL: https://zvez-t.github.io/ddcm/, https://github.com/zvez-t/ddcm
   ```

   And add `inst/CITATION` so `citation("ddcm")` returns the JOSS paper.

6. **Replication package for a working paper**
   Use `ddcm` to replicate the results of your own or a collaborator's
   working paper and host the replication code on GitHub.  Link the paper
   and the package.  This is highly credible social proof in economics.

7. **Post on Twitter/X (@econtwitter) and Bluesky (#econometrics)**
   - Post a 4-tweet thread: problem → existing pain → ddcm solution → one
     compelling output (e.g., the Rust (1987) replication in 30 lines).
   - Tag @rOpenSci, @rstatstweet, and prominent IO economists.
   - Time posts to coincide with CRAN release and JOSS acceptance.

8. **R-bloggers / Rblogdown guest post**
   Write a 1500-word tutorial reproducing Rust (1987) with `ddcm`.
   Submit to https://www.r-bloggers.com (free, syndicated to ~80k readers).
   This is the standard R-package launch mechanism.

#### Tier 3 — higher effort, targeted reach

9. **Conference presentations**
   - Present at **NBER Summer Institute** (IO or Econometrics sessions)
   - Submit a software demo to **Society for Computational Economics**
   - Present at **useR!** conference (R-specific, 500+ attendees)
   - Present at **Stata Conference** (cross-sell to Stata users who may
     switch or supplement with R)

10. **rOpenSci peer review**
    Submit for [rOpenSci software review](https://ropensci.org/software-review/).
    Free, rigorous, and confers the rOpenSci badge which signals
    production-quality code to the broader R community.  Adds the package to
    rOpenSci's newsletter and social channels automatically.

11. **AEA/EconLit code deposit**
    Many AEA journals require data and code deposits.  Volunteering `ddcm`
    as the estimation tool in a paper automatically exposes it to every reader
    and replicator of that paper.

12. **Short course / workshop**
    Offer a half-day workshop at a PhD program or summer school
    (e.g., Barcelona GSE, CEMFI, NBER) teaching structural IO with `ddcm`.
    Post the slides and notebooks publicly on GitHub.

---

### 5.3 Sequencing — what to do in what order

```
Month 0–1  : CRAN submission → CRAN listing
Month 1    : pkgdown site live; JOSS submission
Month 1–2  : R-bloggers post; Twitter thread; second vignette
Month 2    : Econometrics Task View PR (requires CRAN listing first)
Month 2–3  : JOSS review cycle; respond to reviewer comments
Month 3    : JOSS acceptance → citation DOI; announce on all channels
Month 3–6  : Conference abstract submission; rOpenSci review submission
Month 6+   : Workshop / short course; replication paper
```

---

### 5.4 Community health metrics to track

| Metric | Tool | Target (6 months post-CRAN) |
|---|---|---|
| CRAN downloads | `cranlogs` R package | > 500/month |
| GitHub stars | GitHub Insights | > 100 |
| GitHub issues opened by others | GitHub | > 5 (shows real users) |
| Codecov coverage | Codecov dashboard | > 85% |
| JOSS citations | Google Scholar | > 5 |
| pkgdown page views | Google Analytics (add to `_pkgdown.yml`) | > 1000/month |

---

### 5.5 One-time `DESCRIPTION` improvements for discoverability

Add these fields before the CRAN submission:

```dcf
URL: https://zvez-t.github.io/ddcm/, https://github.com/zvez-t/ddcm
BugReports: https://github.com/zvez-t/ddcm/issues
```

And expand the `Description:` field to include the key econometric terms
that researchers search for:

```dcf
Description: Solves and simulates dynamic discrete choice (DDC)
  models using a formula interface, automatic algorithm dispatch,
  and a companion multi-agent dynamic-game framework.
    Implements the Nested Fixed Point (NFXP) algorithm (Rust 1987
    <doi:10.2307/1911259>), Conditional Choice Probability (CCP) estimator
    (Hotz and Miller 1993 <doi:10.2307/2298122>), and Nested Pseudo-Likelihood
    (NPL) iteration (Aguirregabiria and Mira 2002 <doi:10.1111/1468-0262.00318>).
    Features finite and infinite horizon support, on-the-fly state space
    discretisation, sparse transition matrices, and a full suite of S3 methods
    compatible with the standard R modelling interface.
```

Adding `<doi:...>` references in `Description:` causes CRAN to hyperlink
the citations in the package landing page — a strong credibility signal.

---

## Summary checklist

### Immediate (this week)
- [ ] Create `.github/workflows/` directory with all four YAML files above
- [ ] Enable Codecov at https://codecov.io for the repo
- [ ] Add `CODEOWNERS` file with `* @zvez-t`
- [ ] Set branch protection rules for `main` in GitHub Settings
- [ ] Run `usethis::use_pkgdown_github_pages()` to enable the docs site
- [ ] Update `DESCRIPTION` with `URL:`, `BugReports:`, and expanded `Description:`
- [ ] Add `dev/` and `.github/` to `.Rbuildignore`

### Before CRAN submission
- [ ] All CI checks pass on ubuntu + macos + windows
- [ ] `devtools::check_win_devel()` returns 0 errors / 0 warnings
- [ ] `rhub::rhub_check()` passes on all platforms
- [ ] `spelling::spell_check_package()` returns empty
- [ ] `urlchecker::url_check()` returns empty
- [ ] NEWS.md updated to release version
- [ ] Second vignette (monte-carlo) drafted

### Post-CRAN
- [ ] JOSS submission
- [ ] R-bloggers tutorial post
- [ ] Twitter/Bluesky announcement thread
- [ ] Econometrics Task View PR
