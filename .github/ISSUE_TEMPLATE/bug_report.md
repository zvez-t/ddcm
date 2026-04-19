---
name: Bug report
about: Something doesn't work correctly
title: '[BUG] '
labels: bug
assignees: ''
---

## Description
<!-- A clear description of what went wrong. -->

## Reproducible example
```r
library(ddcm)

# minimal reprex here
```

## Expected behaviour
<!-- What should have happened? -->

## Actual behaviour
<!-- What actually happened? Include the full error message/traceback. -->

## Configuration
- **ddcm version**: <!-- packageVersion("ddcm") -->
- **Estimator** (`algorithm`): <!-- nfxp / ccp / mpec / gmm / smm -->
- **Horizon**: <!-- infinite / finite -->
- **Error distribution** (`error_dist`): <!-- ev1 / normal -->
- **Engine** (`engine`): <!-- auto / cpp / r -->
- **Inner algorithm** (`inner_algo`): <!-- auto / vfi / howard / ... -->
- **R version**: <!-- R.version.string -->
- **OS**: <!-- e.g. Ubuntu 24.04, macOS 15, Windows 11 -->
