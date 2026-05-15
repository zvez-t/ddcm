# Resolve the compute engine for a DDC solver

Converts the user-facing \`engine\` argument (\`"auto"\` / \`"cpp"\` /
\`"r"\`) into the concrete choice \`"cpp"\` or \`"r"\` that the solver
implementation acts on.

## Usage

``` r
.resolve_engine(engine)
```

## Arguments

- engine:

  Character scalar. One of \`"auto"\`, \`"cpp"\`, \`"r"\`.

## Value

Character scalar, either \`"cpp"\` or \`"r"\`.

## Details

\* \`"auto"\` (default) — uses C++ when available, pure-R otherwise. \*
\`"cpp"\` — requests C++; falls back to pure-R with a \`message()\` when
the package was installed without Rcpp. \* \`"r"\` — always uses the
pure-R reference implementation.
