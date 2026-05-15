# Convert a utility specification to a standard function closure

Accepts any of the three utility specification styles supported by
\`ddcm()\` and always returns a plain \`function(theta, S, K)\` closure
that returns an \\S \times K\\ numeric matrix of per-period utilities.

\*\*Specification styles:\*\*

1\. \*\*Function\*\* — \`function(theta, S, K)\` returning an \`S × K\`
matrix. Returned as-is; no transformation is applied.

2\. \*\*Linear formula\*\* — a single \`formula\` object such as \`~ 0 +
miles_bin:maintain + replace\`. \* \`make_util_fn()\` constructs an
\*expanded state-action table\* with \`S \* K\` rows by stacking \`S\`
copies of the state-space feature table (one per action) and appending
one integer 0/1 indicator column per action, named by the action level.
\* \[stats::model.matrix()\] is called on this table with the supplied
formula to produce a design matrix \\X\\ of size \`S \* K × p\`. \* The
\`(Intercept)\` column is renamed to \`intercept\`. \* Utility is \\U =
\text{matrix}(X \theta, S, K)\\, where \\\theta\\ is indexed by
\`colnames(X)\`.

3\. \*\*Named list of per-action formulas\*\* — a named list such as
\`list(maintain = ~ 0 + miles_bin, replace = ~ 1)\`. \* Names must
exactly match \`action_levels\`. \* Each formula is applied to the
\`S\`-row state-feature table. \* \`(Intercept)\` columns are renamed to
\`intercept\`. \* Utility for action \`k\` is \\X_k \theta\\, where
\\\theta\\ is indexed by \`colnames(X_k)\`.

## Usage

``` r
make_util_fn(util_spec, state_space, theta_names, action_levels)
```

## Arguments

- util_spec:

  Utility specification: a function, formula, or named list of formulas.

- state_space:

  The list returned by \[build_state_space()\]. Contains the \`states\`
  data.table used to extract feature columns.

- theta_names:

  Character vector of parameter names, typically \`names(theta_init)\`.
  Required for formula and list specs.

- action_levels:

  Character vector of action level labels, typically \`attr(P,
  "action_levels")\` from the transitions object.

## Value

A function with signature \`function(theta, S, K)\` returning an \`S ×
K\` numeric matrix. The function has an attribute \`"util_spec_type"\`
(one of \`"function"\`, \`"formula"\`, \`"list"\`) so the original style
can be identified later.

## Naming convention for theta

For formula and list specs, \`theta_init\` \*\*must\*\* be a named
numeric vector. The names must match the column names produced by
\[stats::model.matrix()\] after the \`(Intercept)\` → \`intercept\`
renaming. Typical column names: raw variable names (e.g. \`miles_bin\`),
interaction names separated by \`:\` (e.g. \`miles_bin:maintain\`), and
\`intercept\` for a constant term.

## See also

\[ddcm()\], \[bellman_operator()\]

## Examples

``` r
if (FALSE) { # \dontrun{
# Per-action list spec for the bus example
ss <- build_state_space(dt, state_vars = "miles_bin")

util_list <- list(
  maintain = ~ 0 + miles_bin,   # theta["miles_bin"] * state_index
  replace  = ~ 1                 # theta["intercept"] (constant)
)
theta_init <- c(miles_bin = -0.5, intercept = -5.5)

util_fn <- make_util_fn(util_list, ss,
                        theta_names = names(theta_init),
                        action_levels = c("maintain", "replace"))
util_fn(theta_init, S = ss$n_states, K = 2L)
} # }
```
