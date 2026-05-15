# Create a parametric transition model specification

Constructs a \`"ddcm_transition_model"\` object that specifies how the
transition matrix \\P(s' \mid s, a; \gamma)\\ depends on a parameter
vector \\\gamma\\. Pass the result to \[ddcm()\] via the
\`transition_model\` argument to enable jointly estimated transitions.

## Usage

``` r
new_transition_model(
  type,
  include_location = TRUE,
  features_fn = NULL,
  n_features = NULL,
  transition_fn = NULL,
  gamma_names = NULL
)
```

## Arguments

- type:

  Character scalar. One of:

  \`"ordered_logit"\`

  :   Ordered-logit model for each action's transition row. For action
      \\a\\ and starting state \\s\\: \$\$P(s' \le j \mid s, a) =
      \sigma(\gamma\_{a,j} - \lambda_a\\s)\$\$ where \\\sigma\\ is the
      logistic function, \\\gamma\_{a,1} \< \ldots \< \gamma\_{a,S-1}\\
      are action-specific cutpoints, and \\\lambda_a\\ is an optional
      per-action state-index slope. Cutpoints are parameterised in
      log-spacing form: the first raw parameter is the first cutpoint
      (unrestricted); subsequent raw parameters are \*log-increments\*
      whose exponentials enforce strict ordering. Suitable for ordered
      state spaces such as mileage bins.

  \`"mnl"\`

  :   Multinomial logit per (from-state, action): next-state
      probabilities proportional to \\\exp(x\_{s,s',a} \cdot \gamma)\\
      where \\x\_{s,s',a}\\ is a user-supplied feature vector. The
      weight vector \\\gamma\\ is shared across all (from-state, action)
      pairs.

  \`"custom"\`

  :   Fully user-defined: supply a \`transition_fn(gamma, S, K)\`
      function that returns a valid \[\`ddcm_transitions\`\] object.

- include_location:

  Logical. \*\*\`"ordered_logit"\` only.\*\* If \`TRUE\` (default)
  include a per-action state-index slope \\\lambda_a\\, making the
  transition distribution state-dependent. If \`FALSE\`, each action's
  transition row is identical for all starting states (homogeneous
  model).

- features_fn:

  \*\*\`"mnl"\` only.\*\* A function \`function(s_from, s_to, a, S, K)\`
  returning a numeric feature vector of fixed length \`n_features\` for
  the transition \`(s_from, a, s_to)\`. The feature vectors are
  pre-computed before optimisation starts.

- n_features:

  \*\*\`"mnl"\` only.\*\* Integer giving the length of the vector
  returned by \`features_fn\`. If \`NULL\` (default) it is auto-detected
  from a trial call to \`features_fn\`.

- transition_fn:

  \*\*\`"custom"\` only.\*\* A function \`function(gamma, S, K)\` that
  returns a \[\`ddcm_transitions\`\] object. It is called once per
  outer-loop iteration during estimation.

- gamma_names:

  \*\*\`"custom"\` only.\*\* Optional character vector of parameter
  names for \`gamma\`. When \`NULL\`, parameters are named
  \`"gamma_1"\`, \`"gamma_2"\`, ... automatically.

## Value

An S3 object of class \`"ddcm_transition_model"\`.

## See also

\[build_P_from_gamma()\], \[gamma_dim()\], \[gamma_names_default()\],
\[ddcm()\]

## Examples

``` r
if (FALSE) { # \dontrun{
# Ordered logit (state-dependent mileage transitions)
tm_ol <- new_transition_model("ordered_logit", include_location = TRUE)

# MNL with distance-based features (stationary advance distribution)
tm_mnl <- new_transition_model(
  "mnl",
  features_fn = function(s_from, s_to, a, S, K) {
    delta <- s_to - s_from
    c(as.numeric(delta == 0), as.numeric(delta == 1), as.numeric(delta > 1))
  },
  n_features = 3L
)

# Custom: maintain uses log-spacing OL, replace is deterministic to state 1
S_ex <- 5L
tm_custom <- new_transition_model(
  "custom",
  transition_fn = function(gamma, S, K) {
    cuts_m <- cumsum(c(gamma[1L], exp(gamma[2L:(S-1L)])))
    row_m  <- diff(c(0, plogis(cuts_m), 1))
    P_m <- Matrix::Matrix(
      matrix(rep(row_m, S), S, S, byrow = TRUE), sparse = TRUE
    )
    P_r <- Matrix::sparseMatrix(i=1:S, j=rep(1L,S), x=rep(1,S), dims=c(S,S))
    structure(list("1"=P_m,"2"=P_r),
              class=c("ddcm_transitions","ddcm_transition","list"),
              n_states=S, n_actions=2L, action_levels=c(1L,2L))
  },
  gamma_names = paste0("cut_m_", 1:(S_ex-1L))
)
} # }
```
