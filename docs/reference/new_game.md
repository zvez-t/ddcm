# Specify a multi-agent dynamic game

Constructs a \`ddcm_game_spec\` object that bundles the structural
ingredients of an N-player dynamic game: the number of agents, their
action sets, utility closures, discount factor, and observability
assumption. Pass the result to \[ddcm_game()\] for estimation.

## Usage

``` r
new_game(n_agents, action_sets, payoff_fns, beta, obs = "full")
```

## Arguments

- n_agents:

  Positive integer. Number of strategic agents.

- action_sets:

  Named list of length \`n_agents\`. Each element is a numeric or
  integer vector giving the discrete actions available to that agent.
  All agents must have the same number of actions (K); extend with
  padding if needed.

- payoff_fns:

  Named list of utility closures, one per agent. Each closure must
  accept \`(theta, S, K)\` and return an S × K numeric matrix of
  per-period utilities — the same convention as the single-agent
  \`util_fn\`. Names must match \`names(action_sets)\`.

- beta:

  Numeric scalar in \[0, 1). Common discount factor applied to all
  agents. Per-agent discount factors are not supported.

- obs:

  Character scalar. One of \`"full"\` (default, all agents observe the
  full joint state) or \`"hetero"\` (each agent observes only its own
  state plus the aggregate state variable).

## Value

An S3 object of class \`"ddcm_game_spec"\` with fields:

- \`n_agents\`:

  Integer scalar.

- \`agent_names\`:

  Character vector of agent names.

- \`action_sets\`:

  Named list of action vectors.

- \`payoff_fns\`:

  Named list of utility closures.

- \`beta\`:

  Numeric scalar.

- \`obs\`:

  Character scalar, \`"full"\` or \`"hetero"\`.

## See also

\[ddcm_game()\], \[check_game()\]
