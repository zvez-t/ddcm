# Validate a DDC model formula

A valid DDC formula has the form: \`choice ~ state_var1 + state_var2 \|
time_var\` (optional \`\| time_var\` part) or simply \`choice ~
state_var1 + state_var2\`.

## Usage

``` r
check_formula(formula)
```

## Arguments

- formula:

  An R formula object.

## Value

Invisibly returns a named list with elements:

- \`choice\`:

  Character scalar — the LHS variable name.

- \`state_vars\`:

  Character vector — RHS state variable names.

- \`time_var\`:

  Character scalar or \`NULL\` — optional time variable.
