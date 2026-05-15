# Throw a formatted ddcm error

Wraps \`stop()\` with a consistent class and call-site suppression so
that the error message shown to the user starts at the top-level
function (e.g. \`ddcm()\`) rather than deep inside a helper.

## Usage

``` r
stop_ddcm(msg, call = sys.call(-1L), ...)
```

## Arguments

- msg:

  Character scalar. The human-readable error message.

- call:

  The call object to attach. Defaults to the grandparent call so the
  message points at the user-facing function, not this helper.

- ...:

  Additional named fields attached to the condition object.
