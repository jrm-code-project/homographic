# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A Common Lisp library for exact real arithmetic using Linear Fractional Transformations (LFTs / Möbius transforms) and continued fractions, following Peter Potts' thesis and Gosper's continued-fraction algorithms. All source is in `lisp/`. SBCL only (`lft.lisp` uses `sb-mop` directly).

## Commands

Commands are for Bash. Use `--no-userinit` and load Quicklisp explicitly: the personal `~/.sbclrc` loads many unrelated systems (including this one) and starts MCP servers, which turns a ~3s test run into ~40s.

```bash
# Load (compiles as needed)
sbcl --noinform --no-userinit --non-interactive --load "$HOME/quicklisp/setup.lisp" \
  --eval '(ql:quickload "linear-fractional-transformation")'

# Full test suite (FiveAM)
sbcl --noinform --no-userinit --non-interactive --load "$HOME/quicklisp/setup.lisp" \
  --eval '(ql:quickload "linear-fractional-transformation/tests" :silent t)' \
  --eval "(uiop:quit (if (fiveam:run! 'lft-tests:lft-suite) 0 1))"

# Single test: same, but name the test (tests are internal symbols of LFT-TESTS)
sbcl --noinform --no-userinit --non-interactive --load "$HOME/quicklisp/setup.lisp" \
  --eval '(ql:quickload "linear-fractional-transformation/tests" :silent t)' \
  --eval "(uiop:quit (if (fiveam:run! 'lft-tests::unimodular?) 0 1))"
```

`(asdf:test-system "linear-fractional-transformation")` also runs the suite, but it discards FiveAM's result, so failures do not produce a non-zero exit code.

There is no linter. A bug in this code often shows up as an infinite loop rather than a failure, so run with a timeout.

The dependencies `fold`, `function`, `generic-arithmetic`, `named-let`, `promise`, `stream` and `utilities` are the author's own sibling projects, not part of this repo. They are found through Quicklisp's `local-projects` or the ASDF source registry.

`.github/copilot-instructions.md` predates the test suite; its statements that there are no tests are out of date.

## Architecture

Layers, in load order (`linear-fractional-transformation.asd` lists explicit per-file dependencies; add new files there):

1. `lft.lisp`: `LFT` is `(ax+b)/(cx+d)`; `BILFT` is `(axy+bx+cy+d)/(exy+fx+gy+h)`. Both have integer coefficients and are **funcallable instances**: `(funcall lft x)` dispatches through the generics `funcall-lft` / `funcall-bilft`, and later files add methods to them. Applying an LFT to a number evaluates it, to an LFT or BILFT composes, to an `lft-stream` transforms the stream.
2. `lft-stream.lisp`: `LFT-STREAM`, a real number as a lazy infinite composition of LFTs. Also holds the series/continued-fraction expansions for rational arguments (`%exp-rat`, `%log-rat`, `%rat-atan`, `ramanujan-pi-stream`).
3. `binary-expression.lisp`: `BINARY-EXPRESSION`, a BILFT plus two delayed input streams, used whenever two streams are combined. Also Potts' expression trees for functions of a stream (`%exp-lft-stream` etc.), infinite trees of BILFTs. Only `%rat-tan` (which borrows the tangent tree) and the tests use them now; layer 5 has a faster method.
4. `cf-stream.lisp`: `CF-STREAM`, continued-fraction coefficients, convertible to and from `LFT-STREAM`.
5. `lft-arith.lisp`: user-facing `exp`, `log`, `expt`, trig and hyperbolic functions, comparison and integer division (`<`, `=`, `max`, `floor`, `mod`, …) of streams, and constants such as `pi`. This layer does argument reduction (halving, reciprocals, negation, and for huge arguments subtracting a multiple of `log2` or `pi`) to get into the domain of the `%`-prefixed kernels, whose `check-type` forms state those domains. `exp`, `log`, `tan` and `atan` of a *stream* split the argument into a rational approximation, which goes to the rational kernel, and a tiny remainder treated the same way, doubling the precision each time. The remainder's stream is wrapped in `bounded-lft-stream`, which bounds it without computing it; without that the recursion would not end.

### Refine / emit

Everything rests on one loop. A predicate or decomposition on an LFT or BILFT looks only at its coefficients and assumes the unknown input lies in [0, ∞]. If the answer is not yet determined, the caller absorbs another term from the input (`refine-lft-stream`, `refine-disjoint`) and tries again. This is written in continuation-passing style: `lft-minus-p`, `lft-truncate`, `try-decompose-digit` and similar take `if-yes` / `if-no` / `if-unknown` thunks. The stream versions (`lft-stream-minus-p`, etc.) pass the *refined* stream to the receiver; use that one so the work is not repeated.

Output is emitted as digit LFTs of any number of bits (`lft-digit`). `try-decompose-digit` works out from the corners of the range how many bits are already determined and emits them all at once, but it never asks for more input in order to make a digit bigger: `%sqrt-lft-stream` consumes its own output, and the split-argument remainders must not be forced early. Huge and tiny values are emitted as a power of two first (`try-decompose-scale`), which cancels out of the coefficients.

With large coefficients, deciding whether to refine can cost more than refining. Compare fractions with `products<`, which looks at the leading bits first, and use `refine-to-precision` rather than a full-size test after every term.

### Termination

- Comparing two exactly equal irrational values, or testing one for zero, never terminates. This is inherent to exact real arithmetic.
- Exact rational values are finite streams. When one is exhausted, refinement substitutes x = ∞ and the LFT or BILFT collapses to a constant. The ordinary sign and range tests cannot resolve that shape, so the code checks `exact-constant-value` first (`lft-truncate` and `lft->double` check inline; `exact-infinity?` covers an infinite constant). New predicates or decompositions need the same check or they can loop forever.
- A stream can also be constant although it has infinitely many terms, because its first LFT ignores x, for example (0x + 13)/(0x + 2). A BILFT must not absorb such a term as it is (it is 0/0 at infinity); `call-with-first-term` handles it.
- `the-empty-stream` is NIL, not an `lft-stream` or `cf-stream`. Check `empty-stream?` before calling methods specialized on those classes.
- Comparisons test the sign of the difference. They also accept the same (`eq`) object on both sides, so `(= pi pi)` is true, but `(= (sqrt 2) (sqrt 2))` does not terminate.
- To choose between methods whose domains overlap, use `lft-stream-split` with two limits, not a comparison with one number, which hangs if an irrational computation lands exactly on it.
- Printing an `lft-stream`, `cf-stream` or `binary-expression` computes its decimal digits, so printing (including in error messages or a debugger) can hang. Binding `lft::*print-lft-stream-as-decimal*` to NIL turns this off for `lft-stream` only.

## Package pitfalls

`package.lisp` shadows much of `COMMON-LISP`:

- Arithmetic and numeric functions come from `GENERIC-ARITHMETIC`. Extend binary `+` and `*` by adding methods to `add2` and `multiply2`, not to `+` and `*`. The generic operators are several times slower, so the coefficient arithmetic in `lft.lisp`, which is all on integers, uses `cl:+`, `cl:*` and so on; keep it that way.
- `RATIONAL` is shadowed, so write `cl:rational` in type specifiers and method specializers. Likewise `cl:stream` for output streams (`STREAM` is the lazy stream class) and `cl:*` in compound type specifiers.
- `LET` is `NAMED-LET`'s; `DEFUN`, `FUNCALL`, `LET*` and `MULTIPLE-VALUE-BIND` are from `SERIES`.
- Constant LFTs such as `lft-identity` use `(if (boundp 'x) x (make-lft …))`. Editing the coefficients has no effect in a running image; restart it.

The test package repeats the shadowing list, so a change in `package.lisp` may need the same change in `tests/package.lisp`.

Combining a float with an `lft-stream` takes the float at its exact value and gives an `lft-stream`. For the sign of a stream use `negative?` or `signum`; `minusp` and `plusp` are the `COMMON-LISP` functions and take only real numbers.

## Conventions

- `%` prefix: internal kernel with preconditions on its arguments; do not export.
- Style is functional: tail recursion or named `let`, `fold-left`, and CLOS dispatch. Do not use `loop`.
- Create lazy streams with `cons-lft-stream` / `cons-cf-stream` / `delay-lft-stream`, which delay the tail.
- Use uppercase strings as package designators: `(in-package "LINEAR-FRACTIONAL-TRANSFORMATION")`.
- Tests deliberately use internal symbols (`lft::foo`). There is one test file per source file, except that `tests/tests.lisp` covers `lft.lisp`; `integration-tests.lisp` covers cross-layer behaviour. These are all in the suite `lft-suite`.
- Wrap a test that could hang in `guarded` or `guarded-double` (`tests/helpers.lisp`), which turn a hang or an error into an ordinary failure.
