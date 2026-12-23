<!-- sciml-agents-guide v0.2.1 sha256:1421be3b5816 generated, do not edit; repository rules are in AGENTS.repo.md -->
# Agent guide for DifferentialEquations.jl

This repository has no rules of its own yet. When it does, they are in `AGENTS.repo.md`, and they win where they differ from this file.

_SciML shared guide v0.2.1, generated from the guide the SciML maintainers share across the SciML and JuliaSymbolics repositories. The whole file is replaced at each update, so do not edit it: to change it, open an issue in this repository._

This guide is for anyone writing or reviewing code in this repository, people and coding agents alike. It says what maintainers expect from a pull request and how the automated review works.

## Before you write code

- Read the issue, the repository's `CONTRIBUTING.md` and the tests next to the code you will change. The [SciML Style Guide](https://github.com/SciML/SciMLStyle) and [ColPrac](https://github.com/SciML/ColPrac) apply to every repository here.
- Search before you build. A helper you are about to write probably exists already: in this package, in a dependency it already loads (SciMLBase, SymbolicUtils, ArrayInterface, RecursiveArrayTools, ...) or in Base. Check the current release of each package you touch, since new APIs land often. Maintainers often send pull requests back for reimplementing a function that already exists.
- Search the open pull requests for the same fix before you open one. A duplicate wastes reviewers' time; review or build on the open one instead.
- Fix a problem in the package that owns the code, then raise the compat bound downstream, rather than working around it downstream.
- Keep one topic per pull request. Put formatting, renames and dependency bumps in their own pull requests, apart from behavior changes.

## Make the smallest change that works

- Before you open the pull request, try the smallest version that meets the goal: reuse what the dependencies provide and drop everything the goal does not need. Say in the description what you considered and cut.
- Size the change to the feature. A long implementation of a small extension gets sent back as overkill, and so does a deep stack of helpers for a simple operation. Prefer an established package to a new implementation of a numerical method.
- A smaller version that passes the same tests is a required change, not polish. Reviewers ask for it before merge.
- Do not change existing checks or behavior that the fix does not need.
- Do not touch unrelated files. Out-of-scope problems you notice go in a separate issue.
- Removing or replacing something removes every reference, shim, flag and test that served only it.

## Write code the maintainers will merge

- Use only the public API of other packages and of Base: names that are exported, declared `public` or documented, reached through the module that owns them. If what you need is internal, propose a public API upstream. A pull request that starts using another package's internals (calling, extending or importing an internal name, or reading an undocumented field) needs a maintainer's approval and is always rated high risk, however small it is, because any release of that package can break it. Name each internal and why there is no public way in the description.
- Watch the complexity of anything that walks a tree, an expression or a graph. Do not walk the same subtree more than once: share one cache across all recursive calls instead, or the cost can grow exponentially with depth. Accumulating with `sum`, `prod`, `vcat` or repeated `+` over a growing collection is often quadratic; use the package's batch builder.
- Keep code inferable. Give struct fields concrete types (parameterize the struct rather than use `Union{Nothing, Vector}`), use typed containers (`Expr[]`, not `Any[]`), and do not choose between differently typed values with a ternary; write a loop in each branch instead.
- Avoid closures in hot code. A closure that captures a variable assigned more than once boxes it and defeats inference; if one stays, check `@code_warntype` for `Core.Box`.
- Hoist allocations (`Dict`, `BitSet`, buffers) out of loops. Write `get!(Vector{Int}, d, k)` rather than `get!(d, k, Int[])`, which allocates on every call.
- Use `@nospecialize` on arguments of large, generic, rarely hot functions (such as `Expr` walkers) to cut compile time, with manual dispatch for the common cases.
- Build error messages with `lazy"..."` (a `LazyString`), so the message costs nothing unless the error is thrown, and throw a specific exception type such as `ArgumentError`.
- Represent a closed set of options with an enum (`EnumX.@enumx`) or singleton types, not strings or symbols that a typo silently misses.
- For an options or settings type with many fields, use a `Base.@kwdef` struct with defaults rather than positional construction. Make an algorithm choice a field of the algorithm struct with a default, not a hard-coded inner algorithm. A function that only builds a type is that type's constructor.
- Do not add methods to functions you do not own on types you do not own (type piracy); define your own type. Do not subtype `Function` without a reason.
- When generating code, build an `Expr` and `append!` to its `args` rather than splatting into `Expr(head, xs...)`.
- Keep code generic: respect the element type of the inputs (dual numbers, `Float32`, `BigFloat`), avoid scalar indexing that breaks GPU arrays, and do not hard-code `Float64`.
- Put optional integrations in package extensions (`[weakdeps]` and `ext/`), not in hard dependencies. Code for a package that is already a hard dependency goes in the main source, not an extension.
- Depend on a feature of another package through a `[compat]` bound, not a runtime probe of its internals.
- Keep new public API minimal. A hook that several solver packages need is defined once in SciMLBase. A new extension point gets a changelog entry, a documented contract and a named consumer.
- Make a name `public` (or export it) instead of adding it to a QA ignore list.
- Give every new public name a docstring and add it to the docs pages. Comments explain constraints that the code cannot show. Describe what the code does now; change history belongs in commit messages and the pull request.

## Compatibility and releases

- Removing, renaming or changing the behavior of a public, exported or documented name is a breaking change. New public API is a minor release, a fix is a patch. Before 1.0, `0.x` to `0.(x+1)` is the breaking step.
- A breaking (major) release always needs an explicit decision by the maintainers, with the concrete breaking change named. Do not propose one to tidy up an interface.
- A call to a dependency must work at the lowest version allowed in `[compat]`. Raise the lower bound when you use a newer API.
- An exact bound such as `Foo = "= 1.2.3"` is a deliberate pin. Do not widen or remove it.
- Never delete a `@reexport` to satisfy a QA check: that silently removes names from the package's public surface. Replace it with an explicit `export` list of the same names and allow them in the QA configuration, as [Sundials.jl#553](https://github.com/SciML/Sundials.jl/pull/553) does.
- State the license of any new dependency in the pull request. A GPL or LGPL dependency in a permissively licensed package needs a maintainer's decision first.
- In a repository with sublibraries under `lib/`, a sublibrary that starts using a new API of a sibling raises its compat lower bound on that sibling in the same pull request.

## Tests and evidence

- A bug fix comes with a regression test that fails on the code before the fix and passes after it. Keep both outputs for the pull request description. If you cannot make the test fail without the fix, you have not identified the bug yet.
- Test the behavior that was broken, not an incidental symptom such as printed output, and put the test in the file for the feature it tests. Do not add tests that cover nothing new.
- Expected values come from an independent source (a reference solution, a known identity, a higher-precision computation), never from the new code's own output.
- Never weaken a test to get a green run: no new `@test_broken` or `@test_skip`, no `try`/`catch` around a failing test, no loosened tolerances or expected values, no `warnonly` or `doctest = false` in the docs build. If a failure cannot be fixed, say so in the pull request.
- Numerical changes need accuracy or convergence evidence against an independent reference. Performance claims need before and after timings and allocation counts from the same machine. A change to a hot path (stepping, solving, simplification) needs benchmarks showing no runtime or allocation regression on the plain case it does not target. Changes that touch automatic differentiation need the derivative checked as well as the value.
- Code whose speed matters comes with a [JET](https://github.com/aviatesk/JET.jl) test, so a later change cannot quietly make it dynamic: `JET.@test_opt target_modules = (ThisPackage,) f(args...)` fails on runtime dispatch and captured-variable boxes inside this package. Use `@inferred` as well where the return type matters.
- Code that must not allocate (in-place functions, inner loops, per-step work) comes with an [AllocCheck](https://github.com/JuliaLang/AllocCheck.jl) test: `@test isempty(AllocCheck.check_allocs(f!, (Vector{Float64}, Vector{Float64})))` checks every path of the compiled method, where `@allocated` only sees the one call you ran.
- Put both kinds of test where the repository keeps its existing ones, usually the QA group (`test/qa/`), with JET and AllocCheck as test dependencies only.
- The QA tests (Aqua, ExplicitImports, JET and the rest of the group) pass before review. Fix what they report; a new ignore-list entry or `@test_broken` needs a reason in the pull request that a maintainer accepts.
- Before pushing, run the formatter (`runic`), `typos`, the QA group (`GROUP=QA`), the test group that covers your change and, when docstrings or public API change, the docs build (`julia --project=docs docs/make.jl`). Test groups are declared in `test/test_groups.toml` and selected with `GROUP=<Name> julia --project -e 'using Pkg; Pkg.test()'`; some repositories use their own variable, so read `test/runtests.jl`.
- "I ran this and saw that" is the only evidence that something works. Put the commands and the tail of their output in the pull request. If a check also fails on the default branch, show that run too.

## What reviewers check

Reviews here, automated and human, look for:

- **Does it deliver?** Every case the pull request promises is reproduced, and the regression test fails without the fix for the stated reason.
- **What stopped working?** Valid calls that worked before, varied one feature at a time: other element types, in-place and out-of-place forms, sparse and dense inputs, GPU arrays, AD, extensions and user callbacks.
- **New dispatch or shortcuts:** the fallback path still works for a type that implements only the documented interface, and options are honored on the specialized path.
- **New calculations:** intermediates that can become invalid on ordinary inputs (division by zero, overflow, lost precision), checked against an independent reference.
- **Caches and shared state:** what still aliases, what is overwritten, and whether repeated calls after a parameter change give fresh answers. A committed test catches the corruption.
- **Size of the change:** reimplemented helpers, extra machinery the goal does not need, repeated walks and quadratic accumulation.
- **Performance tests:** JET tests for inference and AllocCheck tests for allocations on the code whose speed matters, and a passing QA group.
- **Contracts:** new use of another package's internals, public API changes and SemVer, compat lower bounds, licenses, docstrings for new names, and weakened or skipped tests.

A finding blocks the merge only when the pull request introduces it and it is major: wrong results, a crash, a broken use that worked before, or a major performance regression. Pre-existing defects, polish and missing extras go into follow-up issues.

## Pull requests and commits

- Explain what the pull request does and why, how you tested it (commands and output), failing-before and passing-after output for fixes, what you left unverified and any judgment calls. Put `Closes #123` on a line of its own.
- If a coding agent wrote or co-wrote the change, say so in the description, with the tool and model. Never hide it.
- Commit messages: an imperative summary of at most 72 characters, a blank line, then what and why. Keep issue and pull request references in the pull request description.
- Never force-push over commits you did not write. To bring a moved default branch into a branch others have pushed to, merge it; rebase only a branch that is yours alone.
- Open the pull request as a draft until the checks above pass.

## The automated review (SciMLFactory)

The SciML maintainers run an automated system, SciMLFactory, that reviews pull requests and also writes some. Its comments and pull requests come from the `@ChrisRackauckas` account, open with a line saying an AI agent wrote them, and end with the harness and model that did. Chris has not read them unless they say so.

- **Welcome.** On a new pull request it posts one welcome comment. It reviews the current head after a week without activity from the author or a maintainer. It pushes to your branch only after two weeks without that activity, or when you ask with `/factory fix`.
- **Commands.** Post these at the start of a line, as plain text (not in backticks or a quote):
  - `/factory review` asks for a review of the current head.
  - `/factory fix` lets it push fixes to your branch.
  - `/factory hands-off` stops it pushing and re-reviewing until you post `/factory review` or `/factory fix`.
  - `/human <question>` asks for a maintainer; `/human override <reason>` contests one of its decisions.
  - In Git Bash, type `//factory review` or set `MSYS_NO_PATHCONV=1`.
- **Reviews.** Each review names its round and the commit it read, and ends with a verdict:
  - `MERGE`: no blocking findings.
  - `CHANGES`: numbered blocking findings, each with a priority (P0 to P3) and whether the pull request introduced it.
  - `SPLIT`: part of the change is ready, the rest should move to a follow-up.
  - `DECISION`: a maintainer must settle a design or API question.
  - `UPSTREAM`: the real fix belongs in another package.
  - `REJECT`: the approach cannot be fixed into a mergeable state; the review names one that can.
- **Answering findings.** Fix a finding with a commit and a regression test that fails without the fix. If you disagree, reply in a comment that names the finding number and gives your evidence: the next round must read your reply and either withdraw the finding or answer your argument. Then post `/factory review`. Do not widen the pull request to answer an out-of-scope finding; those become follow-up issues.
- **Large changes.** A large pull request also gets a simplification check. If a smaller version passes the same tests, you will be asked to adopt it.
- **Limits.** Automatic reviews stop after five rounds, and a maintainer takes over. "No blocking findings" is not an approval: maintainers often find more, and only a maintainer merges. A maintainer who asked to re-review a changed pull request gets to before it merges. Where a maintainer's comment and an automated finding disagree, follow the maintainer.

## Differential equation solvers

- In OrdinaryDiffEq, StochasticDiffEq and DelayDiffEq, a new method follows the existing layout: the algorithm type with its traits (`alg_order` and the others its siblings define), a constant cache for out-of-place problems and a mutable cache for in-place ones built by `alg_cache`, and `perform_step!` for each cache. Copy the structure of the closest existing method in the same sublibrary.
- Keep `perform_step!` allocation-free for in-place problems: write into the cache with `@..` (FastBroadcast) and wrap stepping functions in `@muladd`. Check with `@allocated` on a warm integrator.
- Test the order with `DiffEqDevTools.test_convergence` and compare the estimated order with the method's theoretical order. Accuracy alone at one step size is not evidence.
- Keep defaults (default algorithm choice, controllers, tolerances, initialization) unchanged unless the pull request is about them. A default change needs work-precision diagrams at matched achieved error, including rejected steps and stiff problems, and a maintainer's decision.
- Respect the problem's types: `u0` and `tspan` element types (including dual numbers, `Float32` and units), in-place and out-of-place forms, and arrays that are not `Vector` (GPU arrays, `ComponentArray`, `ArrayPartition`).
- Where solvers live in sublibraries under `lib/`, change the sublibrary that owns the method, run its test group, and raise compat lower bounds on sibling sublibraries whose new API you use.
- A new hook or extension point documents its contract for implementers (for example: copy values it keeps, never modify the integrator, never trigger extra saves), matching the corresponding hooks in OrdinaryDiffEqCore and Sundials.
- Do not create method specializations from runtime booleans (`Val(in_solve)`); key them on the property that matters, so the first manual `step!` does not recompile.
- Event handling changes get regression tests for coinciding events, such as a user `add_tstop!` at the time of a real event. Allocation tests run the warmup and the measurement in a fresh task, so task-local state does not skew them.
