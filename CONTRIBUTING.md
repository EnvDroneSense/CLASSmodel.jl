# Contributing

Thank you for your help with CLASSmodel.jl. This note gives the rules for a change.

## Layout

| Folder | Content |
|:-------|:--------|
| `src/io/` | `ModelInput`, `validate`, `input_info`, the flux shapes (`fluxes.jl`), lapse rates (`lapse.jl`), presets (`presets.jl`), the output table, `output_info` |
| `src/core/` | `ModelState` and the time loop (`init_model`, `step!`, `run_model`) |
| `src/physics/` | one file for each component: mixed layer, radiation, surface layer, land surface, A-Gs, cumulus, chemistry; also `reactions.jl` (the reaction table) and `thermo.jl` (humidity functions) |
| `test/` | one test file for each component |
| `docs/` | the documentation (Documenter.jl), one page for each topic in `docs/src/`, in the folders `using/`, `model/`, `reference/` and `about/` |

## Tests

Run the full test suite before you commit. It includes the Aqua and JET checks.

```bash
julia --project=. -e "using Pkg; Pkg.test()"
```

For a small change, run one test file. This command runs the chemistry tests. It works for every
test file except `test_quality.jl`, which needs Aqua and JET from the test environment: run that
file with `Pkg.test()`.

```bash
julia --project=. -e "using CLASSmodel, Test; include(\"test/test_chemistry.jl\")"
```

Write one test for each real behaviour. Do not add a test that repeats another test.

## Code style

- CI formats the code with JuliaFormatter 1. The settings are in `.JuliaFormatter.toml`. Format before you commit:

  ```bash
  julia -e "using Pkg; Pkg.add(name=\"JuliaFormatter\", version=\"1\"); using JuliaFormatter; format(\".\")"
  ```

- Keep the line endings of the files you edit. Git stores LF. A Windows checkout can use CRLF.
- Write one line for the non-obvious reason in a comment. Use at most two more lines.
- Keep docstrings short. Document a public name with its signature and one short description.

## CHANGELOG

A change of behaviour needs an entry in `CHANGELOG.md`, under `[Unreleased]` (add the heading
after a release). Use the section
names given at the top of that file. A change that only touches the docs or the tests needs no entry.

## Add an input

1. Add the field to `ModelInput` in `src/io/input.jl`, with a default, a unit and a one-line comment.
2. Add a rule to `validate` if the value can be wrong.
3. Add an entry to `INPUT_INFO` in `src/io/input_info.jl`. The keys must follow the order of the `ModelInput` fields.
4. Add the field to the table in the `ModelInput` docstring.
5. Use the field in the physics code.

## Add an output

1. Add an entry to `BASE_INFO` in `src/io/output_info.jl`. The order of the entries is the order of the columns.
2. Write the value in `store!` in `src/io/output.jl`.

## Add a switch or a physics module

1. Add the `sw_` field to `ModelInput`, as for an input. The default is `false`.
2. Put the physics in a file in `src/physics/`. Add it to the `include` list in `src/CLASSmodel.jl`.
3. Add the state it needs to `src/core/state.jl`.
4. Call the new function from `compute!` or `integrate!` in `src/core/model.jl`.
5. Add a test file in `test/` and include it in `test/runtests.jl`.
6. Add the switch to the table in `docs/src/model/switches.md`.

## Documentation

Build the docs from the repository root:

```bash
julia --project=docs -e "using Pkg; Pkg.develop(path=\".\"); Pkg.instantiate(); include(\"docs/make.jl\")"
```

## Release

1. Set `version` in `Project.toml`. Check that `docs/Project.toml` accepts it in `[compat]`.
2. In `CHANGELOG.md`, rename `[Unreleased]` to the version and set the date.
3. Run the full tests, the docs build and the format check. Merge to `main` with green CI.
4. Comment `@JuliaRegistrator register` on the commit, with the release notes (a breaking version needs them).
5. TagBot makes the tag and the GitHub release. Then check that the `stable/` docs exist.
6. Add the Zenodo DOI to `CITATION.cff` and the README, if Zenodo is on.
