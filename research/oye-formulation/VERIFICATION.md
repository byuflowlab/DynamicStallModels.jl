# Verification record

Windows, Julia 1.13.1. The root project manifest is dated for Julia 1.11.5. The research runs and focused regression used the root environment (CurveFit 0.6.1, FLOWMath 1.0.0, ForwardDiff 1.0.1, Roots 2.2.8, SciMLBase 2.102.1 and StaticArrays 1.9.13).

| Executed check | Baseline | Patched |
|---|---:|---:|
| Research invariants | 84 passed | 84 passed |
| New focused Øye regression | Baseline simulation reproduces the singularity | 25 passed |
| Active full package suite, comparable recovered environment | 11 passed, 3 errors | 36 passed, 3 errors |

The upstream test manifest contains machine-specific absolute paths. The first run using cached dependencies failed during package loading. The comparable runs used the previous isolated BYU test environment with pinned OpenFASTTools source at `b16ff261855030b184868c1eafcc3ba8830b50b8`, and a cached environment providing DifferentialEquations. A process-local Windows workaround replaced Julia’s false-negative readability check by an actual file-open check, which still uses the host’s file permissions. Neither environment nor workaround is part of the package change.

Both complete active runs reached the same three pre-existing errors: Airfoil Methods, NoModel, and the AeroDyn/Gonzalez test group. Each throws an `UndefRefError` through `Base.getproperty(::Vector{Airfoil}, ...)` in `src/airfoils.jl:374` on uninitialized array elements. The open base fix referenced by PR #38 is separate. The 25 additional passing assertions are entirely the Øye regression. The complete upstream suite does not pass at this master SHA under Julia 1.13.1.

All 11 generated SVGs parsed as valid XML. The nominal BYU finite sample comparison used exact Float64 equality on outcomes already finite in the baseline.
