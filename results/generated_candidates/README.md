# Generated candidates and verification results

Updated 30 November 2026.

## Larger verification study

Each file below contains all 1,000 generated candidates from one model, including their initial coordinates, predicted period, original integration, period search, and independent confirmation results where performed. Decimal strings are preserved without rounding. Read them as strings or arbitrary-precision numbers; ordinary spreadsheet floating-point values cannot retain all digits. These six campaigns contain 6,000 candidate records; all 6,000 original integrations completed. One candidate had its subsequent period-refinement process cancelled by the user.

| Model | Domain | Generated | Full test processes completed | Refinement cancelled | Confirmed state error < 1 | Data |
|---|---|---:|---:|---:|---:|---|
| 1: Global, float32, 4 coupling layers | Global | 1000 | 999 | 1 | 59 | [CSV](model_1_global_float32.csv) |
| 2: Region 5, 4 coupling layers | Region 5 | 1000 | 1000 | 0 | 58 | [CSV](model_2_region5.csv) |
| 3: Global, 8 coupling layers | Global | 1000 | 1000 | 0 | 62 | [CSV](model_3_global_8_layers.csv) |
| 4: Global, 16 coupling layers | Global | 1000 | 1000 | 0 | 59 | [CSV](model_4_global_16_layers.csv) |
| 2*: Global, T* input, 8 coupling layers | Global | 1000 | 1000 | 0 | 78 | [CSV](model_2star_global_Tstar.csv) |
| Global, 100 coupling layers, 4 hidden layers per coupling network | Global | 1000 | 1000 | 0 | 66 | [CSV](model_global_100_layers.csv) |

[Machine-readable model summary](verification_summary.csv).

### Verification settings and field definitions

- Initial integrations: adaptive RK4, `dps=50`, `atol=rtol=1e-15`, one proposed period, classification threshold `0.001` with a strict `<` comparison.
- Period search: 33 equally spaced evaluation times in `[0.9T, 1.1T]`. An interior minimum was refined using a golden-section search; endpoint minima were left at the boundary. The relative time-interval tolerance was `1e-12 T`.
- Independent confirmation: integrate again from the initial state to the selected period using `atol=rtol=1e-18`, `dps=50`, only when the search state error was at most 10.
- `original_*` and `confirmation_*` contain the actual recorded results of those integrations. `period_search_state_error` is the search minimum at the original tolerance; `refined_T` is the selected time, including an endpoint time for boundary minima. Read these fields together with `period_search_status`.
- State error is the Euclidean norm of the complete position-and-velocity difference from the initial state: `sqrt(position_error^2 + velocity_error^2)`. Shape error is retained separately.
- `final_state_error` uses the independent confirmation when one exists, otherwise the original integration (or its last saved partial state for a cancelled run). The latter is explicitly marked `original_partial`. `final_error_source` states which result is used. An original result without confirmation must not be treated as a confirmed refined result.
- `not_verified` is a completed period-search/confirmation outcome that did not meet the periodicity criterion. It is not an interrupted integration. `boundary_minimum` and `confirmation_skipped_high_error` are intentional terminal search outcomes.
- Empty confirmation fields mean no completed confirmation is available. The candidate with a cancelled refinement is `OLD_GLOBAL_NEW_000570`; its original integration completed and is retained. Pauses and resumed segments are not exported as separate candidate tests.
- `candidate_id` is the full unique identifier. Six-digit `candidate_number` values are only unique within a model/generation; use the full ID when joining files. `origin_candidate_id` links earlier aliases where recorded.
- Bodies 2 and 3 initially occupy `(-0.5, 0)` and `(0.5, 0)`; body 1 initially occupies `(x, y)`. All initial velocities are zero and all masses and `G` are one. The bodies subsequently move under mutual gravity.
- `T_star` denotes `T* = T |E|^(3/2)`. Only Model 2* used this quantity as the generated time feature; its ordinary period `T` was recovered before integration.
- Integrations used the recorded Python/mpmath or C++ RK4 trial backend in their original campaigns. This publication aggregates saved results and does not rerun or modify the calculations.

No energy, momentum, angular-momentum or centre-of-mass monitoring columns are included.

## Earlier candidate studies

[Older global list with updated testing results](generated_ic_candidates_old_version.csv) contains all 97 originally exported model outputs. The original `x`, `y`, `T` and `T_star` strings are unchanged. Of these, 94 passed the geometry filter; `IC_000002`, `IC_000054` and `IC_000071` are retained with `excluded_geometry` status. Thirty eligible candidates were used in the initial detailed study, and the other 64 in the later pilot. Some of the initial 30 integrations were interrupted: read `status`, `result_stage`, `evaluated_T`, tolerances and threshold together with the error values. An incomplete result is an error at the saved stopping state, not at a completed period. The `T` column always remains the original generated prediction, while `evaluated_T` identifies the period used in the displayed result.

[Pilot Region 5 results](pilot_region5_unrounded.csv) contains 97 candidates tested with the unrounded initial coordinates. These are separate from the subsequent 1,000-candidate Region 5 campaign. Their recorded tolerances and thresholds are provided in the CSV.

[Historical final result table for the initial 30 candidates](../new_candidates/new_candidates_final_results.csv) and [LaTeX table of their generated inputs](norm_flow_original_candidates.tex) remain available.

## Additional generation exports

[Generation export manifest](generation_exports_manifest.csv) links the other saved candidate exports, including early regional/global training tests and C++ training comparisons. The manifest records source-relative locations, row counts, and SHA-256 hashes. Identical source files share one published file. These exports overlap with some larger campaigns and must not be summed as additional independent tested candidates.

These files preserve their generation-time `status` field; `pending` there is historical generation metadata, not a current verification status. Use the model result files above for testing outcomes. For earlier Region 5 exports, coordinates were rounded before export, while the pilot verification used the unrounded coordinates in `pilot_region5_unrounded.csv`; those are distinct numerical inputs. Machine-local `model_file` paths have been omitted from the published exports. Source and published hashes therefore differ when that column was present. Decimal values and IDs are unchanged.
