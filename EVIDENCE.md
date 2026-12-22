# Evidence map · manuscript 25

Paths below start at verification/ unless otherwise indicated. The work meter and the velocity report are different experimental protocols. Keep their data and claims separate.

| Passage | Numerical input or procedure | Scope |
| --- | --- | --- |
| Sections 2–3, Supplement S1–S3 | auditbase/README.md and certificate17.zip inside Paper2_CNSNS_Verification18.zip | At fixed feedback, the drive delay is four ticks and the decision is at tick 48. The upper bound assumes the contrast arrives on time. |
| Equations (4)–(6), (29)–(30), (69) | auditbase/summary.json and branch_summary.csv | Hard constraints are distinct from the hold target. 1.04 minus 0.987208 is the separation of bounds, not a percentage. |
| Equation (20) to (26) | cert/verify_prefix.py, cert/inputs/fixed/proof/templates.npz, cert/inputs/fixed/verification/ | Work readings at 27 and 45 ms. Use the full-precision template entries in S3. |
| Theorem 1 and Corollary 1 | cert/audit.py and auditbase/compare.py | 120 forward/return branches, 6 refined branches, 4,500 displacement comparisons, and 295 whole-tick deadlines. The first certified time on the 200-subdivision grid is 307.705 ms. |
| Theorem 2, Corollary 2 | cert/inputs/fixed/verification/verify10.py, prefix bounds and enclosure tables | The 21 and 3 tick reporting budgets refer to the scheduled reports. The exact transition bias remains unresolved. |
| Fig. 4, Table 2 lower rows | gridaudit/work_panel.py and gridaudit/README.md | 4,320 panel decisions and the offset sweep over 51,216 continuations. The 52,086,672 paired settings reuse records. |
| Fig. 5, Table 2 upper rows | auditbase/F04a.csv, fixed verification tables | Permanent-hold enclosure versus first certified grid time. |
| Table 3, Fig. 6 | gridaudit/audit_pairs.py and simpackage/reference/E1.csv.gz | Late updates and the 894 matched histories. Receiver-side quantization is evaluated separately. |
| Fig. 7 | gridaudit/audit_surfaces.py and E1_surfaces.npz in gridaudit | Timing and accuracy study. |
| Table 4, Figs. 8–9, Tables S6–S15 | simpackage/reference/E2.csv.gz, simpackage/checks/, gridaudit/ and ../verify25.py | For the profile split use corner = 0 or 1 and the linearly interpolated 95th percentile of vpeak in each group. The internal name W339 denotes Selector. Table S15 documents calibration. |
| Fig. 10 and Tables S16–S17 | simpackage/reference/E3.csv.gz, E4.csv.gz, gridaudit/ and ../MATLAB/plot/patch0.csv | Transfer, disturbance sensitivity and the 120-history subset. |
| Table S2 | sensitivity/README.md and sensitivity/check.py | Doubling dynamic measurement bounds leaves return unverified at the original radii. |
| Figures and plotting data | ../MATLAB/plot/, ../MATLAB/draw24.m | Main Figs. 4–10 correspond to F05_work, F04_margin, F07_timing, F08_grid, F09_brake, F10_late, F13_joint. Figs. S4–S13 retain matching numbers. Figs. S14–S17 correspond to F06_update, S15_slope, F12_wave, F11_onset. |

For the full procedures see the respective component README files. A portable run uses stored enclosures and records. Only the native integration commands regenerate the trajectories.