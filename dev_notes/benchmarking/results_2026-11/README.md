# Benchmark summaries of the C++ review (manica01, 28 Nov 2026)

One CSV per phase of the timing windows (`bench_summary.R`): columns
`dataset, fn, threads, med_A, min_A, max_A, med_B, min_B, max_B,
ratio_B_A, same_output, errors`, elapsed seconds, medians and ranges of 3
runs of each build in the order A B B A A B. `same_output` says whether
the digests of all runs agree. The `window_*.log` files are the logs of
the windows (phases, start and end times, load), and `king_prof/` holds the
per-process hardware counters of KING (`king_counters.sh`; build, threads,
group, event, count; three calls plus loading).

Builds (each installed from a `git archive`, -O2):

| label | commit | what |
|---|---|---|
| dev | `29603e19` | `dev`, the base of the review |
| pw | `0d45dd61` | `cr_cpp_pairwise` at window 1 |
| pw7f | `7f32cad4` | pw without the `ld_pack()` experiment |
| kn | `391a09af` | `cr_cpp_kernels` at window 2 |
| kn7 | `c7f106db` | kn before item 7 (shared block loop of the population statistics) |
| pw2 | `2793a4ed` | pw with the loops of the row kernels aligned |
| cr2 | `ab582c06` | `codereview_cpp` after merging the three area branches |
| cr3 | `41337fe9` | cr2 plus the single-group fixes of the per-locus kernels |
| unr | `0e0e7537` | cr3 plus the word loop of the row kernels unrolled twice |
| unr2 | `783116ec` | unr plus the loops of the AVX2 KING kernel aligned (reverted) |
| al | code of `0f1c3a42` | unr plus the planes buffer on a 64-byte boundary |

Phases (A against B):

| files | A | B |
|---|---|---|
| `w1_aadrdg_pw`, `w1_hgdp_pairwise`, `w1_rad_kia`, `w1_sgdp_kia` | dev | pw |
| `w1_ldpack_*` | pw7f | pw |
| `w2_*_locus`, `w2_*_grouped` | dev | kn |
| `w2_item7_*` | kn7 | kn |
| `w3_*` | dev | pw2 |
| `w4_rd_*`, `w4_hgdp_pairwise` | dev | cr2 |
| `w4_*_cr3` | dev | cr3 |
| `w5_*` | dev | unr |
| `w6_*` | dev | unr2 |
| `w6b_king_cr2_unr`, `w6b_king_cr2_unr2` | cr2 | unr, unr2 |
| `w6c_aadrdg_king_unr_unr2` | unr | unr2 |
| `w7_*` | dev | al |
