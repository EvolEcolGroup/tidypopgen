# Paths for the benchmarks on manica01 (source this file); each can be set
# beforehand (e.g. BENCH_ROOT for a new job)
export BENCH_ROOT=${BENCH_ROOT:-$HOME/project_temp/claude/tidypopgen/cr_cpp}
export BENCH_DATA=${BENCH_DATA:-$BENCH_ROOT/data}
export BENCH_ARTICLE_DATA=${BENCH_ARTICLE_DATA:-$HOME/git/tidypopgen/vignettes/articles/data}
export BENCH_AADR_GT=${BENCH_AADR_GT:-$HOME/project_temp/claude/rnorne/article_data/aadr/aadr_v62.0.p1_1240k.gt}
export TMPDIR=${BENCH_TMPDIR:-$BENCH_ROOT/rtmp}
