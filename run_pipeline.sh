#!/usr/bin/env bash
set -euo pipefail

workflow_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$workflow_dir"

snakemake_env_name="cq_snakemake_env"
graph_dir="$workflow_dir/graphs"
mkdir -p "$graph_dir"

activate_snakemake_env() {
    if [[ "${CONDA_DEFAULT_ENV:-}" == "$snakemake_env_name" ]] || \
       [[ -n "${CONDA_PREFIX:-}" && "$(basename "${CONDA_PREFIX}")" == "$snakemake_env_name" ]]; then
        return 0
    fi

    if ! command -v conda >/dev/null 2>&1; then
        echo "ERROR: conda is not available, so '$snakemake_env_name' cannot be activated." >&2
        exit 1
    fi

    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    if ! conda activate "$snakemake_env_name"; then
        echo "ERROR: activation of '$snakemake_env_name' failed." >&2
        exit 1
    fi

    if [[ "${CONDA_DEFAULT_ENV:-}" != "$snakemake_env_name" ]]; then
        echo "ERROR: '$snakemake_env_name' is not active after conda activation." >&2
        exit 1
    fi
}

require_dot() {
    if ! command -v dot >/dev/null 2>&1; then
        echo "ERROR: Graphviz 'dot' is required to render DAG/rulegraph/filegraph PDFs." >&2
        exit 1
    fi
}

render_graph() {
    local mode="$1"
    local outfile="$2"
    shift 2

    require_dot
    snakemake --snakefile Snakefile "$@" --use-conda --conda-frontend conda | dot -Tpdf > "$outfile"
}

activate_snakemake_env

# Graphs are useful for teaching, so create them before the run as well.
render_graph dag "$graph_dir/dag.pdf" --forceall --dag
render_graph rulegraph "$graph_dir/rulegraph.pdf" --rulegraph
render_graph filegraph "$graph_dir/filegraph.pdf" --filegraph

snakemake \
    --snakefile Snakefile \
    --use-conda \
    --conda-frontend conda \
    --cores all \
    --printshellcmds \
    --keep-going \
    --keep-incomplete \
    --rerun-incomplete \
    --latency-wait 60