#!/usr/bin/env bash
# Acceptance test for oxo-flow-viralrecon port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PYTHON=${PYTHON:-python3}

source test/lib_preserve.sh
# Dry-run plan output is scratch: stage it under one mktemp directory that
# the EXIT trap removes, instead of leaving PID-named plan files directly
# in /tmp where an early abort leaks them.
DRYRUN_DIR="$(mktemp -d "${TMPDIR:-/tmp}/oxo-viralrecon-dryrun.XXXXXX")"
cleanup_on_exit() {
    local rc=$?
    local restore_rc=0
    rm -f test_np.oxoflow 2>/dev/null || true
    if [ -n "${DRYRUN_DIR:-}" ]; then
        chmod -R u+rwX "$DRYRUN_DIR" 2>/dev/null || true
        rm -rf -- "$DRYRUN_DIR"
    fi
    restore_outputs || restore_rc=$?
    if [ "$restore_rc" -ne 0 ]; then
        echo "ERROR: test/run.sh cleanup could not restore all pre-existing outputs (restore rc=$restore_rc); backup retained" >&2
        if [ "$rc" -eq 0 ]; then
            rc=$restore_rc
        fi
    fi
    exit "$rc"
}
trap cleanup_on_exit EXIT
preserve_outputs results .oxo-flow logs

fail() {
    echo "FAIL: $*" >&2
    exit 1
}

# Print the shell block of the named rule from main.oxoflow (empty if absent).
rule_shell() {
    awk -v rule="$1" '
        $0 == "name = \"" rule "\"" { found = 1; next }
        found && /^shell = """/ { in_shell = 1; next }
        in_shell && /^"""$/ { exit }
        in_shell { print }
        found && /^\[\[rules\]\]/ { found = 0 }
    ' main.oxoflow
}

# The suite asserts `[run` plan states, but oxo-flow's freshness gate skips a
# rule when its complete output set exists on disk. results/ is gitignored,
# so leftovers from a previous live run silently flip those assertions on
# re-runs (CI-fresh clones are unaffected) — start every suite from a clean
# slate, preserving any pre-existing user outputs first.
echo "==> Output preservation safety checks"
bash test/preserve_outputs_test.sh
rm -rf results .oxo-flow logs

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# oxo-flow v0.11.0 prints the plan to stderr; capture both streams
"$OXO" dry-run main.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-dryrun-$$.txt" 2>&1
grep -Eq "would execute|To execute:" "$DRYRUN_DIR/oxo-dryrun-$$.txt"

echo "==> out_dir relocates only the 5 out_dir-aware rules (FastQC/MultiQC)"
OUTDIR_PLAN="$DRYRUN_DIR/oxo-outdir-$$.txt"
"$OXO" dry-run main.oxoflow --samples first:1 --arg out_dir=alt_results > "$OUTDIR_PLAN" 2>&1
grep -q 'alt_results/fastqc/raw/' "$OUTDIR_PLAN" \
    || fail "out_dir did not relocate fastqc_raw outputs"
grep -q 'alt_results/assembly/cutadapt/fastqc/' "$OUTDIR_PLAN" \
    || fail "out_dir did not relocate fastqc_primers outputs"
grep -q 'alt_results/multiqc/multiqc_report.html' "$OUTDIR_PLAN" \
    || fail "out_dir did not relocate multiqc output"
grep -q 'outputs: \["fastp/' "$OUTDIR_PLAN" \
    || fail "fastp must stay workdir-relative (not under out_dir)"
if grep -qE 'alt_results/(fastp|kraken2|variants|reference|fastq|qc|pycoqc|nanoplot)/' "$OUTDIR_PLAN"; then
    fail "workdir-relative rule outputs moved under out_dir"
fi
if grep -q 'alt_results/assembly/reads/' "$OUTDIR_PLAN"; then
    fail "assembly/reads must stay workdir-relative (not under out_dir)"
fi

echo "==> debug: expanded commands contain no literal {wildcards}"
debug_out=$("$OXO" debug main.oxoflow 2>&1) || {
    printf '%s\n' "$debug_out"
    fail "oxo-flow debug exited non-zero"
}
if grep -Fq '{sample}' <<< "$debug_out"; then
    fail "unexpanded wildcards in debug output"
fi

echo "==> branch plan matrix (engine dry-run/debug)"
OXO="$OXO" bash test/check_plans.sh

echo "==> nanopore platform branch (TDD branch-flip)"
# flip platform to nanopore in a copy INSIDE the repo dir (metadata_file and
# other relative paths resolve against the config file's directory)
sed -e 's/^platform = "illumina"$/platform = "nanopore"/' main.oxoflow > test_np.oxoflow

"$OXO" validate test_np.oxoflow

"$OXO" dry-run test_np.oxoflow --samples first:1 > "$DRYRUN_DIR/oxo-np-$$.txt" 2>&1 || {
    cat "$DRYRUN_DIR/oxo-np-$$.txt"
    exit 1
}
# the nanopore run set must include the platform-specific rules; the plan
# marks non-executing rules with "[skip: ...]", so match "[run:" lines only
for rule in artic_guppyplex artic_minion nanopore_variants_reads_raw filter_bam_samtools_nanopore mosdepth_genome_nanopore kraken2_nanopore barcode_qc_manifest; do
    grep -E "^[[:space:]]*[0-9]+\. ${rule}" "$DRYRUN_DIR/oxo-np-$$.txt" | grep -q "\[run:" || { echo "nanopore plan missing rule: $rule"; exit 1; }
done
# ...and must NOT contain the illumina-only chains
for rule in fastqc_raw fastp fastp_passthrough align_bowtie2 align_bowtie2_hostfiltered assembly_fastq assembly_kraken2_reads ivar_trim assemble_spades markduplicates nanopore_variants_reads_kraken2; do
    if grep -E "^[[:space:]]*[0-9]+\. ${rule}" "$DRYRUN_DIR/oxo-np-$$.txt" | grep -q "\[run:"; then
        echo "nanopore plan must not contain illumina rule: $rule"
        exit 1
    fi
done

echo "==> README: network steps and Nextclade offline override documented"
if grep -qi 'no network steps' README.md; then
    fail "README claims the port has no network steps (Nextclade download exists)"
fi
grep -qi 'nextclade dataset: downloaded automatically' README.md \
    || fail "README does not document the default Nextclade download"
grep -q 'config.nextclade_dataset' README.md \
    || fail "README does not document the nextclade_dataset override"
grep -Eqi 'offline|air-gapped' README.md \
    || fail "README does not document the offline Nextclade expectation"
if grep -q 'skips when a local `nextclade_dataset` path is set' README.md; then
    fail "README still claims get_nextclade_dataset skips when nextclade_dataset is set"
fi
net_bullet=$(awk '
    /^- network downloads/ { inb = 1 }
    inb && /^- / && !/^- network downloads/ { exit }
    inb { print }
' README.md)
[ -n "$net_bullet" ] || fail "README has no network downloads bullet"
grep -qi 'nextclade' <<< "$net_bullet" \
    || fail "README network downloads bullet omits Nextclade"

echo "==> assembly scratch is per-run (mktemp -d + EXIT trap)"
for rule in assemble_spades assemble_unicycler assemble_minia; do
    body=$(rule_shell "$rule")
    [ -n "$body" ] || fail "rule $rule has no shell block"
    grep -q 'mktemp -d' <<< "$body" \
        || fail "$rule: scratch is not per-run (missing mktemp -d)"
    grep -Fq 'cleanup_scratch() {' <<< "$body" \
        || fail "$rule: missing cleanup_scratch function"
    grep -Fq 'trap cleanup_scratch EXIT' <<< "$body" \
        || fail "$rule: missing EXIT trap cleanup"
    if grep -qE 'mkdir -p \.tmp/(spades|unicycler|minia)_\{sample\}' <<< "$body"; then
        fail "$rule: fixed scratch dir is reused across runs"
    fi
    grep -q 'exit 1' <<< "$body" \
        || fail "$rule: missing explicit tool-failure exit"
done

echo "==> compression: in-place gzip/pigz invocations are overwrite-safe"
bad_gzip=$(awk '
    /^[[:space:]]*gzip([[:space:]]|$)/ {
        if ($0 ~ /(^|[[:space:]])-[[:alpha:]]*[cdt]/) next
        if ($0 !~ /(^|[[:space:]])-[[:alpha:]]*f/) print FILENAME ":" FNR ": " $0
    }
' main.oxoflow)
[ -z "$bad_gzip" ] || fail "in-place gzip without -f: $bad_gzip"
bad_pigz=$(awk '
    /^[[:space:]]*pigz([[:space:]]|$)/ {
        if ($0 ~ /(^|[[:space:]])-[[:alpha:]]*[ct]/) next
        if ($0 !~ /(^|[[:space:]])-[[:alpha:]]*f/) print FILENAME ":" FNR ": " $0
    }
' main.oxoflow)
[ -z "$bad_pigz" ] || fail "pigz without -f: $bad_pigz"
for rule in kraken2 artic_guppyplex; do
    body=$(rule_shell "$rule")
    [ -n "$body" ] || fail "rule $rule has no shell block"
    grep -q '^rm -f ' <<< "$body" \
        || fail "$rule: does not clear stale scratch before writing"
done

echo "==> changed rule shells do not mask failures"
for rule in assemble_spades assemble_unicycler assemble_minia kraken2 artic_guppyplex; do
    body=$(rule_shell "$rule")
    grep -Eq '^set -e(uo pipefail)?$' <<< "$body" \
        || fail "$rule: missing set -e"
    if grep -Eq '\|\|[[:space:]]*true' <<< "$body"; then
        fail "$rule: masks failures with || true"
    fi
done

echo "==> executed script and rule-shell tests (numeric, branch, failure-injection, rerun)"
"$PYTHON" -m unittest discover -s test -p 'test_*.py' -v

echo "==> real-engine minimal execution tests (literal globs, gates, dependencies)"
OXO="$OXO" "$PYTHON" test/check_engine_runs.py

echo "PASS"
