#!/bin/bash
#######################################################################
# One-shot, unattended CC Xγ+1p sideband production — SPLIT-ENVIRONMENT.
#
# On EL9 gpvms jobsub_lite runs NATIVELY but the medulla/SPINE runtime
# (ifdh, root, hadd, run_systematics) only works inside the SL7 apptainer
# container, and the two cannot coexist in one shell. So this script runs
# NATIVELY (jobsub_submit/_q/_release/_fetchlog, launch_spineplot.sh,
# medulla.py --launch-jobs all bare) and shells into SL7 via SL7RUN for
# every ifdh / hadd / run_systematics / root / sqlite3 / --create-project
# step. The long monitor loop is native; it only dips into SL7 at phase
# boundaries.
#
#   selection (grid) -> monitor -> hadd -> systematics -> stage
#   -> plots stage1/2/3 (grid) -> monitor -> fetch figures
#
# Launch and leave it (run natively, NOT inside sl7_container):
#   nohup ./batch/run_cc_sideband.sh > run_cc_sideband.nohup 2>&1 &
#
# FIRST TIME: validate the container plumbing before a real run:
#   ./batch/run_cc_sideband.sh --check-env
#
# Requires a valid token + kerberos ticket (kinit ; htgettoken -a
# htvaultprod.fnal.gov -i icarus) — both are visible inside SL7 via the
# /run/user bind.
#
# NOTE: jobsub_q / condor_qedit / jobsub_fetchlog parsing is best-effort
# and may need tweaking for your jobsub_lite version; each is wrapped so a
# mismatch degrades gracefully. Read the CONFIG block before first use.
#######################################################################
set -uo pipefail

########################## CONFIG #####################################
EXPERIMENT=icarus
TAG=worktree-gOre-cc-sideband-category      # branch that has cc_sideband_category
GITUSER=hausnerh                            # fork owner (clone + tag validation)
USERNAME=${USER:-hhausner}

# Run mode: 'sideband' (CC + non-fiducial control regions, default) or 'signal'
# (NC 1g1p selection: stage1/2/3 + N-1). Each mode uses its own selection toml,
# systematics toml, plot CONFIGS, hadd/sys ROOT filenames, dCache OUT dir and
# project name, so the two run fully independently (the signal run no longer
# computes the heavy CC/nonfid trees, and vice versa). Override with --signal.
# Resolved into SEL_TOML/SYS_TOML/... in the `resolve mode` block after arg parse.
MODE=sideband

# CAF files per selection job. Diagnosis of the 14h+ hang: the var jobs (7 files
# each) finished in ~1.5h, but the 4 cvext jobs stuck at ~4 GB / 14h. cvext is
# EXTENDED MC (dense — many neutrinos/file), so the loosened non-fiducial
# selection + add_systematics (per-event multisim/multisigma weight-vector copy)
# blows memory up on 20 cvext files. Fewer files/job = fewer events held at once
# = the reliable fix; 10 keeps each cvext job well under the 8 GB below.
BATCH_SIZE=10                               # CAF files per selection job
MEMORY_MB=8000                              # selection job memory
DISK_GB=2000                                # selection job disk (GB); 2 TB is very
                                            #  large — lower if jobs stay Idle.
LIFETIME=16h                                # selection job lifetime
HELD_MEMORY_MB=12000                        # bumped resources when RELEASING a held selection job
HELD_DISK_GB=2000
# Plot jobs are a different beast from selection jobs: they need lots of memory
# (nonfid_NgNp_stage1 systematics) but little disk. The shared release path must
# NOT downgrade a held plot job to the selection values above (8 GB / 2 TB) —
# that guarantees an immediate re-hold. Release held PLOT jobs with these instead.
PLOT_HELD_MEMORY_MB=80000                   # > the 64 GB launch default, for a memory-hold
PLOT_HELD_DISK_GB=25                        # plot jobs don't want the selection 2 TB
PLOT_HELD_RUNTIME_S=28800                   # best-effort wall-time bump (8h) for a time-hold
PLOT_LIFETIME=8h                            # plot job --expected-lifetime
PLOT_LIFETIME_STAGE1=24h                    # *_stage1_* plot jobs (nonfid_NgNp_stage1 kept
                                            #  getting held at 8h); skip them with --skip-plots stage1
POLL=300                                    # seconds between queue polls
CRED_WAIT_MAX=14400                         # seconds to wait for creds to return (4h)

# ---- SL7 container (apptainer) for ifdh / hadd / run_systematics / root ----
APPTAINER=/cvmfs/oasis.opensciencegrid.org/mis/apptainer/current/bin/apptainer
SL7_IMAGE=/cvmfs/singularity.opensciencegrid.org/fermilab/fnal-dev-sl7:jsl
# Binds copied from start_SL7dev_jsl.sh (adjust if yours differ).
SL7_BINDS=(--pid --ipc
    -B "/etc/hosts,/run/user/$(id -u),/tmp,/opt,/cvmfs,/exp/,/pnfs/,/nashome"
    -B "/etc/profile.d/jobsub_lite.sh,/etc/condor/,/etc/grid-security/")
# Command(s) run inside SL7 to set up the medulla/SPINE runtime (ifdh, root,
# hadd, run_systematics). If `setup_spine` isn't defined in a non-interactive
# login shell, change this to e.g.
#   'source /exp/'"$(id -ng)"'/data/users/vito/podman/profile_jsl && setup_spine'
# After setup_spine, set up the SAME sbnana the grid pins in batch/submit.sh, so
# the local Stage-3 run_systematics (and your local build/) match the grid. The
# merged weight reader needs >= v10_01_04; setup_spine alone gave v10_01_02_01.
SBNANA_PIN=$(awk '/^setup sbnana /{print $3" "$4" "$5; exit}' batch/submit.sh 2>/dev/null)
SL7_SETUP="setup_spine${SBNANA_PIN:+ && setup sbnana $SBNANA_PIN}"
# Setup to run in the NATIVE shell before jobsub (empty = jobsub already on PATH).
NATIVE_SETUP=''

STAMP=$(date +%Y%m%d_%H%M%S)
REPO="$PWD"
# SEL_TOML / SYS_TOML / SEL_HADD / SYS_ROOT / OUT / CONFIGS / PROJ_PREFIX /
# STAGE_PREFIX are set per MODE in the `resolve mode` block below (after arg parse).
#######################################################################

# Run a single command string inside the SL7 container, from the repo dir,
# with the SPINE env sourced. Everything ifdh/root/hadd/systematics goes here.
SL7RUN(){
    "$APPTAINER" exec "${SL7_BINDS[@]}" --home "$HOME":"$HOME" --pwd "$REPO" \
        "$SL7_IMAGE" /bin/bash -lc "{ $SL7_SETUP ; } >/dev/null 2>&1 ; cd '$REPO' && { $1 ; }"
}
# Run a native command with any NATIVE_SETUP applied (for jobsub).
NAT(){ if [[ -n "$NATIVE_SETUP" ]]; then bash -lc "{ $NATIVE_SETUP ; } >/dev/null 2>&1 ; $1"; else bash -lc "$1"; fi; }

# ---- argument parsing ------------------------------------------------
RESUME_PROJ=""; PLOTS_ONLY=0; SYS_ROOT_OVERRIDE=""; CHECK_ENV=0; SEL_TOML_OVERRIDE=""; SYS_TOML_OVERRIDE=""; SELECT_ONLY=0; SYS_ONLY=0; OFFBEAM_EXPOSURE=""; SKIP_PLOTS=""; EXCLUDE_INPUTS=""; RESUME_CLUSTER=""; JOBS_PER_PROCESS=1
usage(){
  cat <<EOF
Usage: $0 [--signal|--sideband] [--resume PROJECT_DIR] [--plots-only [SYS_ROOT]] [--check-env] [--help]

  --sideband             (default) Run the CC + non-fiducial control regions.
  --signal               Run the NC 1g1p signal selection (stage1/2/3 + N-1)
                         instead. Independent toml/systematics/configs/outputs,
                         so it does NOT compute the heavy CC/nonfid trees.
  --resume PROJECT_DIR   Skip Stage 1; continue from an existing project's
                         outputs on /pnfs (root or its output/ subdir).
  --batch-size N         CAF files per selection job when creating the project
                         (default $BATCH_SIZE). Fewer, longer jobs: N=50 turns the
                         ~162k run2 detvar files into ~3.2k jobs and outputs.
  --jobs-per-process M   Pack M selection job IDs into each grid process, so a
                         big project goes out as one smaller submission (no job
                         ID shipped twice). The lifetime ($LIFETIME) must cover M.
  --cluster ID@SCHEDD    With --resume: the project's jobs are still on the grid
                         (e.g. the launch went through but its job id could not
                         be parsed). Monitor that cluster (held jobs released as
                         usual) and gather only once it has drained.
  --plots-only [SYS_ROOT]
                         Skip selection/hadd/systematics; stage an existing
                         sys ROOT and plot. Default: the build/ copy, else
                         the one a full run moved to <OUT>/output_gOre_1g1p_sys.root
                         on /pnfs scratch (full runs no longer keep it in build/).
  --check-env            Run only the SL7/native plumbing smoke tests and exit.
                         Run this once before your first real run.
  --sel-toml PATH        Use an alternate selection toml (e.g. the osc run4
                         variants) with its own project/OUT/hadd/sys names, so it
                         runs PARALLEL to the main run. Pass the matching mode
                         (--signal for *_signal_*, --sideband for *_sidebands_*).
  --sys-toml PATH        Systematics toml to use (default: from the mode; with
                         --sel-toml, systematics/toml/<same basename>.toml if it exists).
  --select-only          Stop after selection + hadd (skip systematics + plots).
                         For validating new samples before systematics exist.
  --sys-only             Skip selection and hadd: run Stage 3 (systematics) on the
                         existing merged selection output (build/output_<label>.root)
                         and stop (no plots). Use after a --select-only run.
  --offbeam-exposure ROOT
                         Merged output of gOre_osc_run2_data_exposure.toml. After
                         the hadd, set the good-run data exposure: on-beam POT and
                         Livetime from the selection's <tree>_exposure trees
                         (data_quality_cut), and the off-beam Livetime (empty in
                         ReCAF2026 headers) from its sum(gate_delta), after
                         batch/offbeam_gates.py cross-checks them (see that script).
  --skip-plots REGEX     Don't launch (or retrieve) plot configs whose name matches
                         REGEX (bash =~), e.g. --skip-plots stage1 to leave out the
                         slow nonfid_NgNp_stage1 job. *_stage1_* jobs otherwise get
                         a ${PLOT_LIFETIME_STAGE1} lifetime (others ${PLOT_LIFETIME}).
  --exclude-inputs LIST  Leave out the selection jobs that read any input listed
                         in LIST (one path per line, e.g. flat CAFs that became
                         unreadable after the selection ran): their outputs are
                         not merged (events AND POT) and all their inputs are left
                         out of the weight list (batch/exclude_jobs.py). Needs the
                         merge, so use it with a full run or --resume, not with
                         --sys-only/--plots-only. The merge records the excluded
                         inputs next to the merged file, and every later Stage 3
                         on that file (including --sys-only) uses that record.

Run this NATIVELY (not inside sl7_container). jobsub is native; ifdh/hadd/
run_systematics/root run in SL7 via the SL7RUN wrapper (see CONFIG block).
EOF
}
while [[ $# -gt 0 ]]; do
    case "$1" in
        --resume)      RESUME_PROJ="${2:-}"; shift 2 ;;
        --resume=*)    RESUME_PROJ="${1#*=}"; shift ;;
        --cluster)     RESUME_CLUSTER="${2:-}"; shift 2 ;;
        --batch-size)   BATCH_SIZE="${2:-}"; shift 2 ;;
        --batch-size=*) BATCH_SIZE="${1#*=}"; shift ;;
        --jobs-per-process)   JOBS_PER_PROCESS="${2:-}"; shift 2 ;;
        --jobs-per-process=*) JOBS_PER_PROCESS="${1#*=}"; shift ;;
        --cluster=*)   RESUME_CLUSTER="${1#*=}"; shift ;;
        --plots-only)  PLOTS_ONLY=1; shift
                       if [[ $# -gt 0 && "$1" != -* ]]; then SYS_ROOT_OVERRIDE="$1"; shift; fi ;;
        --plots-only=*) PLOTS_ONLY=1; SYS_ROOT_OVERRIDE="${1#*=}"; shift ;;
        --check-env)   CHECK_ENV=1; shift ;;
        --signal)      MODE=signal; shift ;;
        --sideband)    MODE=sideband; shift ;;
        --sel-toml)    SEL_TOML_OVERRIDE="$2"; shift 2 ;;
        --sel-toml=*)  SEL_TOML_OVERRIDE="${1#*=}"; shift ;;
        --sys-toml)    SYS_TOML_OVERRIDE="$2"; shift 2 ;;
        --sys-toml=*)  SYS_TOML_OVERRIDE="${1#*=}"; shift ;;
        --select-only) SELECT_ONLY=1; shift ;;
        --sys-only)    SYS_ONLY=1; shift ;;
        --offbeam-exposure)   OFFBEAM_EXPOSURE="$2"; shift 2 ;;
        --offbeam-exposure=*) OFFBEAM_EXPOSURE="${1#*=}"; shift ;;
        --skip-plots)   SKIP_PLOTS="$2"; shift 2 ;;
        --skip-plots=*) SKIP_PLOTS="${1#*=}"; shift ;;
        --exclude-inputs)   EXCLUDE_INPUTS="$2"; shift 2 ;;
        --exclude-inputs=*) EXCLUDE_INPUTS="${1#*=}"; shift ;;
        -h|--help)     usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage; exit 1 ;;
    esac
done

# Must run on the native EL9 host: SL7RUN launches apptainer itself, and the
# EL9 apptainer cannot start on SL7's glibc ("GLIBC_2.28 not found"), while
# jobsub is native-only. Catch an sl7_container shell up front.
if [[ -n "${APPTAINER_CONTAINER:-}${SINGULARITY_CONTAINER:-}" ]] \
   || grep -qs '^VERSION_ID="\?7' /etc/os-release; then
    echo "ERROR: run_cc_sideband.sh is running inside a container (SL7)." >&2
    echo "       'exit' the sl7_container shell and rerun it from the native EL9 shell." >&2
    exit 1
fi

# ---- resolve mode -> tomls / configs / filenames ---------------------
case "$MODE" in
  signal)
    SEL_TOML=selection/toml/gOre_1g1p_signal.toml
    SYS_TOML=systematics/toml/gOre_1g1p_signal_datamc.toml
    SEL_HADD=$PWD/build/output_gOre_1g1p_signal.root
    SYS_ROOT=$PWD/build/output_gOre_1g1p_signal_sys.root
    OUT=/pnfs/icarus/scratch/users/$USERNAME/SignalPlots
    PROJ_PREFIX=gOre_signal
    STAGE_PREFIX=selected_1g1p
    CONFIGS=(gOre_1g1p_stage1_datamc gOre_1g1p_stage2_datamc gOre_1g1p_stage3_datamc
             gOre_1g1p_nm1_gOre_softmax_datamc gOre_1g1p_nm1_delta_mass_datamc) ;;
  sideband)
    # Non-fiducial ("outside the signal box") sideband. CC control region dropped.
    SEL_TOML=selection/toml/gOre_1g1p_sidebands.toml
    SYS_TOML=systematics/toml/gOre_1g1p_sidebands.toml
    SEL_HADD=$PWD/build/output_gOre_1g1p.root
    SYS_ROOT=$PWD/build/output_gOre_1g1p_sys.root
    OUT=/pnfs/icarus/scratch/users/$USERNAME/NonfidSidebandPlots
    PROJ_PREFIX=gOre_nonfid_sideband
    STAGE_PREFIX=selected_nonfid_NgNp
    CONFIGS=(gOre_nonfid_NgNp_stage1_datamc gOre_nonfid_NgNp_stage2_datamc gOre_nonfid_NgNp_stage3_datamc
             gOre_nonfid_NgNp_nm1_gOre_softmax_datamc gOre_nonfid_NgNp_nm1_second_shower_datamc
             gOre_nonfid_NgNp_nm1_delta_mass_datamc) ;;
  *) echo "Bad MODE '$MODE' (use --signal or --sideband)" >&2; exit 1 ;;
esac

# --sel-toml: run an alternate selection toml (e.g. the osc run4 variants) with
# its own project/OUT/hadd/sys names so it runs PARALLEL to the main run without
# collision. The mode still sets STAGE_PREFIX/CONFIGS, so pass the matching mode
# (--signal for a *_signal_* toml, --sideband for a *_sidebands_* toml).
if [[ -n "$SEL_TOML_OVERRIDE" ]]; then
    [[ -f "$SEL_TOML_OVERRIDE" ]] || { echo "Bad --sel-toml '$SEL_TOML_OVERRIDE' (not found)" >&2; exit 1; }
    SEL_TOML="$SEL_TOML_OVERRIDE"
    label=$(basename "$SEL_TOML_OVERRIDE" .toml)          # e.g. gOre_1g1p_sidebands_osc_run4
    SEL_HADD=$PWD/build/output_${label}.root
    SYS_ROOT=$PWD/build/output_${label}_sys.root
    OUT=/pnfs/icarus/scratch/users/$USERNAME/${label}_plots
    PROJ_PREFIX=$label
    # Pair with the matching systematics toml (same basename) if one exists, so
    # an alternate production gets its own [input]/[output] names + weights.
    [[ -z "$SYS_TOML_OVERRIDE" && -f "systematics/toml/${label}.toml" ]] && SYS_TOML_OVERRIDE="systematics/toml/${label}.toml"
fi
if [[ -n "$SYS_TOML_OVERRIDE" ]]; then
    [[ -f "$SYS_TOML_OVERRIDE" ]] || { echo "Bad --sys-toml '$SYS_TOML_OVERRIDE' (not found)" >&2; exit 1; }
    SYS_TOML="$SYS_TOML_OVERRIDE"
fi
# --skip-plots: drop matching configs up front so they are neither launched
# nor retrieved (retrieve() walks CONFIGS too).
if [[ -n "$SKIP_PLOTS" ]]; then
    kept=()
    for c in "${CONFIGS[@]}"; do
        if [[ "$c" =~ $SKIP_PLOTS ]]; then echo "Skipping plot config $c (--skip-plots '$SKIP_PLOTS')"
        else kept+=("$c"); fi
    done
    CONFIGS=("${kept[@]}")
fi

[[ "$BATCH_SIZE" =~ ^[1-9][0-9]*$ ]] || { echo "Bad --batch-size '$BATCH_SIZE' (want a positive integer)" >&2; exit 1; }
[[ "$JOBS_PER_PROCESS" =~ ^[1-9][0-9]*$ ]] || { echo "Bad --jobs-per-process '$JOBS_PER_PROCESS' (want a positive integer)" >&2; exit 1; }
[[ -n "$RESUME_CLUSTER" && -z "$RESUME_PROJ" ]] && { echo "--cluster needs --resume PROJECT_DIR" >&2; exit 1; }
if [[ -n "$RESUME_PROJ" ]]; then
    RESUME_PROJ=${RESUME_PROJ%/}
    [[ "$(basename "$RESUME_PROJ")" == "output" ]] && RESUME_PROJ=$(dirname "$RESUME_PROJ")
    PROJ="$RESUME_PROJ"
    if [[ -n "$RESUME_CLUSTER" ]]; then
        [[ "$RESUME_CLUSTER" =~ ^([0-9]+)(\.[0-9]+)?@([A-Za-z0-9._-]+)$ ]] \
            || { echo "Bad --cluster '$RESUME_CLUSTER' (want CLUSTER@SCHEDD, e.g. 12345678@jobsub05.fnal.gov)" >&2; exit 1; }
        SEL_CLUSTER="${BASH_REMATCH[1]}"; SEL_SCHEDD="${BASH_REMATCH[3]}"
    fi
    if [[ "$(basename "$PROJ")" =~ _([0-9]{8}_[0-9]{6})$ ]]; then STAMP="${BASH_REMATCH[1]}_resume$(date +%H%M%S)"
    else STAMP="$(date +%Y%m%d_%H%M%S)_resume"; fi
else
    PROJ=/pnfs/icarus/scratch/users/$USERNAME/${PROJ_PREFIX}_$STAMP
fi
[[ -n "$SYS_ROOT_OVERRIDE" ]] && SYS_ROOT="$SYS_ROOT_OVERRIDE"
# The sys ROOT (GBs) is an intermediate: run_systematics writes it in build/
# (ROOT cannot write to dCache NFS), then do_systematics MOVES it here, the
# path the plot jobs read, so it does not fill the /exp/icarus/data quota.
SYS_STAGED="$OUT/output_gOre_1g1p_sys.root"
# --plots-only with no path: use the build/ copy if one is left, else the
# copy already moved to scratch. ONLY in --plots-only: in a full or
# --sys-only run, SYS_ROOT must stay the file run_systematics is about to
# write, or a previous run's staged copy would pass every check and be
# plotted in place of the new one.
[[ "$PLOTS_ONLY" -eq 1 && -z "$SYS_ROOT_OVERRIDE" && ! -s "$SYS_ROOT" && -s "$SYS_STAGED" ]] && SYS_ROOT="$SYS_STAGED"

# Inputs left out by --exclude-inputs, written by the merge that left them out.
# Stage 3 reads it whenever it exists, so the weight list always matches the
# merged file, whichever later run (e.g. --sys-only) builds it.
EXCLUDED_RECORD="${SEL_HADD%.root}_excluded_inputs.txt"
if [[ -n "$EXCLUDE_INPUTS" ]]; then
    [[ -s "$EXCLUDE_INPUTS" ]] || { echo "ERROR: --exclude-inputs $EXCLUDE_INPUTS: no such (or empty) file" >&2; exit 1; }
    [[ "$SYS_ONLY" -eq 0 && "$PLOTS_ONLY" -eq 0 ]] || {
        echo "ERROR: --exclude-inputs acts in the merge; use it with a full run or --resume, not --sys-only/--plots-only" >&2; exit 1; }
    EXCLUDE_INPUTS=$(cd "$(dirname "$EXCLUDE_INPUTS")" && pwd)/$(basename "$EXCLUDE_INPUTS")
fi

DEBUG_DIR=$PWD/cc_sideband_debug_$STAMP
LOGFILE=$PWD/run_cc_sideband_$STAMP.log
mkdir -p "$DEBUG_DIR" build

log(){ echo "[$(date -u +%H:%M:%S)] $*" | tee -a "$LOGFILE"; }
die(){ log "FATAL: $*"; exit 1; }

# ---- credentials (native) --------------------------------------------
# Seconds of life left in the bearer token in file $1 (its JWT "exp" claim);
# empty if the file is missing or not a readable token.
token_secs_left(){
    local f="$1" payload exp
    [[ -s "$f" ]] || return 0
    payload=$(cut -d. -f2 < "$f" | tr -- '-_' '+/')
    while (( ${#payload} % 4 )); do payload+='='; done
    exp=$(printf '%s' "$payload" | base64 -d 2>/dev/null | grep -oE '"exp" *: *[0-9]+' | grep -oE '[0-9]+$')
    [[ -n "$exp" ]] && echo $(( exp - $(date +%s) ))
}
# A bearer token lives ~3 h, so a token FILE outliving a 20+ h systematics
# stage is not a valid token: the old existence test passed on a stale file and
# Stage 4's ifdh cp then failed with HTTP 401. Require TOKEN_MIN_SECS of life,
# trying one non-interactive htgettoken refresh (needs the Kerberos ticket).
TOKEN_MIN_SECS=600
check_creds(){
    local kok=1 tok=1 uid tf left; uid=$(id -u)
    tf="${BEARER_TOKEN_FILE:-/run/user/$uid/bt_u$uid}"
    klist -s 2>/dev/null || kok=0
    left=$(token_secs_left "$tf")
    if [[ -z "$left" || "$left" -lt "$TOKEN_MIN_SECS" ]] && [[ "$kok" -eq 1 ]]; then
        NAT "htgettoken -a htvaultprod.fnal.gov -i icarus --nooidc" >/dev/null 2>&1 || true
        left=$(token_secs_left "$tf")
    fi
    [[ -n "$left" && "$left" -ge "$TOKEN_MIN_SECS" ]] || tok=0
    if [[ "$kok" -eq 0 || "$tok" -eq 0 ]]; then
        log "CREDS: kerberos=$([[ $kok -eq 1 ]] && echo OK || echo MISSING) bearer=$([[ $tok -eq 1 ]] && echo OK || echo "MISSING/EXPIRING (${left:-no token}s left)")"
        log "CREDS: renew in another shell and this script will pick it up:"
        log "         kinit ; htgettoken -a htvaultprod.fnal.gov -i icarus"
        return 1
    fi
    return 0
}
# A full run lasts longer than a Kerberos ticket (~26 h at FNAL), which then
# expired during systematics and stopped Stage 4. Renew hourly in the
# background while the ticket is still valid (kinit -R cannot revive an
# expired one; renewable for 7 days). Stopped when the script exits.
start_krb_renewer(){
    klist -s 2>/dev/null || { log "CREDS: no valid Kerberos ticket to keep renewed (run kinit)"; return 0; }
    ( while sleep 3600; do
          kinit -R >/dev/null 2>&1 || echo "[$(date -u +%H:%M:%S)] CREDS: kinit -R failed (ticket expired or not renewable); run kinit" >> "$LOGFILE"
      done ) &
    KRB_RENEWER=$!
    trap '[[ -n "${KRB_RENEWER:-}" ]] && kill "$KRB_RENEWER" 2>/dev/null' EXIT
    log "CREDS: renewing the Kerberos ticket hourly in the background (pid $KRB_RENEWER)"
}
wait_for_creds(){
    local waited=0
    while ! check_creds; do
        [[ "$waited" -ge "$CRED_WAIT_MAX" ]] && { log "CREDS: timed out after ${CRED_WAIT_MAX}s"; return 1; }
        log "CREDS: rechecking in 60s (waited ${waited}s)"; sleep 60; waited=$((waited+60))
    done
    log "CREDS: valid — resuming."; return 0
}
ensure_creds(){ check_creds || wait_for_creds; }

# ---- helpers ---------------------------------------------------------
parse_jobid(){ grep -oE '[0-9]+\.[0-9]+@[A-Za-z0-9._-]+' | head -1; }

# hadd (SL7) the staged output_jobid*.root in repo-relative dir $1, PER SAMPLE
# (jobid -> sample from project.db in $2), then combine the per-sample parts.
# A single mixed-sample hadd over ~6.7k files exceeds the open-file limit, so
# hadd merges incrementally, and it DROPPED the POT/Livetime histograms of
# sample dirs absent from the first batch (the data samples, whose jobs come
# last) while still merging their trees; spineplot then dies on 'POT'. Each
# per-sample merge has its dir in its first file, and the final combine is a
# few files (one pass). Upstream's campaign `finalize` likewise never merges
# samples together. File lists are expanded INSIDE the container, so hadd gets
# one short argv entry per file (no 128 KB single-argument limit).
do_hadd(){
    local dir="$1" db="$2" sample jid f
    [[ -s "$db" ]] || { log "no project.db at $db — cannot group by sample"; return 1; }
    rm -f "$dir"/list_*.txt "$dir"/part_*.root
    while IFS='|' read -r jid sample; do
        printf -v f "output_jobid%04d.root" "$jid"
        [[ -s "$dir/$f" ]] && echo "$dir/$f" >> "$dir/list_${sample}.txt"
    done < <(SL7RUN "sqlite3 '$db' 'SELECT jobid, sample FROM jobs ORDER BY jobid;'" 2>/dev/null)
    ls "$dir"/list_*.txt >/dev/null 2>&1 || { log "no staged outputs matched project.db jobs"; return 1; }
    cat > "$dir/merge.sh" <<'MERGE'
#!/bin/bash
# $1 = staging dir, $2 = final target. hadd each sample, then combine the parts.
dir="$1"; target="$2"; parts=()
for list in "$dir"/list_*.txt; do
    s=$(basename "$list" .txt); s=${s#list_}
    echo "hadd sample $s: $(wc -l < "$list") files"
    hadd -f "$dir/part_$s.root" $(cat "$list") > "$dir/hadd_$s.log" 2>&1 \
        || { echo "hadd FAILED for sample $s (see $dir/hadd_$s.log)"; exit 1; }
    parts+=("$dir/part_$s.root")
done
echo "combining ${#parts[@]} sample parts -> $target"
hadd -f "$target" "${parts[@]}" > "$dir/hadd_final.log" 2>&1 \
    || { echo "final hadd FAILED (see $dir/hadd_final.log)"; exit 1; }
MERGE
    SL7RUN "bash '$dir/merge.sh' '$dir' '$SEL_HADD'" 2>&1 | tee -a "$LOGFILE"
    return "${PIPESTATUS[0]}"
}

# Every events/<sample> of the merged selection file must carry POT/Livetime
# histograms (spineplot reads them for the exposure scaling). Log them and fail
# if any is missing, instead of discovering it when every plot job dies.
check_merged_exposure(){
    local out
    out=$(SL7RUN "python3 batch/diag_exposure.py '$SEL_HADD'" 2>&1)
    echo "$out" | sed 's/^/  /' | tee -a "$LOGFILE"
    if echo "$out" | grep -q "POT=MISSING\|Livetime=MISSING"; then
        log "a sample in $SEL_HADD lacks POT/Livetime histograms (see above)"; return 1
    fi
    # Off-beam is scaled by livetime; 0 makes spineplot's weight infinite. The
    # new-production (ReCAF2026) off-beam files carry no noffbeambnb/spill info,
    # so their livetime sums to 0 — needs an external normalization first.
    if echo "$out" | grep -E '^\S+\s+offbeam\S*\s' | grep -q "Livetime=0.0 "; then
        if [[ "$SELECT_ONLY" -eq 1 ]]; then
            log "WARN: off-beam Livetime is 0 in $SEL_HADD (fine for --select-only; plotting needs --offbeam-exposure)"; return 0
        fi
        log "off-beam Livetime is 0 in $SEL_HADD — cosmics cannot be livetime-scaled; rerun with --offbeam-exposure <merged gOre_osc_run2_data_exposure output>"; return 1
    fi
}

# Data exposure for the good runs. The selection trees apply data_quality_cut
# with decrements_exposure, so the good-run on-beam POT and livetime are in the
# <tree>_exposure trees, while the POT/Livetime histograms still hold the header
# totals of every run. ReCAF2026 off-beam headers carry no gate count at all, so
# the off-beam Livetime is recovered as sum(gate_delta) from the exposure-only
# run (good runs only too). offbeam_gates.py refuses unless the exposure trees
# agree, the event counts match this selection, and the on-beam gate_delta
# reproduces the on-beam good-run livetime. The three values are written into
# events/{onbeam,offbeam}/{POT,Livetime}; run_systematics copies them into the
# sys ROOT.
set_hist(){ # sample hist value
    local out
    out=$(SL7RUN "root -l -b -q 'batch/set_livetime.C(\"$SEL_HADD\",\"$1\",$3,\"$2\")'" 2>&1)
    echo "$out" | grep SET_LIVETIME | sed 's/^/  /' | tee -a "$LOGFILE"
    echo "$out" | grep -q SET_LIVETIME_OK
}
apply_offbeam_exposure(){
    local out v pot lt
    [[ -s "$OFFBEAM_EXPOSURE" ]] || { log "--offbeam-exposure file not found: $OFFBEAM_EXPOSURE"; return 1; }
    out=$(SL7RUN "python3 batch/offbeam_gates.py '$OFFBEAM_EXPOSURE' '$SEL_HADD'" 2>&1)
    echo "$out" | sed 's/^/  /' | tee -a "$LOGFILE"
    v=$(echo "$out" | awk '/^OFFBEAM_LIVETIME /{print $2}')
    pot=$(echo "$out" | awk '/^ONBEAM_POT /{print $2}')
    lt=$(echo "$out" | awk '/^ONBEAM_LIVETIME /{print $2}')
    [[ -n "$v" && -n "$pot" && -n "$lt" ]] || { log "offbeam_gates.py did not validate the data exposure (see above)"; return 1; }
    set_hist onbeam POT "$pot" && set_hist onbeam Livetime "$lt" && set_hist offbeam Livetime "$v" || return 1
    log "good-run exposure set in $SEL_HADD: onbeam POT $pot, onbeam Livetime $lt, offbeam Livetime $v (sum gate_delta)"
}

# report which stage event trees exist under events/full/ for the active mode
# (SL7 root via a temp macro to avoid nested-quote hell). Echoes "s1=1 s2=1 s3=1".
sys_stage_report(){ # sysroot
    local id=cc$$_$RANDOM
    local mac=/tmp/$id.C
    printf 'void %s(){TFile f("%s");printf("s1=%%d s2=%%d s3=%%d\\n",f.Get("events/full/%s_stage1")!=0,f.Get("events/full/%s_stage2")!=0,f.Get("events/full/%s_stage3")!=0);}\n' "$id" "$1" "$STAGE_PREFIX" "$STAGE_PREFIX" "$STAGE_PREFIX" > "$mac"
    SL7RUN "root -l -b -q '$mac'" 2>/dev/null | grep -oE 's[123]=[01]' | tr '\n' ' ' || true
    rm -f "$mac"
}
# entry count of a tree (-1 if absent). SL7 root via temp macro.
tree_entries(){ # sysroot treepath
    local id=te$$_$RANDOM
    local mac=/tmp/$id.C out
    printf 'void %s(){TFile f("%s");TTree*t=(TTree*)f.Get("%s");printf("N=%%lld\\n",t?t->GetEntries():-1);}\n' "$id" "$1" "$2" > "$mac"
    out=$(SL7RUN "root -l -b -q '$mac'" 2>/dev/null | grep -oE 'N=-?[0-9]+' | head -1 | cut -d= -f2)
    rm -f "$mac"; echo "${out:-}"
}
# best-effort job count from project.db (SL7 ifdh+sqlite3), retried past dCache lag.
read_project_njobs(){
    NJOBS=""; local db="$DEBUG_DIR/project.db" attempt
    for attempt in 1 2 3 4 5; do
        if SL7RUN "ifdh cp '$PROJ/project.db' '$db'" >/dev/null 2>&1; then
            NJOBS=$(SL7RUN "sqlite3 '$db' 'SELECT COUNT(*) FROM jobs;'" 2>/dev/null | tr -dc '0-9')
            [[ "${NJOBS:-0}" -gt 0 ]] 2>/dev/null && return 0
        fi
        NJOBS=""; sleep 4
    done
    return 1
}
# fetch job logs (native jobsub_fetchlog)
fetch_logs(){ # cluster schedd label
    log "$3: fetching job logs -> $DEBUG_DIR"
    NAT "jobsub_fetchlog -G $EXPERIMENT --jobid '$1@$2' --destdir '$DEBUG_DIR'" >/dev/null 2>&1 \
     || NAT "jobsub_fetchlog -G $EXPERIMENT --jobid '$1@$2' --dest-dir '$DEBUG_DIR'" >/dev/null 2>&1 \
     || log "$3: jobsub_fetchlog failed — run it by hand for $1@$2"
}

# ---- monitor (native jobsub) -----------------------------------------
release_held(){ # schedd jid label
    local schedd="$1" jid="$2" label="$3"
    # Held-release resources differ by job type. Plot jobs must not be released
    # with the selection values (8 GB / 2 TB) or they re-hold instantly.
    local rel_mem=$HELD_MEMORY_MB rel_disk=$HELD_DISK_GB rel_runtime=""
    if [[ "$label" == plot:* ]]; then
        rel_mem=$PLOT_HELD_MEMORY_MB; rel_disk=$PLOT_HELD_DISK_GB; rel_runtime=$PLOT_HELD_RUNTIME_S
    fi
    log "$label: releasing held $jid (mem=${rel_mem}MB disk=${rel_disk}GB${rel_runtime:+ runtime=${rel_runtime}s})"
    # Bare condor_qedit often can't authenticate to the jobsub schedd ("Failed
    # to connect to queue manager"); jobsub_lite has no qedit. Don't hide that:
    # if it fails, the release below re-queues the job with its ORIGINAL request.
    if ! NAT "condor_qedit -name '$schedd' '${jid%@*}' RequestMemory $rel_mem" >/dev/null 2>&1; then
        log "WARN: $label: condor_qedit could not reach $schedd — $jid will be released with its ORIGINAL memory and may re-hold. If it does: jobsub_rm it and resubmit with more memory (plots: launch_spineplot.sh --memory=NNNNNMB)."
    fi
    NAT "condor_qedit -name '$schedd' '${jid%@*}' RequestDisk $((rel_disk*1024*1024))" >/dev/null 2>&1 || true
    # Best-effort wall-time bump for a time-hold: jobsub_lite's
    # --expected-lifetime has no single canonical editable attr, so set
    # the common ones; harmless if the pool ignores them. The real
    # safeguard against time-holds is the high launch --expected-lifetime.
    if [[ -n "$rel_runtime" ]]; then
        NAT "condor_qedit -name '$schedd' '${jid%@*}' MaxRuntime $rel_runtime" >/dev/null 2>&1 || true
        NAT "condor_qedit -name '$schedd' '${jid%@*}' JOB_EXPECTED_MAX_LIFETIME $rel_runtime" >/dev/null 2>&1 || true
    fi
    NAT "jobsub_release -G $EXPERIMENT --jobid '$jid'" >/dev/null 2>&1 || true
}

# Called once when a cluster drains. Plot clusters get their figure check here,
# as soon as THEY finish, rather than after every earlier cluster has drained.
on_cluster_done(){ # cluster schedd label
    local label="$3" cfg
    [[ "$label" == plot:* ]] || return 0
    cfg=${label#plot:}
    if SL7RUN "ifdh ls '$OUT/$cfg'" 2>/dev/null | grep -qE '\.(png|pdf)$'; then
        log "$label produced figures in $OUT/$cfg"
    else
        log "WARN: $label produced no figures — fetching logs"; fetch_logs "$1" "$2" "$label"
    fi
}

# Watch several clusters in ONE poll loop: one jobsub_q per poll, held jobs
# released on EVERY cluster, and each cluster finalized as soon as it drains.
# (The old per-cluster loop blocked on the first cluster, so a slow job there
# stalled the monitor and holds in later clusters were never released.)
monitor_clusters(){ # "cluster schedd label" ...
    local -a recs=("$@") done_=() stable=()
    local i c s l q n held jid remaining summary
    for i in "${!recs[@]}"; do done_[i]=0; stable[i]=0; done
    log "monitoring ${#recs[@]} cluster(s) in parallel (poll ${POLL}s)"
    while true; do
        if ! check_creds; then wait_for_creds || { log "giving up (no creds)"; return 1; }; fi
        if ! q=$(NAT "jobsub_q -G $EXPERIMENT" 2>/dev/null); then
            log "jobsub_q failed; retry in ${POLL}s"; sleep "$POLL"; continue
        fi
        remaining=0; summary=""
        for i in "${!recs[@]}"; do
            [[ "${done_[i]}" -eq 1 ]] && continue
            read -r c s l <<< "${recs[i]}"
            n=$(printf '%s\n' "$q" | grep -Ec "(^|[[:space:]])${c}\.[0-9]+@")
            if [[ "$n" -eq 0 ]]; then
                stable[i]=$(( stable[i] + 1 ))
                if [[ "${stable[i]}" -ge 2 ]]; then
                    done_[i]=1; log "$l: queue drained"; on_cluster_done "$c" "$s" "$l"; continue
                fi
            else
                stable[i]=0
                held=$(printf '%s\n' "$q" | awk -v c="$c" '$1 ~ (c "\\.[0-9]+@") && $5=="H"{print $1}')
                for jid in $held; do release_held "$s" "$jid" "$l"; done
            fi
            remaining=$(( remaining + 1 )); summary+=" ${l#plot:}=$n"
        done
        [[ "$remaining" -eq 0 ]] && { log "all ${#recs[@]} cluster(s) drained"; return 0; }
        log "$remaining/${#recs[@]} clusters active:$summary"
        sleep "$POLL"
    done
}

# Single-cluster wrapper (selection stage).
monitor_cluster(){ monitor_clusters "$1 $2 $3"; }

# ---- pipeline phases -------------------------------------------------
preflight(){
    [[ -f "$SEL_TOML" ]] || die "run me from the medulla repo root (missing $SEL_TOML)"
    [[ -x "$APPTAINER" ]] || die "apptainer not found at $APPTAINER — fix APPTAINER in CONFIG"
    ensure_creds || die "no valid credentials at startup"
}

submit_selection(){
    log "=== Stage 1: grid selection ==="
    # Stale-checkout guard for the plotted stage trees; --select-only runs (e.g.
    # the exposure-only data toml) have no stage trees, so skip it there.
    [[ "$SELECT_ONLY" -eq 1 ]] || grep -q "${STAGE_PREFIX}_stage3" "$SEL_TOML" \
        || die "local $SEL_TOML lacks ${STAGE_PREFIX}_stage3 — git pull the $TAG branch first"

    # Per-job systematics knob list. Without --systematic, create_new_project
    # falls back to batch/sys_template.toml (100 knobs, indices up to 191, old
    # production), which aborts every job on the AR23+ osc CAFs (189 weight
    # groups): "WeightReader: Index out of range in 'get_nuniv()'". So an
    # alternate production (--sel-toml/--sys-toml) must ship its own [[sys]]
    # list to the grid. The default modes keep the template (old production).
    local sysflag=""
    [[ -n "$SYS_TOML_OVERRIDE" ]] && sysflag="--systematic '$SYS_TOML'"
    log "Creating project $PROJ (batch-size $BATCH_SIZE) [SL7]${sysflag:+ per-job sys knobs from $SYS_TOML}"
    SL7RUN "python3 batch/medulla.py --experiment $EXPERIMENT --project-dir '$PROJ' \
        --create-project --toml '$SEL_TOML' --batch-size $BATCH_SIZE \
        --tag '$TAG' --gituser '$GITUSER' $sysflag" 2>&1 | tee -a "$LOGFILE" \
        || die "create-project failed"

    if read_project_njobs; then log "Project has $NJOBS jobs."
    else log "WARN: could not read project.db job count (dCache lag?); continuing."; fi

    log "Launching ${NJOBS:-?} jobs [native jobsub] (mem=${MEMORY_MB}MB disk=${DISK_GB}GB lifetime=$LIFETIME, $JOBS_PER_PROCESS job ID(s) per process)"
    local out jid
    out=$(NAT "yes | python3 batch/medulla.py --experiment $EXPERIMENT --project-dir '$PROJ' \
              --tag '$TAG' --gituser '$GITUSER' --launch-jobs \
              --memory $MEMORY_MB --disk $DISK_GB --lifetime $LIFETIME \
              --jobs-per-process $JOBS_PER_PROCESS --verbose" 2>&1)
    echo "$out" | tee -a "$LOGFILE"
    jid=$(echo "$out" | parse_jobid)
    [[ -n "$jid" ]] || die "could not parse jobsub id from launch output"
    SEL_SCHEDD=${jid#*@}; SEL_CLUSTER=${jid%@*}; SEL_CLUSTER=${SEL_CLUSTER%.*}
    log "Selection cluster = $SEL_CLUSTER @ $SEL_SCHEDD"
}

gather_and_merge(){
    [[ -n "${SEL_CLUSTER:-}" ]] && monitor_cluster "$SEL_CLUSTER" "$SEL_SCHEDD" selection
    log "=== Stage 2: gather + hadd ==="
    [[ -n "${SEL_CLUSTER:-}" ]] || log "(resume mode: using outputs already on /pnfs)"
    ensure_creds || die "no credentials to read $PROJ/output"
    [[ -z "${NJOBS:-}" ]] && read_project_njobs || true

    # Outputs are bucketed by job ID since upstream v1.1.1 (output/<jobid/1000 as %03d>/output_jobidNNNN.root,
    # see utilities.output_bucket); older projects have them flat in output/. List both in one SL7 session and
    # keep each file's path relative to output/ ("001/output_jobid1234.root" or "output_jobid1234.root").
    local outs lister="$DEBUG_DIR/list_outputs.sh"
    mkdir -p "$DEBUG_DIR"
    cat > "$lister" <<'LIST'
#!/bin/bash
# $1 = project output dir. Prints every entry of it and of its 3-digit bucket subdirectories.
d="${1%/}"
ifdh ls "$d" 2>/dev/null
for b in $(ifdh ls "$d" 2>/dev/null | grep -oE '/[0-9]{3}/?$' | tr -d '/'); do
    ifdh ls "$d/$b" 2>/dev/null
done
LIST
    mapfile -t outs < <(SL7RUN "bash '$lister' '$PROJ/output'" 2>/dev/null \
        | grep -oE 'output/([0-9]{3}/)?output_jobid[0-9]+\.root$' | sed 's#^output/##' | sort -u)
    local done=${#outs[@]}
    log "Selection produced $done / ${NJOBS:-?} job outputs."
    if [[ -n "${NJOBS:-}" && "$done" -lt "$NJOBS" ]]; then
        log "WARN: $((NJOBS-done)) job(s) missing output — continuing with partial stats."
        [[ -n "${SEL_CLUSTER:-}" ]] && fetch_logs "$SEL_CLUSTER" "$SEL_SCHEDD" selection
    fi
    [[ "$done" -gt 0 ]] || die "no selection outputs — see $DEBUG_DIR"

    local tmp="build/_haddtmp_$(basename "$PROJ")" f n_missing n_have
    mkdir -p "$tmp"
    # --exclude-inputs: drop the jobs that read a listed input (events and POT
    # with them), including any copy already staged by an earlier attempt.
    local excl_jobs="$DEBUG_DIR/excluded_jobids.txt" excl_inputs="$DEBUG_DIR/excluded_inputs.txt"
    rm -f "$excl_jobs" "$excl_inputs"
    if [[ -n "$EXCLUDE_INPUTS" ]]; then
        [[ -s "$DEBUG_DIR/project.db" ]] || read_project_njobs || die "--exclude-inputs needs $PROJ/project.db"
        SL7RUN "python3 batch/exclude_jobs.py '$DEBUG_DIR/project.db' '$EXCLUDE_INPUTS' '$excl_jobs' '$excl_inputs'" 2>&1 \
            | sed 's/^/  /' | tee -a "$LOGFILE"
        [[ "${PIPESTATUS[0]}" -eq 0 && -s "$excl_jobs" && -s "$excl_inputs" ]] || die "could not resolve --exclude-inputs $EXCLUDE_INPUTS against $PROJ/project.db"
        local jid kept=() skip=" "
        while read -r jid; do printf -v f "output_jobid%04d.root" "$jid"; skip+="$f "; rm -f "$tmp/$f"; done < "$excl_jobs"
        for rel in "${outs[@]}"; do [[ "$skip" == *" $(basename "$rel") "* ]] || kept+=("$rel"); done
        log "Excluding $(( ${#outs[@]} - ${#kept[@]} )) job output(s) of $(wc -l < "$excl_jobs") excluded job(s) (--exclude-inputs $EXCLUDE_INPUTS)"
        outs=("${kept[@]}"); done=${#outs[@]}
    fi

    # ifdh-cp the outputs local, then hadd (all in SL7). Avoids NFS/xrootd perms.
    # All copies run in ONE container session (one SL7RUN per file cost ~2 s of
    # apptainer + setup_spine each: ~4 h for 6.7k files). The staging dir is
    # named after the project and kept if hadd fails, and files already there
    # are skipped, so --resume PROJ continues instead of re-copying.
    : > "$tmp/copy_list.txt"
    local rel
    for rel in "${outs[@]}"; do
        f=$(basename "$rel")
        [[ -s "$tmp/$f" ]] || echo "$PROJ/output/$rel $REPO/$tmp/$f" >> "$tmp/copy_list.txt"
    done
    n_missing=$(wc -l < "$tmp/copy_list.txt")
    if [[ "$n_missing" -gt 0 ]]; then
        log "Copying $n_missing of $done outputs to $tmp (one ifdh session) [SL7]"
        cat > "$tmp/fetch.sh" <<'FETCH'
#!/bin/bash
# $1 = list of "src dst" pairs. Bulk copy first; then retry anything missing.
list="$1"
ifdh cp -f "$list" >/dev/null 2>&1
fail=0
while read -r src dst; do
    [[ -s "$dst" ]] && continue
    ifdh cp "$src" "$dst" >/dev/null 2>&1 || { echo "FAILED $src"; fail=$((fail+1)); }
done < "$list"
echo "fetch: $fail failed"
FETCH
        SL7RUN "bash '$tmp/fetch.sh' '$tmp/copy_list.txt'" 2>&1 | tail -5 | tee -a "$LOGFILE"
    fi
    n_have=$(find "$tmp" -maxdepth 1 -name 'output_jobid*.root' -size +0 | wc -l)
    [[ "$n_have" -eq "$done" ]] || die "only $n_have / $done outputs staged in $tmp (creds?) — rerun with --resume '$PROJ' to continue"
    [[ -s "$DEBUG_DIR/project.db" ]] || read_project_njobs || true
    log "hadd -> $SEL_HADD ($done files, per sample) [SL7]"
    do_hadd "$tmp" "$DEBUG_DIR/project.db" || die "hadd failed — staged files kept in $tmp; rerun with --resume '$PROJ'"
    [[ -s "$SEL_HADD" ]] || die "hadd produced no $SEL_HADD"
    [[ -n "$OFFBEAM_EXPOSURE" ]] && { apply_offbeam_exposure || die "could not set the off-beam Livetime from $OFFBEAM_EXPOSURE — staged files kept in $tmp"; }
    check_merged_exposure || die "merged selection lacks exposure histograms — staged files kept in $tmp"
    if [[ -s "$excl_inputs" ]]; then
        cp "$excl_inputs" "$EXCLUDED_RECORD"
        log "Recorded $(wc -l < "$EXCLUDED_RECORD") excluded input(s) -> $EXCLUDED_RECORD (Stage 3 leaves them out of the weights)"
    else
        rm -f "$EXCLUDED_RECORD"
    fi
    rm -rf "$tmp"
}

do_systematics(){
    log "=== Stage 3: systematics [SL7] ==="
    mkdir -p "$DEBUG_DIR"
    local syslog="$DEBUG_DIR/run_systematics_$STAMP.log" rc wlist
    # If the systematics toml reads its weights from a .txt file list (osc
    # production: nested dirs across two runs, beyond a TChain wildcard), build
    # that list in build/ from the selection toml's own `cv` globs (osc production). Tomls that
    # use a direct glob (old production) skip this entirely.
    wlist=$(grep -m1 -E "^weights[[:space:]]*=" "$SYS_TOML" | sed -E "s/^[^']*'([^']*)'.*/\1/")
    if [[ "$wlist" == *.txt ]]; then
        log "Building weight file list build/$wlist from $SEL_TOML (cv) [SL7]"
        local excl=""
        if [[ -s "$EXCLUDED_RECORD" ]]; then
            [[ "$SEL_HADD" -nt "$EXCLUDED_RECORD" ]] && die "$SEL_HADD changed after $EXCLUDED_RECORD was written: re-merge (--resume), with --exclude-inputs if inputs are still to be left out"
            excl="--exclude '$EXCLUDED_RECORD'"
            log "Leaving the $(wc -l < "$EXCLUDED_RECORD") inputs of the jobs excluded from $SEL_HADD out of the weights"
        fi
        SL7RUN "python3 batch/make_weights_list.py '$SEL_TOML' 'build/$wlist' $excl" 2>&1 | tee -a "$LOGFILE"
        [[ -s "build/$wlist" ]] || die "could not build weight file list build/$wlist"
    fi
    # Capture the REAL run_systematics exit via PIPESTATUS[0]. The old
    # `... | tail -15 | tee || die` only saw tee's status, so an OOM/crash
    # slipped through and later surfaced as a confusing "stage3 tree missing".
    # Keep the FULL output in $syslog (tail -15 is far too little to diagnose a
    # multi-hour run); still show the last 15 lines live.
    SL7RUN "cd build && ./systematics/run_systematics '../$SYS_TOML'" 2>&1 | tee "$syslog" | tail -15 | tee -a "$LOGFILE"
    rc=${PIPESTATUS[0]}
    [[ "$rc" -eq 0 ]] || { log "run_systematics FAILED (exit $rc). Full log: $syslog"; die "run_systematics failed"; }
    log "run_systematics finished OK (full log: $syslog)"
    [[ -s "$SYS_ROOT" ]] || die "run_systematics produced no $SYS_ROOT"
    # sys_stage_report is a best-effort probe (a temp-macro root call that can
    # false-negative on a large, freshly-written sys ROOT — which once aborted a
    # good 4h run). Do NOT die on it: Stage 4 checks each tree individually and
    # skips only what is genuinely missing.
    local chk; chk=$(sys_stage_report "$SYS_ROOT")
    if echo "$chk" | grep -q 's3=1'; then
        log "sys ROOT stage trees (events/full): $chk"
    else
        log "WARN: sys_stage_report could not confirm stage trees (${chk:-unknown}); this probe is flaky on large sys ROOTs, the file may be fine. Stage 4 per-config checks decide — continuing."
    fi
    move_sys_to_scratch
}

# Move the sys ROOT from build/ to $SYS_STAGED on /pnfs scratch: copy, check
# the byte count, and only then delete the local file. On any failure the
# local file is kept and SYS_ROOT still points at it.
move_sys_to_scratch(){
    [[ "$SYS_ROOT" == "$SYS_STAGED" ]] && return 0
    ensure_creds || die "no credentials to move the sys ROOT to scratch"
    SL7RUN "ifdh mkdir_p '$OUT'" >/dev/null 2>&1 || true
    SL7RUN "ifdh rm '$SYS_STAGED'" >/dev/null 2>&1 || true
    if ! SL7RUN "ifdh cp '$SYS_ROOT' '$SYS_STAGED'" 2> "$DEBUG_DIR/stage_ifdh.err"; then
        log "WARN: could not move the sys ROOT to $SYS_STAGED ($(tail -3 "$DEBUG_DIR/stage_ifdh.err" 2>/dev/null | tr '\n' ' ')); keeping $SYS_ROOT"
        return 0
    fi
    local n_local n_staged
    n_local=$(stat -c %s "$SYS_ROOT"); n_staged=$(stat -c %s "$SYS_STAGED" 2>/dev/null || echo 0)
    if [[ "$n_local" -ne "$n_staged" ]]; then
        log "WARN: staged sys ROOT is $n_staged bytes, local is $n_local; keeping $SYS_ROOT"
        return 0
    fi
    rm -f "$SYS_ROOT"
    log "Moved sys ROOT to scratch: $SYS_STAGED ($n_local bytes); removed $SYS_ROOT"
    SYS_ROOT="$SYS_STAGED"
}

submit_plots(){
    log "=== Stage 4: stage sys ROOT + plot stage1/2/3 on grid ==="
    [[ -s "$SYS_ROOT" ]] || die "sys ROOT not found: $SYS_ROOT (run systematics, or --plots-only <path>)"
    log "sys ROOT stage trees (events/full): $(sys_stage_report "$SYS_ROOT")"
    ensure_creds || die "no credentials to stage sys ROOT"
    if [[ "$SYS_ROOT" == "$SYS_STAGED" ]]; then
        log "sys ROOT already on scratch: $SYS_STAGED"
    else
        SL7RUN "ifdh mkdir_p '$OUT'" >/dev/null 2>&1 || true
        SL7RUN "ifdh rm '$SYS_STAGED'" >/dev/null 2>&1 || true
        if ! SL7RUN "ifdh cp '$SYS_ROOT' '$SYS_STAGED'" 2> "$DEBUG_DIR/stage_ifdh.err"; then
            log "ifdh cp error: $(tail -3 "$DEBUG_DIR/stage_ifdh.err" 2>/dev/null | tr '\n' ' ')"
            die "failed to stage $SYS_ROOT to $OUT (see $DEBUG_DIR/stage_ifdh.err)"
        fi
        log "Staged sys ROOT to $SYS_STAGED"
    fi

    local plot_jobs=() cfg out jid pschedd pcluster tree n nd mcflag bn lifetime
    for cfg in "${CONFIGS[@]}"; do
        # Tree name = 'selected_' + config basename minus the 'gOre_' prefix and
        # '_datamc' suffix. Derives from the FULL basename so it covers cc_Xg1p
        # stageN, the nm1_* diagnostics, AND the nonfid_NgNp_* stages alike — the
        # old 'cc_Xg1p_stageN' assumption looked up a non-existent tree for the
        # others and silently skipped them.
        tree=${cfg#gOre_}; tree=selected_${tree%_datamc}
        n=$(tree_entries "$SYS_ROOT" "events/full/$tree")
        if [[ "${n:-0}" -le 0 ]] 2>/dev/null; then
            log "SKIP $cfg: events/full/$tree has ${n:-0} entries — nothing to plot."; continue
        fi
        # Auto MC-only: if the data (onbeam) tree for this stage has 0 events,
        # the data/MC overlay would scale MC to ~0, so plot MC at native POT.
        nd=$(tree_entries "$SYS_ROOT" "events/onbeam/$tree")
        mcflag=""
        [[ "${nd:-0}" -le 0 ]] 2>/dev/null && mcflag="--mc-only"
        # Pre-clear stale figures on dCache. The grid job's gfal-copy refuses to
        # overwrite ("File exists") and its job token cannot delete, so a prior
        # run's figures freeze in place and get retrieved instead of the new
        # ones. The orchestrator's ifdh CAN delete (same path the sys ROOT is
        # staged to), so wipe the per-stage dir here before the job writes.
        while IFS= read -r bn; do
            [[ -n "$bn" ]] && SL7RUN "ifdh rm '$OUT/$cfg/$bn'" >/dev/null 2>&1 || true
        done < <(SL7RUN "ifdh ls '$OUT/$cfg'" 2>/dev/null | grep -E '\.(png|pdf)$' | sed 's#.*/##')
        lifetime=$PLOT_LIFETIME
        [[ "$cfg" == *_stage1_* ]] && lifetime=$PLOT_LIFETIME_STAGE1
        log "Launching plot job: $cfg ($n MC / ${nd:-0} data events${mcflag:+ -> MC-only}, lifetime $lifetime) [native jobsub]"
        # A submission that jobsub did not accept (no "Use job id" line, e.g. a
        # transient vault/schedd error) is retried once after a pause. One that
        # WAS accepted is never resubmitted, even if its id cannot be parsed.
        local attempt
        for attempt in 1 2; do
            out=$(NAT "yes | ./batch/launch_spineplot.sh --input='$OUT/output_gOre_1g1p_sys.root' \
                    --output='$OUT/$cfg' --config='$cfg' --tag='$TAG' --gituser='$GITUSER' --lifetime='$lifetime' $mcflag" 2>&1)
            echo "$out" | tee -a "$LOGFILE"
            jid=$(echo "$out" | parse_jobid)
            [[ -n "$jid" ]] && break
            if echo "$out" | grep -q "Use job id"; then
                log "WARN: jobsub accepted $cfg but its job id could not be parsed; not resubmitting (check jobsub_q / $OUT/$cfg by hand)"; break
            fi
            [[ "$attempt" -eq 1 ]] && { log "WARN: jobsub did not accept the plot job for $cfg; retrying in 60s"; sleep 60; }
        done
        [[ -z "$jid" ]] && { log "WARN: could not launch or track the plot job for $cfg — no figures will be checked for it"; continue; }
        pschedd=${jid#*@}; pcluster=${jid%@*}; pcluster=${pcluster%.*}
        plot_jobs+=("$pcluster $pschedd $cfg")
    done

    # All plot jobs are already submitted; watch them together (each gets its
    # figure check in on_cluster_done the moment its own cluster drains).
    local rec recs=()
    for rec in "${plot_jobs[@]}"; do
        set -- $rec
        recs+=("$1 $2 plot:$3")
    done
    [[ ${#recs[@]} -gt 0 ]] && monitor_clusters "${recs[@]}"
}

retrieve(){
    log "=== Stage 5: retrieve figures ==="
    ensure_creds || die "no credentials to pull figures"
    # Named after the run (PROJ_PREFIX = the --sel-toml label, or the mode's
    # default), so signal and sideband downloads are told apart at a glance.
    local dst="$REPO/Plots_${PROJ_PREFIX}_$STAMP" cfg fp bn n empty=()
    mkdir -p "$dst"
    for cfg in "${CONFIGS[@]}"; do
        mkdir -p "$dst/$cfg"
        # enumerate via ifdh ls (SL7), copy each by basename — no shell glob on /pnfs.
        while IFS= read -r fp; do
            [[ -z "$fp" ]] && continue
            bn=$(basename "$fp")
            SL7RUN "ifdh cp '$OUT/$cfg/$bn' '$dst/$cfg/$bn'" >/dev/null 2>&1 || true
        done < <(SL7RUN "ifdh ls '$OUT/$cfg'" 2>/dev/null | grep -E '\.(png|pdf)$')
        n=$(find "$dst/$cfg" -maxdepth 1 -type f \( -name '*.png' -o -name '*.pdf' \) | wc -l)
        log "  $cfg: $n figure(s)"
        [[ "$n" -eq 0 ]] && empty+=("$cfg")
    done
    [[ ${#empty[@]} -gt 0 ]] && log "WARN: no figures retrieved for: ${empty[*]} — see that plot job's log in $DEBUG_DIR (plot:<config> lines above)"
    log "Figures -> $dst ; debug logs -> $DEBUG_DIR ; full log -> $LOGFILE"
}

# ---- environment smoke test ------------------------------------------
check_env(){
    log "=== --check-env: validating native + SL7 plumbing ==="
    local ok=1
    log "[native] jobsub_q ..."
    NAT "jobsub_q -G $EXPERIMENT >/dev/null 2>&1" && log "  native jobsub_q OK" || { log "  native jobsub_q FAILED (NATIVE_SETUP?)"; ok=0; }
    log "[native] medulla.py imports natively (launch path; toml now optional) ..."
    NAT "python3 batch/medulla.py --help >/dev/null 2>&1" && log "  native medulla.py imports OK" \
        || { log "  native medulla.py import FAILED — missing a python dep beyond toml?"; ok=0; }
    log "[SL7] setup_spine + which ifdh/root/hadd ..."
    SL7RUN "command -v ifdh && command -v root && command -v hadd" >/dev/null 2>&1 \
        && log "  SL7 ifdh/root/hadd OK" || { log "  SL7 tools NOT found (SL7_SETUP / image?)"; ok=0; }
    log "[SL7] ifdh ls scratch ..."
    SL7RUN "ifdh ls /pnfs/icarus/scratch/users/$USERNAME/ >/dev/null 2>&1" \
        && log "  SL7 ifdh ls OK" || log "  SL7 ifdh ls FAILED (creds? bind?)"

    # --- product versions -------------------------------------------------
    # The grid pins sbnana in batch/submit.sh; the LOCAL Stage-3 run_systematics
    # is built in whatever setup_spine provides. Require local >= grid pin, so
    # the weight reader (caf::GetCAFType, needs >= v10_01_04) matches the grid.
    local want have ups root_v srp
    want=$(awk '/^setup sbnana /{print $3; exit}' batch/submit.sh)
    ups=$(SL7RUN "ups active" 2>/dev/null)
    have=$(printf '%s\n' "$ups" | awk '$1=="sbnana"{print $2; exit}')
    root_v=$(SL7RUN "root-config --version" 2>/dev/null | tail -1)
    log "[SL7] product versions: sbnana=${have:-?} (grid pin ${want:-?}), root=${root_v:-?}"
    if [[ -z "$have" ]]; then
        log "  sbnana not in 'ups active' after setup_spine — cannot verify it; check SL7_SETUP"; ok=0
    elif [[ -n "$want" ]] && ! printf '%s\n%s\n' "${want#v}" "${have#v}" | tr '_' '.' | sort -V -C; then
        log "  sbnana $have is OLDER than the grid pin $want — rebuild/setup with a newer sbnana"; ok=0
    else
        log "  sbnana OK (>= grid pin)"
    fi
    srp=$(SL7RUN "echo \$SRPROXY_INC" 2>/dev/null | tail -1)
    if [[ -n "$srp" ]] && SL7RUN "test -d '$srp'" >/dev/null 2>&1; then
        log "  SRPROXY_INC OK ($srp)"
    else
        log "  SRPROXY_INC unset or missing ('${srp}') — the systematics build needs it"; ok=0
    fi

    # --- local build freshness -------------------------------------------
    # Stage 3 runs build/systematics/run_systematics. A build older than any
    # systematics/shared source (e.g. after a git pull/merge) silently runs OLD
    # code, so treat that as a failure. The local selection binary is only for
    # local tests (the grid builds its own), so a stale one is a warning.
    local bin stale
    bin=build/systematics/run_systematics
    if [[ ! -x "$bin" ]]; then
        log "  $bin missing — build medulla in build/ (inside SL7) before Stage 3"; ok=0
    else
        stale=$(find systematics shared cmake CMakeLists.txt \( -name '*.cc' -o -name '*.h' -o -name 'CMakeLists.txt' -o -name '*.cmake' \) -newer "$bin" 2>/dev/null | head -5)
        if [[ -n "$stale" ]]; then
            log "  $bin is STALE — older than: $(echo $stale | tr '\n' ' ')… rebuild build/ (SL7)"; ok=0
        else
            log "  $bin up to date"
        fi
    fi
    bin=build/selection/medulla
    if [[ -x "$bin" ]]; then
        stale=$(find selection shared \( -name '*.cc' -o -name '*.h' -o -name 'CMakeLists.txt' \) -newer "$bin" 2>/dev/null | head -1)
        [[ -n "$stale" ]] && log "  WARN: $bin older than $stale — local selection tests would use old code (grid builds its own)"
    fi
    [[ "$ok" -eq 1 ]] && log "check-env: PASS" || log "check-env: FAIL — fix the items above before a real run"
    return $((1-ok))
}

main(){
    log "CC sideband run starting (stamp $STAMP)"
    preflight
    if [[ "$CHECK_ENV" -eq 1 ]]; then check_env; exit $?; fi
    start_krb_renewer
    if [[ "$PLOTS_ONLY" -eq 1 ]]; then
        log "Plots-only mode: reusing sys ROOT $SYS_ROOT"
        submit_plots; retrieve; log "DONE."; return
    fi
    if [[ "$SYS_ONLY" -eq 1 ]]; then
        [[ -s "$SEL_HADD" ]] || die "--sys-only: no merged selection output $SEL_HADD (run --select-only first)"
        log "Sys-only mode: systematics on $SEL_HADD with $SYS_TOML"
        do_systematics
        log "DONE (systematics only). Output: $SYS_ROOT"; return
    fi
    [[ -n "$RESUME_PROJ" ]] && log "Resume mode: PROJ=$PROJ (skipping Stage 1)${SEL_CLUSTER:+; waiting for cluster $SEL_CLUSTER@$SEL_SCHEDD to drain first}"
    [[ -z "$RESUME_PROJ" ]] && submit_selection
    gather_and_merge
    if [[ "$SELECT_ONLY" -eq 1 ]]; then
        log "Select-only mode: stopping after hadd. Selection output: $SEL_HADD"
        log "DONE (selection only)."; return
    fi
    do_systematics
    submit_plots
    retrieve
    log "DONE."
}
main "$@"
