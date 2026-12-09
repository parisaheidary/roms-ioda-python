#!/bin/bash
#######################################################################
## WCOFS ROMS nonlinear model in VERIFICATION mode with IODA          #
## observation operators (CPP: VERIFICATION, IODA_OBS).               #
##                                                                    #
## Runs ONE NLM window (no 4D-Var, no cycling) and computes H(x) at   #
## the observation locations. ROMS writes one output file per input   #
## IODA file: <obs basename>_hofx.nc4, in the run directory.          #
##                                                                    #
## Templates (in the same directory as this script):                  #
##   roms_wcofs_verif.tmp   ROMS standard input (from WCOFS DA .tmp)   #
##   s4dvar_ioda.tmp        4D-Var input; only the observation block   #
##                          (NOBSFILES, OBSname) is used               #
##                                                                    #
## Usage:  sbatch submit_verification.sh                              #
##         (edit the "User parameters" section first)                 #
#######################################################################

#SBATCH --exclusive
#SBATCH --partition=batch
#SBATCH --clusters=C6
#SBATCH --account=bil-cifim10
#SBATCH --mail-user=parisa.heidary@noaa.gov
#SBATCH --mail-type=ALL
#SBATCH --qos=urgent
#SBATCH --job-name=VERIF
#SBATCH --nodes=40
#SBATCH --ntasks=800
#SBATCH --ntasks-per-node=20
#SBATCH --cpus-per-task=1
#SBATCH --time=00-00:30:00
#SBATCH --output=log.verif.%j
#SBATCH --error=err.verif.%j
#SBATCH --export=ALL

module purge
module load Core/24.11
module load PrgEnv-cray/8.5.0
module load cce/17.0.0
module load craype/2.7.30
module load cray-hdf5/1.12.2.9
module load cray-netcdf/4.9.0.9

set -e

#######################################################################
## User parameters
#######################################################################

BASE=/gpfs/f6/bil-cifim10/proj-shared/3DMDA/Parisa.Heidary

# ROMS source (develop branch, for varinfo.yaml) and executable
ROMS_SRC=${BASE}/ROMs/Roms_dir/Roms_20261209/roms
ROMS_EXE=${BASE}/ROMS_ioda_test/ROMS_NL/romsM

# Templates directory (where this script and the .tmp files are)
TMPL_DIR=${SLURM_SUBMIT_DIR:-$PWD}

# Window: CYCLE_DATE is the END of the window (same naming as the
# WCOFS DA cycles), the window starts INTERVAL days earlier at 03z.
CYCLE_DATE=20240401
INTERVAL=3                              # days (NTIMES=2880, DT=90 in .tmp)
ROMS_TIMEREF=2016-01-01                 # TIME_REF in .tmp

# Initial conditions (background at the window start)
##INI_FILE=${BASE}/WCOFS/Benchmark/ExpDA_23/Analysis/${CYCLE_DATE}/rst.nowcast.20240329.nc
INI_FILE=${BASE}/WCOFS/Benchmark/ForecastNonDa_new/20240329/rst.nowcast.20240329.nc

# Forcing for this window (same files as the DA cycle)
FRC_DIR=${BASE}/WCOFS/WCOFSDA_Forcing/${CYCLE_DATE}
SSFNAME=${BASE}/WCOFS/Rivers/WCOFS_410_Rivers_Final.nc

# Stations file (only read if STATIONS is defined in the header)
STA_FILE=${BASE}/WCOFS/Benchmark/ExpDA_23/Analysis/nos.wcofs4-da.stations.in

# IODA observation files: ${OBS_DIR}/${OBS_PREFIX}_<type>_${OBS_SUFFIX}.nc4
# Only the types that exist are used. Use "temp" or "ptemp", not both.
#OBS_DIR=${BASE}/ROMS_ioda_test/output_hw2
OBS_DIR=${BASE}/ROMS_ioda_test/output_hw1
OBS_PREFIX=wcofs
#OBS_SUFFIX=2024032903
OBS_SUFFIX=2024040103
OBS_TYPES="adt sst sss temp salt uv_codar"

# Run directory and output file names
#RUN_DIR=${TMPL_DIR}/${CYCLE_DATE}
RUN_DIR=${TMPL_DIR}/${CYCLE_DATE}_noavg
Fprefix=wcofs_verif
Fsuffix=${CYCLE_DATE}

# Tiling (NtileI x NtileJ must equal --ntasks)
nPETsX=16
nPETsY=50

# Output intervals (time steps, DT=90 s)
MyNHIS=40                               # 1 h
MyNDEFHIS=2880                          # one history file
MyNQCK=40                               # 1 h

#######################################################################
## Nothing to change below
#######################################################################

# sed substitution: KEY -> VALUE in FILE ('|' delimiter for paths)
subst() { sed -i "s|$2|$3|g" "$1"; }

# DSTART (days since ROMS_TIMEREF) at the window start, 03z
WSTART=$(date -u -d "${CYCLE_DATE} -${INTERVAL} days" +%Y%m%d)
DSTART_DAYS=$(( ( $(date -u -d "${WSTART}" +%s) - $(date -u -d "${ROMS_TIMEREF}" +%s) ) / 86400 ))
DSTART="${DSTART_DAYS}.125d0"

# Forcing file names (naming changed on 2024-09-10)
if [ "${CYCLE_DATE}" -lt 20240910 ]; then
  BRYNAME=${FRC_DIR}/nos.wcofs_da.obc.${CYCLE_DATE}.t03z.nc
  CLMNAME=${FRC_DIR}/nos.wcofs_da.clim.${CYCLE_DATE}.t03z.nc
  FRCNAME=${FRC_DIR}/nos.wcofs_da.met.nowcast.${CYCLE_DATE}.t03z.nc
else
  BRYNAME=${FRC_DIR}/wcofs_da.t03z.${CYCLE_DATE}.obc.nc
  CLMNAME=${FRC_DIR}/wcofs_da.t03z.${CYCLE_DATE}.clim.nc
  FRCNAME=${FRC_DIR}/wcofs_da.t03z.${CYCLE_DATE}.met.nowcast.nc
fi

ROMS_INP=roms_${Fprefix}_${Fsuffix}.in
INP_4DVAR=s4dvar.in

echo "=================================================================="
echo " WCOFS NLM VERIFICATION (IODA)"
echo "   ROMS executable : ${ROMS_EXE}"
echo "   Window          : ${WSTART} 03z to ${CYCLE_DATE} 03z  (DSTART=${DSTART})"
echo "   Initial cond.   : ${INI_FILE}"
echo "   Forcing         : ${FRC_DIR}"
echo "   Run directory   : ${RUN_DIR}"
echo "=================================================================="

# Check inputs
for f in "${ROMS_EXE}" "${INI_FILE}" "${BRYNAME}" "${CLMNAME}" "${FRCNAME}" \
         "${SSFNAME}" "${TMPL_DIR}/roms_wcofs_verif.tmp" "${TMPL_DIR}/s4dvar.in" \
         "${ROMS_SRC}/ROMS/External/varinfo.yaml"; do
  [ -e "$f" ] || { echo "ERROR: missing $f"; exit 1; }
done

mkdir -p "${RUN_DIR}"
cd "${RUN_DIR}"

# Initial conditions (copy, ROMS may write to it)
INI_NAME=$(basename "${INI_FILE}")
cp -f "${INI_FILE}" "${INI_NAME}"
chmod u+w "${INI_NAME}"

# Stations file, if present
if [ -f "${STA_FILE}" ]; then
  cp -f "${STA_FILE}" .
  SPOSNAM=$(basename "${STA_FILE}")
else
  echo "WARNING: stations file not found (${STA_FILE}); only needed if STATIONS is defined"
  SPOSNAM=stations.in
fi

# IODA observation files: clean copies in the run directory
OBS_LIST=()
for t in ${OBS_TYPES}; do
  f=${OBS_DIR}/${OBS_PREFIX}_${t}_${OBS_SUFFIX}.nc4
  if [ -f "$f" ]; then
    cp -f "$f" .
    OBS_LIST+=("$(basename "$f")")
  else
    echo "   (no ${t} file: $f)"
  fi
done
NOBS=${#OBS_LIST[@]}
[ ${NOBS} -gt 0 ] || { echo "ERROR: no IODA files found in ${OBS_DIR}"; exit 1; }
echo "   IODA files (${NOBS}): ${OBS_LIST[*]}"

# ROMS standard input
cp -f "${TMPL_DIR}/roms_wcofs_verif.tmp" "${ROMS_INP}"
subst ${ROMS_INP} MyVARNAME  "${ROMS_SRC}/ROMS/External/varinfo.yaml"
subst ${ROMS_INP} MyNtileI   ${nPETsX}
subst ${ROMS_INP} MyNtileJ   ${nPETsY}
subst ${ROMS_INP} MyNHIS     ${MyNHIS}
subst ${ROMS_INP} MyNDEFHIS  ${MyNDEFHIS}
subst ${ROMS_INP} MyNQCK     ${MyNQCK}
subst ${ROMS_INP} MyDSTART   "${DSTART}"
subst ${ROMS_INP} MyININAME  "${INI_NAME}"
subst ${ROMS_INP} MyBRYNAME  "${BRYNAME}"
subst ${ROMS_INP} MyCLMNAME  "${CLMNAME}"
subst ${ROMS_INP} MyFRCNAME  "${FRCNAME}"
subst ${ROMS_INP} MySSFNAME  "${SSFNAME}"
subst ${ROMS_INP} MyAPARNAM  "${INP_4DVAR}"
subst ${ROMS_INP} MySPOSNAM  "${SPOSNAM}"
subst ${ROMS_INP} MyFprefix  "${Fprefix}"
subst ${ROMS_INP} MyFsuffix  "${Fsuffix}"

# 4D-Var input: observation block (multi-file, backslash continuation)
cp -f "${TMPL_DIR}/s4dvar.in" "${INP_4DVAR}"
subst ${INP_4DVAR} MyNOBSFILES ${NOBS}
subst ${INP_4DVAR} MyFprefix   "${Fprefix}"
subst ${INP_4DVAR} MyFsuffix   "${Fsuffix}"
BLOCK=""
for i in "${!OBS_LIST[@]}"; do
  if [ $i -eq 0 ]; then
    line="        OBSname == ${OBS_LIST[$i]}"
  else
    line="                   ${OBS_LIST[$i]}"
  fi
  [ $i -lt $((NOBS-1)) ] && line="${line} \\"
  BLOCK="${BLOCK}${line}"$'\n'
done
# Insert the block with sed (awk -v would drop the backslash-newlines)
printf "%s" "${BLOCK}" > obs_block.tmp
sed -i -e '/^ *OBSname == MyOBSname/{r obs_block.tmp' -e 'd}' ${INP_4DVAR}
rm -f obs_block.tmp

echo "------------------------------------------------------------------"
grep -n -A$((NOBS+1)) "NOBSFILES" ${INP_4DVAR}
echo "------------------------------------------------------------------"

# Check that no placeholder is left
if grep -n "My[A-Z][A-Za-z]*" ${ROMS_INP} ${INP_4DVAR} | grep -v ":!" | grep -v -E "MyFile.dat|MyAppCPP"; then
  echo "ERROR: unreplaced placeholders above"; exit 1
fi

# Run
ln -sf "${ROMS_EXE}" romsM
echo "srun -n $(( nPETsX * nPETsY )) ./romsM ${ROMS_INP}"
t0=$(date +%s)
srun -n $(( nPETsX * nPETsY )) ./romsM ${ROMS_INP} > log.roms 2>&1 || \
  echo "WARNING: ROMS exited with non-zero status, check ${RUN_DIR}/log.roms"
echo "ROMS run time: $(( $(date +%s) - t0 )) s"

# Report H(x) output files
echo "H(x) files:"
ls -l *_hofx.nc4 2>/dev/null || echo "   none found, check log.roms"

mv ${SLURM_SUBMIT_DIR:-.}/log.verif.${SLURM_JOB_ID} ${SLURM_SUBMIT_DIR:-.}/err.verif.${SLURM_JOB_ID} . 2>/dev/null || true
exit 0
