#!/bin/bash

#SBATCH -N 1
#SBATCH -c 1
#SBATCH --mem=2000
#SBATCH --mail-type=END
#SBATCH -o "imi_output.log"
#SBATCH --open-mode=append

## Uncomment to use PBS
###PBS -l nodes=1,ncpus=1
###PBS -o "imi_output.log"

# This script will run the Integrated Methane Inversion (IMI) with GEOS-Chem.
# For documentation, see https://imi.readthedocs.io.
#
# Authors: Daniel Varon, Melissa Sulprizio, Lucas Estrada, Will Downs


## Config log rotation - preserves history across re-launches with the same config
if [[ $# == 1 ]]; then
    _imi_cfg="$1"
else
    _imi_cfg="config.yml"
fi
_imi_tag=$(basename "$_imi_cfg" .yml)
_imi_log="imi_output.log"
_imi_sentinel="imi_output.log.tag"

if [[ -s "$_imi_log" && -f "$_imi_sentinel" ]]; then
    _imi_prev=$(<"$_imi_sentinel")
    if [[ "$_imi_prev" != "$_imi_tag" ]]; then
        _imi_ts=$(date +%Y%m%d_%H%M%S)
        cp "$_imi_log" "imi_output.${_imi_prev}.${_imi_ts}.bak.log"
        # Truncate instead of delete, because slurm has the file open
        : > "$_imi_log"
    fi
fi
# Always copy the current tag into the sentinel file
echo "$_imi_tag" > "$_imi_sentinel"

printf "\n================================================================================\n"
printf "IMI invocation: %s  job=%s  config=%s\n" \
    "$(date -u +'%Y-%m-%dT%H:%M:%SZ')" "${SLURM_JOB_ID:-no-slurm}" "$_imi_tag"
printf "================================================================================\n"

unset _imi_cfg _imi_tag _imi_log _imi_sentinel _imi_prev _imi_ts

# Always update the git submodules before running the IMI
git submodule update --init --recursive

##=======================================================================
## Import Shell functions
##=======================================================================
source src/utilities/common.sh
source src/components/setup_component/setup.sh
source src/components/template_component/template.sh
source src/components/statevector_component/statevector.sh
source src/components/hemco_prior_emis_component/hemco_prior_emis.sh
source src/components/preview_component/preview.sh
source src/components/spinup_component/spinup.sh
source src/components/jacobian_component/jacobian.sh
source src/components/inversion_component/inversion.sh
source src/components/posterior_component/posterior.sh
source src/components/kalman_component/kalman.sh
source src/components/osse_component/osse_sim.sh

# trap and exit on errors
trap 'imi_failed $LINENO' ERR

start_time=$(date)
setup_start=$(date +%s)

##=======================================================================
## Parse config.yml file
##=======================================================================

printf "\n=== PARSING CONFIG FILE (run_imi.sh) ===\n"

# Check if user has specified a configuration file
if [[ $# == 1 ]]; then
    ConfigFile=$1
else
    ConfigFile="config.yml"
fi

# Get the conda environment name and source file
# These variables are sourced manually because
# we need the python environment to parse the yaml file
PythonEnv=$(grep '^PythonEnv:' ${ConfigFile} |
    sed 's/PythonEnv://' |
    sed 's/#.*//' |
    sed 's/^[[:space:]]*//' |
    tr -d '"')

# Load conda/mamba/micromamba and append the current directory to PYTHONPATH
source $PythonEnv
export PYTHONPATH=${PYTHONPATH}:$(pwd -P)

# Parsing the config file
eval $(python src/utilities/parse_yaml.py ${ConfigFile})

if [[ -z "$GEOSChemEnv" ]]; then
    printf "\nWarning: GEOS-Chem environment not specified in config file.\n"
    printf "GEOS-Chem dependencies are assumed to be preloaded\n"
else
    # Load environment for compiling and running GEOS-Chem
    if [ ! -f "${GEOSChemEnv}" ]; then
        printf "\nGEOS-Chem environment file ${GEOSChemEnv} does not exist!"
        printf "\nIMI $RunName Aborted\n"
        exit 1
    else
        printf "\nLoading GEOS-Chem environment: ${GEOSChemEnv}\n"
            source ${GEOSChemEnv}
    fi

    # If scheduler is PBS, get the list of needed sites
    if [[ "$SchedulerType" = "PBS" ]]; then
        convert_sbatch_to_pbs
        sed -i -e "s/SLURM_ARRAY_TASK_ID/PBS_ARRAY_INDEX/g" ${OutputPath}/src/geoschem_run_scripts/run_jacobian_simulations.sh
        sed -i '/^export OMP_NUM_THREADS=\$SLURM_CPUS_PER_TASK/s/^/# /' ${OutputPath}/src/geoschem_run_scripts/run.template
    fi
fi

# Check all necessary config variables are present
python src/utilities/sanitize_input_yaml.py $ConfigFile || imi_failed

# Set path to IMI runs
RunDirs="${OutputPath}/${RunName}"

##=======================================================================
## Standard settings
##=======================================================================

# In safe mode check whether selected options will overwrite existing files
if "$SafeMode"; then

    # Check if directories exist before creating them
    if ([ -d "${RunDirs}/spinup_run" ] && "$SetupSpinupRun") ||
        ([ -d "${RunDirs}/jacobian_runs" ] && "$SetupJacobianRuns") ||
        ([ -d "${RunDirs}/inversion" ] && "$SetupInversion") ||
        ([ -d "${RunDirs}/posterior_run" ] && "$SetupPosteriorRun"); then

        printf "\nERROR: Run directories in ${RunDirs}/"
        printf "\n   already exist. Please change RunName or change the"
        printf "\n   Setup* options to false in the IMI config file.\n"
        printf "\n  To proceed, and overwrite existing run directories, set"
        printf "\n  SafeMode in the config file to false.\n"
        printf "\nIMI $RunName Aborted\n"
        exit 1
    fi

    # Check if output from previous runs exists
    if ([ -d "${RunDirs}/spinup_run" ] && "$DoSpinup") ||
        ([ -d "${RunDirs}/jacobian_runs" ] && "$DoJacobian") ||
        ([ -d "${RunDirs}/inversion" ] && "$DoInversion") ||
        ([ -d "${RunDirs}/posterior_run/OutputDir/" ] && "$DoPosterior"); then
        printf "\nWARNING: Output files in ${RunDirs}/"
        printf "\n  may be overwritten. Please change RunName in the IMI"
        printf "\n  config file to avoid overwriting files.\n"
        printf "\n  To proceed, and overwrite existing output files, set"
        printf "\n  SafeMode in the config file to false.\n"
        printf "\nIMI $RunName Aborted\n"
        exit 1
    fi
fi

# Path to inversion setup
InversionPath=$(pwd -P)
ConfigPath=${InversionPath}/${ConfigFile}

# add inversion path to python path
export PYTHONPATH=${PYTHONPATH}:${InversionPath}

# Make run directory
mkdir -p -v ${RunDirs}

# Set/Collect information about the GEOS-Chem version, IMI version,
# and TROPOMI processor version
GEOSCHEM_VERSION=14.7.1
IMI_VERSION=$(git describe --tags)
TROPOMI_PROCESSOR_VERSION=$(grep 'VALID_TROPOMI_PROCESSOR_VERSIONS =' src/utilities/download_TROPOMI.py |
    sed 's/VALID_TROPOMI_PROCESSOR_VERSIONS = //' |
    tr -d '"')

# copy config file to run directory and add some run information to it for reference
cp $ConfigFile "${RunDirs}/config_${RunName}.yml"
echo ""
echo "## ================== IMI run information ==================" >>"${RunDirs}/config_${RunName}.yml"
echo "# Run with IMI version: ${IMI_VERSION}" >>"${RunDirs}/config_${RunName}.yml"
echo "# GEOS-Chem version: ${GEOSCHEM_VERSION}" >>"${RunDirs}/config_${RunName}.yml"
echo "# TROPOMI/blended processor version(s): ${TROPOMI_PROCESSOR_VERSION}" >>"${RunDirs}/config_${RunName}.yml"

##=======================================================================
##  Download the TROPOMI data
##=======================================================================
# Download TROPOMI or blended dataset from AWS
satelliteCache=${RunDirs}/satellite_data

if [[ -z "$DataPathObs" ]]; then
    mkdir -p -v $satelliteCache

    downloadCommand=(
        python -m src.utilities.manage_observations download
        "$SatelliteProduct" "$StartDate" "$EndDate" "$satelliteCache"
    )
    submit_job $SchedulerType true $RequestedMemory $RequestedCPUs $RequestedTime $SchedulerPartition "${downloadCommand[@]}"
else
    # use existing tropomi data and create a symlink to it
    if [[ ! -L $satelliteCache ]]; then
        ln -s $DataPathObs $satelliteCache
        if [[ "$SatelliteProduct" == "BlendedTROPOMI" ]]; then
            blendedEnvFile="${InversionPath}/write_blended_files/resources/environment.yml"
            if ! conda env list | awk '$1 == "blnd_env" { found=1 } END { exit !found }'; then
                printf "\nCreating conda environment blnd_env for blended TROPOMI processing\n"
                conda env create --file "$blendedEnvFile"
            fi

            # DataPathObs contains the operational TROPOMI files.  The IMI
            # blended product expects the generated BLND files at the root of
            # its observation directory. The writer adds a "blended"
            # subdirectory to outdir, so keep its output under the run
            # directory and point satelliteCache to that final directory.
            blendedDataRoot="${RunDirs}/blended_tropomi_observations"
            blendedDataPath="${blendedDataRoot}/blended"
            blendedWriterPath="${InversionPath}/write_blended_files"
            mkdir -p "$blendedDataRoot"

            # The writer imports its settings from config.py and processes one
            # month at a time.  Updating these two values here keeps the
            # generated files limited to this inversion's date range.
            writerConfig="${blendedWriterPath}/config.py"
            sed -i \
                -e "s|^outdir=.*|outdir=\"${blendedDataRoot}\"|" \
                "$writerConfig"

            if [[ ! -f "${blendedWriterPath}/resources/model_lgbm.pkl" ]]; then
                gunzip -k "${blendedWriterPath}/resources/model_lgbm.pkl.gz"
            fi

            # TODO: we should make this scheduler-agnostic, but for now we assume slurm
            # Submit a slurm job array to generate the blended files for the inversion period (the processing is done on a per-month basis)
            startYear=${StartDate:0:4}
            startMonth=${StartDate:4:2}
            endYear=${EndDate:0:4}
            endMonth=${EndDate:4:2}
            monthCount=$(( (10#$endYear - 10#$startYear) * 12 +
                10#$endMonth - 10#$startMonth + 1 ))
            startMonthDate="${StartDate:0:6}01"
            monthArray=()
            for ((monthOffset = 0; monthOffset < monthCount; monthOffset++)); do
                monthArray+=("$(date -d "${startMonthDate} +${monthOffset} month" +%Y%m)")
            done
            # Slurm limits index values, so map small indices to the months
            # computed above using positional arguments in the wrapped shell.
            monthArraySpec="0-$((${#monthArray[@]} - 1))"

            # the wrapped command creates a new directory for each month to avoid race conditions when multiple months are processed in parallel
            blendedArrayWrap="
                set -- ${monthArray[*]}
                shift \${SLURM_ARRAY_TASK_ID}
                month=\$1
                module load miniforge
                conda activate blnd_env
                for mode in OFFL RPRO NRTI
                do
                    sourcePattern=\"${DataPathObs}/S5P_\${mode}_L2__CH4____\${month}*.nc\"
                    set -- \"${DataPathObs}/S5P_\${mode}_L2__CH4____\${month}\"*.nc
                    if [ ! -f \"\$1\" ]
                    then
                        printf '\\nNo %s TROPOMI files found for %s in %s\\n' \"\${mode}\" \"\${month}\" \"${DataPathObs}\"
                        continue
                    fi
                    jobDir=\"${blendedDataRoot}/writer_\${month}\"
                    mkdir -p \"\${jobDir}\"
                    ln -sfn \"${blendedWriterPath}/scripts\" \"\${jobDir}/scripts\"
                    ln -sfn \"${blendedWriterPath}/resources\" \"\${jobDir}/resources\"
                    sed -e 's|^outdir=.*|outdir=\"${blendedDataRoot}\"|' -e \"s|^src_regex=.*|src_regex=\\\"\${sourcePattern}\\\"|\" \"${writerConfig}\" > \"\${jobDir}/config.py\"
                    cd \"\${jobDir}\"
                    python -B -m scripts.write_blended_files || exit \$?
                done
            "

            blendedSubmitCommand=(sbatch --wait \
                --array="$monthArraySpec" \
                -J write_blended \
                -p "$SchedulerPartition" \
                -t "$RequestedTime" \
                --mem "$RequestedMemory" \
                -c "$RequestedCPUs" \
                --wrap "$blendedArrayWrap")
            printf 'Submitting blended TROPOMI array: '
            printf '%q ' "${blendedSubmitCommand[@]}"
            printf '\n'
            "${blendedSubmitCommand[@]}"

            # Replace the temporary link created above with a link to the
            # generated product directory before validation and the IMI run.
            rm "$satelliteCache"
            ln -s "$blendedDataPath" "$satelliteCache"
        fi
    fi
fi

# Validate files using rules appropriate to the configured observation product.
python -m src.utilities.validate_observation_directory "$satelliteCache" "$SatelliteProduct"

##=======================================================================
##  Run the setup script
##=======================================================================
if "$RunSetup"; then
    setup_imi
fi
setup_end=$(date +%s)

##=======================================================================
##  Submit spinup simulation
##=======================================================================
if "$DoSpinup"; then
    run_spinup
fi

if ("$DoOSSE" && "$EnableOSSE"); then
    setup_osse
    run_osse
fi

##=======================================================================
##  Run Kalman Filter Mode
##=======================================================================
if "$KalmanMode"; then
    setup_kf
    run_kf
fi

##=======================================================================
##  Submit Jacobian simulation
##=======================================================================
if ("$DoJacobian" && ! "$KalmanMode"); then
    run_jacobian
fi

##=======================================================================
##  Process data and run inversion
##=======================================================================
if ("$DoInversion" && ! "$KalmanMode"); then
    run_inversion
fi

##=======================================================================
##  Submit posterior simulation and process the output
##=======================================================================
if ("$DoPosterior" && ! "$KalmanMode"); then
    run_posterior
fi

printf "\n=== DONE RUNNING THE IMI ===\n"

# Run time
end_time=$(date)
printf "\nIMI started : %s" "$start_time"
printf "\nIMI ended   : %s" "$end_time"
printf "\n"

if ! "$KalmanMode"; then
    print_stats
fi

# Copy output log to run directory for storage
if [[ -f ${InversionPath}/imi_output.log ]]; then
    cp "${InversionPath}/imi_output.log" "${RunDirs}/imi_output.log"
fi

# copy config file to run directory
cd $InversionPath
cp $ConfigFile "${RunDirs}/config_${RunName}.yml"

# Upload output to S3 if specified
if "$S3Upload"; then
    python src/utilities/s3_upload.py $ConfigFile
fi

exit 0
