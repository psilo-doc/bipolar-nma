#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=SCA_STUDYNAME
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=40
#SBATCH --time=01:00:00

# -- make sure logs dir exists
mkdir -p /scratch/USERNAME/logs

# -- load modules (Trillium versions)
module load StdEnv/2020
module load fsl/6.0.4
export FSLOUTPUTTYPE=NIFTI_GZ
export PATH=$FSLDIR/bin:$PATH

export SUBJECTS=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/subjects.txt
export SIZE=$(( $(wc -l < ${SUBJECTS}) / $SLURM_JOB_NUM_NODES + 1 ))
export SUBSETS=$(realpath $(split --lines=$SIZE \
    --numeric-suffixes=1 \
    --suffix-length=$(printf "%s" "$SLURM_JOB_NUM_NODES" | wc -c) \
    --verbose ${SUBJECTS} \
    ${SLURM_JOB_NAME}_subset_ | awk '{print $3}'))

main() {
  if [[ $SLURM_JOB_NUM_NODES -gt 1 ]]; then
    export INDEX=$SLURM_PROCID
    export INDEX_MAP=$(echo "$SUBSETS" | head -n $INDEX | tail -n 1)
  else
    cp ${SUBJECTS} .
    export INDEX_MAP=$(realpath $(basename ${SUBJECTS}))
  fi

  echo "$SLURMD_NODENAME working on $INDEX_MAP, subset of $(wc -l < ${INDEX_MAP}) subjects"

  parallel_run() {
    export ID=$1
    export OUTPUT_DIR=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/${ID}/SCA_STUDYNAME
    export INPUT_DIR=/scratch/USERNAME/bipolar_network_meta_analysis/input/HCP_fMRI/${ID}/MNINonLinear/Results/rfMRI_REST1_LR
    export SEED_DIR=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS/STUDYNAME

    echo "Running dual_regression for $ID"
    rm -rf $OUTPUT_DIR
    mkdir -p $OUTPUT_DIR

    dual_regression $SEED_DIR/all_peaks.nii.gz 0 -1 0 $OUTPUT_DIR $INPUT_DIR/rfMRI_REST1_LR_hp2000_clean.nii.gz
  }; export -f parallel_run

  parallel --no-notice --keep-order --memfree 8G --jobs 20 "parallel_run {}" :::: ${INDEX_MAP}
}; export -f main

srun --export=ALL bash -c "main"