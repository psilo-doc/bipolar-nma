#!/bin/bash

# This script creates randomise submit scripts for each study
# Run this on your Mac before copying to cluster

TEMPLATE_SCRIPT="${PROJECT_ROOT}/01_scripts/step4_randomise/run_randomise_template.sh"
BASE_DIR="${PROJECT_ROOT}/02_peak_outputs"

# CT Studies
echo "Creating randomise scripts for CT studies..."
cd ${BASE_DIR}/ct_studies/centroid_8mm_spheres

for i in $(ls -d */); do
  i=${i%/}
  # Skip documentation directory
  if [ "$i" == "documentation" ]; then
    continue
  fi
  
  cp ${TEMPLATE_SCRIPT} ./$i/run_randomise.sh
  sed -i '' "s/STUDYNAME/$i/g" ./$i/run_randomise.sh
done

# Coordinate Studies
echo "Creating randomise scripts for coordinate studies..."
cd ${BASE_DIR}/coordinate_studies

for i in $(ls -d */); do
  i=${i%/}
  cp ${TEMPLATE_SCRIPT} ./$i/run_randomise.sh
  sed -i '' "s/STUDYNAME/$i/g" ./$i/run_randomise.sh
done

# Non-coordinate Studies
echo "Creating randomise scripts for non-coordinate studies..."
cd ${BASE_DIR}/non_coordinate

for i in $(ls -d */); do
  i=${i%/}
  cp ${TEMPLATE_SCRIPT} ./$i/run_randomise.sh
  sed -i '' "s/STUDYNAME/$i/g" ./$i/run_randomise.sh
done

# Thalamus Studies (use _thal suffix to distinguish from original runs)
echo "Creating randomise scripts for thalamus studies..."
THALAMUS_DIR="${PROJECT_ROOT}/02_peak_outputs/thalamus_studies"
cd ${THALAMUS_DIR}

for i in $(ls -d */); do
  i=${i%/}
  cp ${TEMPLATE_SCRIPT} ./$i/run_randomise.sh
  sed -i '' "s/STUDYNAME/${i}_thal/g" ./$i/run_randomise.sh
done

echo "Done! Randomise scripts created for all studies."
