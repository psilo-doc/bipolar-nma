#!/bin/bash

TEMPLATE_SCRIPT="${PROJECT_ROOT}/01_scripts/step3_dual_regression/submit_script.sh"
BASE_DIR="${PROJECT_ROOT}/02_peak_outputs"

# CT Studies
echo "Creating submit scripts for CT studies..."
cd ${BASE_DIR}/ct_studies/centroid_8mm_spheres

for i in `ls -d *`; do
  # Skip documentation directory
  if [ "$i" == "documentation" ]; then
    continue
  fi

  cp ${TEMPLATE_SCRIPT} ./$i/scinet_SCAsubmit.sh
  sed -i '' "s/STUDYNAME/$i/g" ./$i/scinet_SCAsubmit.sh
done

# Coordinate Studies
echo "Creating submit scripts for coordinate studies..."
cd ${BASE_DIR}/coordinate_studies

for i in `ls -d *`; do
  cp ${TEMPLATE_SCRIPT} ./$i/scinet_SCAsubmit.sh
  sed -i '' "s/STUDYNAME/$i/g" ./$i/scinet_SCAsubmit.sh
done

# Non-coordinate Studies
echo "Creating submit scripts for non-coordinate studies..."
cd ${BASE_DIR}/non_coordinate

for i in `ls -d *`; do
  cp ${TEMPLATE_SCRIPT} ./$i/scinet_SCAsubmit.sh
  sed -i '' "s/STUDYNAME/$i/g" ./$i/scinet_SCAsubmit.sh
done

# Thalamus Studies (use _thal suffix to distinguish from original runs)
echo "Creating submit scripts for thalamus studies..."
THALAMUS_DIR="${PROJECT_ROOT}/02_peak_outputs/thalamus_studies"
cd ${THALAMUS_DIR}

for i in `ls -d *`; do
  cp ${TEMPLATE_SCRIPT} ./$i/scinet_SCAsubmit.sh
  sed -i '' "s/STUDYNAME/${i}_thal/g" ./$i/scinet_SCAsubmit.sh
done

echo "Done! Submit scripts created for all studies (CT, coordinate, non-coordinate, and thalamus)."
