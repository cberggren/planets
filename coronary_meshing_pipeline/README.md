# Coronary artery point-cloud starter pipeline

This folder provides a synthetic starter dataset for coronary meshing workflows:

- Main vessel **lumen** point cloud (`main_lumen.vtx`)
- Main vessel **EEM** point cloud (`main_eem.vtx`)
- Main vessel **outer adventitia** point cloud (`main_outer_adventitia.vtx`), generated as **0.4 mm offset from EEM**
- Five branch lumen point clouds (`branch_1_lumen.vtx` ... `branch_5_lumen.vtx`)

The generated main vessel is curved in 3D and has a target length of 50 mm.

## Generate dataset

```bash
python3 coronary_meshing_pipeline/generate_test_pointclouds.py
```

Optional parameters:

```bash
python3 coronary_meshing_pipeline/generate_test_pointclouds.py \
  --outdir data/test_pointclouds \
  --length-mm 50 \
  --sections 250 \
  --theta 72
```

## `.vtx` format used

This script writes `.vtx` as plain text with one point per line:

```text
x y z
```

Coordinates are in millimeters.

## Notes on branch integration and smoothing

- The main vessel is generated from a smooth parametric centerline plus smoothly varying radii.
- Branches are created with a smooth takeoff radius ramp near the ostium so branch surfaces can be blended into a main-vessel lumen surface during downstream meshing/boolean stages.
- This stage produces point clouds only (no watertight mesh yet).
