"""Write the T1w, T2w and PD averages of tpl-MNI152Lin (res-01, res-02) from the MNI's files.

The MNI distributes the linear ICBM 152 averages at 1 mm only, as float32 NIfTI files in
mni_icbm152_lin_nifti.zip (https://packages.bic.mni.mcgill.ca/mni-models/icbm152/, the
version of March 2018). TemplateFlow's files of 2018 held these images on a 0 to 10000
scale, 1e4 * (x - min) / (max - min) (scripts/normalize.py), truncated to whole numbers
(scripts/sanitize.py), and their 2 mm versions were a trilinear resampling of the scaled
images (FreeSurfer's mri_convert -vs 2 2 2), truncated the same way.

This script keeps that scale without the truncation. For res-01 it computes
y = 1e4 * (x - min) / (max - min), with min and max of the MNI's image x, and stores
round(y / slope) as int16 with scl_slope = max(y) / 32767 (that is, 10000 / 32767) and
scl_inter 0: the file reads as y within half a step (0.15). For res-02 it interpolates x at
each 2 mm voxel centre (centres fall halfway between those of the 1 mm grid) with a cubic
B-spline (scipy, order 3, 'mirror' boundary), maps the result with the same min and max,
sets values below 0 to 0 (the spline can undershoot next to sharp edges) and stores it the
same way, with scl_slope = max / 32767 of the res-02 image (the spline can also overshoot
10000).

Grid and affine follow the MNI's files (res-02: the same field of view with 2 mm voxels),
with sform and qform codes 4 (MNI152) and millimetre units. The script stops if the MNI's
grid is not the grid of the template's res-01 files, if the template's res-02 grid is not
the one it builds, or if a value does not fit int16 with its slope. The brain and head masks
are not changed.

Usage: python restore_anatomicals.py MNI_DIR TEMPLATE_DIR
MNI_DIR holds icbm_avg_152_{t1,t2,pd}_tal_lin.nii from the zip above.
"""

import sys
from pathlib import Path

import nibabel as nb
import numpy as np
from nibabel.processing import resample_from_to

# res-02 voxel (i, j, k) is at 1 mm voxel (2i - 0.5, 2j - 0.5, 2k - 0.5)
HALF = np.array([[2.0, 0, 0, -0.5], [0, 2.0, 0, -0.5], [0, 0, 2.0, -0.5], [0, 0, 0, 1.0]])
I16 = np.iinfo(np.int16)
TPL = 'tpl-MNI152Lin'


def save(y, affine, descrip, out):
    # the header keeps scl_slope as float32: round with that value
    slope = float(np.float32(y[y > 0].max() / I16.max))
    stored = np.round(y / slope)
    if stored.min() < I16.min or stored.max() > I16.max:
        raise SystemExit(f'{out.name}: values outside what int16 holds with this slope')
    hdr = nb.Nifti1Header()
    hdr.set_data_dtype(np.int16)
    nii = nb.Nifti1Image(stored.astype(np.int16), affine, hdr)
    nii.header.set_slope_inter(slope, 0.0)
    nii.header.set_sform(affine, 4)
    nii.header.set_qform(affine, 4)
    nii.header.set_xyzt_units(xyz='mm')
    nii.header['descrip'] = descrip.encode()[:80]
    out.unlink(missing_ok=True)
    nii.to_filename(out)
    print(out.name, f'slope {slope:.10g}', f'max {stored.max() * slope:.4f}')


mni_dir, tpl_dir = Path(sys.argv[1]), Path(sys.argv[2])
for mod, suffix in (('t1', 'T1w'), ('t2', 'T2w'), ('pd', 'PD')):
    src = mni_dir / f'icbm_avg_152_{mod}_tal_lin.nii'
    im = nb.as_closest_canonical(nb.load(src))
    x = im.get_fdata(dtype=np.float64)
    lo, hi = x.min(), x.max()

    out1 = tpl_dir / f'{TPL}_res-01_{suffix}.nii.gz'
    ref1 = nb.load(out1)
    if ref1.shape != x.shape or not np.allclose(ref1.affine, im.affine):
        raise SystemExit(f'{src.name}: not on the grid of {out1.name}')
    save(1e4 * (x - lo) / (hi - lo), im.affine, f'1e4*(x-min)/(max-min) of {src.name}', out1)

    shape2 = tuple((n + 1) // 2 for n in x.shape)
    affine2 = im.affine @ HALF
    out2 = tpl_dir / f'{TPL}_res-02_{suffix}.nii.gz'
    ref2 = nb.load(out2)
    if ref2.shape != shape2 or not np.allclose(ref2.affine, affine2):
        raise SystemExit(f'{out2.name}: not the 2 mm grid this script builds')
    z = resample_from_to(nb.Nifti1Image(x, im.affine), (shape2, affine2), order=3, mode='mirror')
    y2 = np.clip(1e4 * (z.get_fdata() - lo) / (hi - lo), 0, None)
    save(y2, affine2, f'B-spline at 2 mm; 1e4*(x-min)/(max-min) of {src.name}', out2)
