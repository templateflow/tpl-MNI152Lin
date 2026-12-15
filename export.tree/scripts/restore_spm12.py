"""Restore a desc-SPM12 image from SPM12's own file.

Usage: python restore_spm12.py UPSTREAM.nii CURRENT.nii.gz OUT.nii.gz

UPSTREAM is one of SPM12's toolbox/OldNorm templates (T1.nii, T2.nii, PD.nii, EPI.nii,
PET.nii), as distributed at https://github.com/spm/spm12/tree/r7771/toolbox/OldNorm.
SPM stores them as uint8 integers with a scl_slope, in LAS orientation. The 2022 intake
wrote the scaled values (0 to 0.87) as uint8, which truncated them to 0.

OUT gets SPM's stored integers, reoriented to the voxel axes of CURRENT by flipping x
(no interpolation), and SPM's scl_slope and scl_inter, so that its scaled values equal
SPM's. Every other header field is CURRENT's (uint8, RAS affine, qform and sform codes,
units, descrip). The gzip stream has no file name and mtime 0, so OUT is reproducible.
"""

import gzip
import io
import struct
import sys
from pathlib import Path

import nibabel as nb
import numpy as np
from nibabel.orientations import apply_orientation, inv_ornt_aff, io_orientation, ornt_transform


def main(upstream, current, out):
    up = nb.load(upstream)
    cur = nb.load(current)
    with open(upstream, 'rb') as f:
        up_hdr = nb.Nifti1Header.from_fileobj(f, check=False)

    xform = ornt_transform(io_orientation(up.affine), io_orientation(cur.affine))
    if not np.allclose(up.affine @ inv_ornt_aff(xform, up.shape), cur.affine, atol=1e-5):
        sys.exit(f'{upstream} and {current} are not on the same grid')
    stored = apply_orientation(np.asanyarray(up.dataobj.get_unscaled()), xform)
    stored = np.ascontiguousarray(stored).astype(cur.header.get_data_dtype().newbyteorder('='))

    img = nb.Nifti1Image(stored, cur.affine, cur.header.copy())
    img.header.set_qform(cur.affine, int(cur.header['qform_code']))
    img.header.set_sform(cur.affine, int(cur.header['sform_code']))
    buffer = io.BytesIO()
    img.to_file_map(img.make_file_map({'image': buffer, 'header': buffer}))
    data = bytearray(buffer.getvalue())
    # scl_slope and scl_inter sit at bytes 112 and 116 of a NIfTI-1 header
    struct.pack_into('<f', data, 112, float(np.float32(up_hdr['scl_slope'])))
    struct.pack_into('<f', data, 116, float(np.float32(up_hdr['scl_inter'])))
    with (
        open(out, 'wb') as fobj,
        gzip.GzipFile(filename='', mode='wb', fileobj=fobj, mtime=0) as gz,
    ):
        gz.write(bytes(data))

    written = nb.load(out)
    up_scaled = apply_orientation(np.asanyarray(up.dataobj).astype('float64'), xform)
    if not np.allclose(np.asanyarray(written.dataobj), up_scaled, rtol=0, atol=1e-7):
        sys.exit(f'{out}: scaled values differ from {upstream}')
    print(f'{Path(out).name}: {np.unique(stored).size} stored values, slope {up_hdr["scl_slope"]}')


if __name__ == '__main__':
    main(*sys.argv[1:4])
