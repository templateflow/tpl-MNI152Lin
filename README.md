# Linear ICBM Average Brain (ICBM152) Stereotaxic Registration Model

An average of the T1-weighted, T2-weighted and PD-weighted MRI scans of 152 young adults from the
International Consortium for Brain Mapping (ICBM), each registered linearly to the MNI305 average,
built at the Montreal Neurological Institute (MNI) within the ICBM project (Mazziotta et al., 1995,
2001a, 2001b). The MNI distributes it as the ICBM 152 linear model, adapted for its linear
registration package `mni_autoreg` (https://nist.mni.mcgill.ca/icbm-152lin/). It was the starting
point of the MNI's ICBM 2009 nonlinear templates (Fonov et al., 2011), and SPM's linear templates
were made from it. Besides the MNI's images, TemplateFlow holds 2 mm versions of them, head masks,
and six templates of SPM12 in the same space.

## Participants

152 healthy young adults (86 men, 66 women), aged 18 to 44 years (mean 25.0, SD 4.9), scanned on a
Philips 1.5 T Gyroscan at the MNI as part of the ICBM project (Mazziotta et al., 1995; Fonov et al.,
2011). The MNI's nonlinear ICBM152 templates were built from the scans of the same subjects.

- T1w: spoiled gradient echo, sagittal, 140 contiguous 1 mm slices, TR 18 ms, TE 10 ms,
  flip angle 30°.
- PDw and T2w: dual-contrast fast spin echo, axial, TR 3300 ms, TE 34 ms and 120 ms, 2 mm slices.

## Methods

Each subject's scan was registered linearly to the MNI305 average (Evans et al., 1993), and the
registered scans were averaged. The MNI's records of the averaging (the histories of its MINC
files) date it to 30 November 1998 and list the same 152 subjects for the T1w, T2w and PD
averages. Compared with MNI305, the average has better contrast and covers the top of the brain and
the bottom of the cerebellum better, because the scans covered more of the head. Because the
registration is linear, the anatomical differences that remain between brains blur the average
(Fonov et al., 2011).

The brain mask is MNI305's brain mask, made by Colin Holmes in 1995 and resampled to this grid by
the MNI in 1999 (nearest neighbour): one connected volume that includes non-brain tissue such as
the CSF of the ventricles. The MNI's head mask is also MNI305's, on MNI305's grid; TemplateFlow
does not hold it. TemplateFlow's head masks were made in 2016 for NiWorkflows from the T2w on the
0 to 10000 scale (below): voxels above 270, followed by a morphological opening
(`scripts/headmask.py`).

## Files

The 1 mm images (`res-1`) come from the MNI's NIfTI distribution (`mni_icbm152_lin_nifti.zip`),
and the 2 mm images (`res-2`) were made from them; TemplateFlow made its files of October 2018 from
NiWorkflows' package of 2016 (`mni_icbm152_linear.tar.gz`). They are in RAS orientation, with their
coordinates labelled as MNI152 space (NIfTI sform and qform codes 4). The 2 mm grid begins
1 mm before the 1 mm grid along each axis and ends with it, and its voxel centres fall halfway
between those of the 1 mm grid.

The T1w, T2w and PD averages are not on the MNI's scale: their values x are rescaled linearly to 0
to 10000, as 1e4 (x - min) / (max - min). Since December 2026, they are stored as int16 with a
scaling slope of each image's maximum over 32767 (`scl_slope` 10000 / 32767 at 1 mm, `scl_inter` 0;
`scripts/restore_anatomicals.py`), so that the 1 mm images read as that scale within 0.153 (half a
storage step). The 2 mm images interpolate the MNI's values at each 2 mm voxel centre with a cubic
B-spline (order 3, mirror boundary), on the same scale. The earlier copies held the values
truncated to whole numbers, and their 2 mm images were a trilinear resampling of the 1 mm values
(FreeSurfer's `mri_convert -vs 2 2 2`), which mixed zeros into the first slice of the grid along
each axis (the left, posterior and inferior faces).

The brain and head masks are stored as uint8. At 2 mm, each takes the value of the nearest 1 mm
voxel (FreeSurfer's `mri_convert -vs 2 2 2 -rt nearest`).

The `desc-SPM12` files are six of the seven templates of SPM12's former spatial normalisation
(`toolbox/OldNorm` of SPM12 r7771, https://github.com/spm/spm12/tree/r7771/toolbox/OldNorm; the
seventh is a transmission image), on SPM's 2 mm grid (`res-3`), whose voxel centres are those of
every other voxel of the 1 mm grid. SPM's documentation (`spm_templates.man`) describes them:

- T1w, T2w and PDw: this template's 1 mm averages, reduced to 2 mm and smoothed with an 8 mm FWHM
  Gaussian filter.
- epi: the average of the mean fMRI images of 13 subjects, acquired on a Siemens Vision at 2 T,
  smoothed with an 8 mm FWHM Gaussian.
- pet: the average of the oxygen-15 water PET images of 12 subjects, acquired on a Siemens ECAT HR+
  at the FIL, each registered to the subject's T1w and normalised with its transformation, smoothed
  with an 8 mm FWHM Gaussian.
- SPECT: the average of 90 normal Tc-99m HMPAO scans, provided by Leighton Barnden.

They hold SPM's stored values and scaling (uint8 with a slope; the SPECT int16), so that they read
as SPM's values: five are reoriented from SPM's LAS to RAS without interpolation, and the SPECT,
which SPM stores in RAS, is SPM's file. The T1w, T2w, PDw, epi and pet copies added in March 2022
had lost their values (every voxel 0, but for 6 voxels of the pet); they were replaced in December
2026.

| Files | Content |
|---|---|
| `res-1` `T1w`, `T2w`, `PD` | The averages at 1 mm (181 x 217 x 181 voxels), on the 0 to 10000 scale |
| `res-2` `T1w`, `T2w`, `PD` | The averages at 2 mm (91 x 109 x 91 voxels), on the same scale |
| `res-{1,2}` `desc-brain_mask` | The MNI's brain mask |
| `res-{1,2}` `desc-head_mask` | TemplateFlow's head mask |
| `res-3` `desc-SPM12` `T1w`, `T2w`, `PDw`, `epi`, `pet`, `SPECT` | SPM12's templates, on SPM's 2 mm grid (91 x 109 x 91 voxels) |

## License

The template is distributed under the MNI's copyright notice (`LicenseRef-HPND-MNI`, in
`LICENSE`). The six SPM12 templates come with SPM12, which is distributed under the GNU General
Public License, version 2 or (at your option) any later version (`GPL-2.0-or-later`,
`tf::docs/licenses/GPL-2.0-or-later.txt`); their JSON sidecars declare it. This is a software
license: whoever passes these files on, changed or not, must pass them on under the same license,
with its text.

## References

- Evans AC, Collins DL, Mills SR, Brown ED, Kelly RL, Peters TM (1993). 3D statistical
  neuroanatomical models from 305 MRI volumes. In: IEEE Conference Record, Nuclear Science
  Symposium and Medical Imaging Conference, pp 1813-1817. https://doi.org/10.1109/NSSMIC.1993.373602
- Fonov V, Evans AC, Botteron K, Almli CR, McKinstry RC, Collins DL (2011). Unbiased average
  age-appropriate atlases for pediatric studies. NeuroImage 54(1):313-327.
  https://doi.org/10.1016/j.neuroimage.2010.07.033
- Mazziotta JC, Toga AW, Evans A, Fox P, Lancaster J (1995). A probabilistic atlas of the human
  brain: theory and rationale for its development. NeuroImage 2(2):89-101.
  https://doi.org/10.1006/nimg.1995.1012
- Mazziotta J, Toga A, Evans A, Fox P, Lancaster J, Zilles K, Woods R, Paus T, Simpson G, Pike B,
  Holmes C, Collins L, Thompson P, MacDonald D, Iacoboni M, Schormann T, Amunts K,
  Palomero-Gallagher N, Geyer S, Parsons L, Narr K, Kabani N, Le Goualher G, Boomsma D, Cannon T,
  Kawashima R, Mazoyer B (2001a). A probabilistic atlas and reference system for the human brain:
  International Consortium for Brain Mapping (ICBM). Philos Trans R Soc Lond B Biol Sci
  356(1412):1293-1322. https://doi.org/10.1098/rstb.2001.0915
- Mazziotta J, Toga A, Evans A, Fox P, Lancaster J, Zilles K, Woods R, Paus T, Simpson G, Pike B,
  Holmes C, Collins L, Thompson P, MacDonald D, Iacoboni M, Schormann T, Amunts K,
  Palomero-Gallagher N, Geyer S, Parsons L, Narr K, Kabani N, Le Goualher G, Feidler J, Smith K,
  Boomsma D, Hulshoff Pol H, Cannon T, Kawashima R, Mazoyer B (2001b). A four-dimensional
  probabilistic atlas of the human brain. J Am Med Inform Assoc 8(5):401-430.
  https://doi.org/10.1136/jamia.2001.0080401
