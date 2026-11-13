MerscopeFlow - example files for "Upload MERSCOPE files"
====================================================
GEO GSE307719: mouse brain measured with Vizgen MERSCOPE, control
(Brain_control, 150,779 cells) and 4T1Br4 brain metastasis at day 17
(Brain_4T1Br4_Day17, 161,235 cells).

On Data Upload choose "Upload MERSCOPE files"; "One ZIP per sample" is already
selected.
  1. Sample ZIP files   select all the ZIP files below (Ctrl+click)
  2. Sample manifest    sample_manifest.csv (fills in condition, donor, species
                        and accession; rows are matched to the ZIPs by sample name)
  3. Check the "Uploaded samples" grid and click Load dataset.

The built-in examples on Data Upload ("Built-in control vs treatment" and
"Built-in image-complete spatial ROI") load these same files from the app's
dist folder (the ROI from single_sample/), so they give the same dataset as
this upload.

Each ZIP holds one sample and is named after it (the file name is the sample
name). Inside are that sample's count table and cell metadata, plus an
image and its micron-to-pixel transform. GSE307719 has no microscopy mosaic,
boundaries or transcripts; the images are drawn from each cell's DAPI intensity
and outline in the cell metadata (4 um per pixel), so they line up with the
cells.
The files are recognized by their names.
Decimal values in the cell metadata are rounded to 4 places (0.0001 um),
which keeps each ZIP under GitHub's 25 MiB browser-upload limit.

Files
  Brain_control.zip         Brain_control.csv.gz (cell_by_gene),
                            Brain_control_cell_metadata.csv.gz,
                            Brain_control_DAPI_intensity.jpg,
                            Brain_control_micron_to_pixel_transform.csv
  Brain_4T1Br4_Day17.zip    the same files for Brain_4T1Br4_Day17
  sample_manifest.csv       Brain_control = Control, Brain_4T1Br4_Day17 = Treatment
                            (GSM9229872 / GSM9229873)
  single_sample/            a separate, smaller dataset to load on its own
    ROI.zip                 one region of 928 cells (Zenodo 21358431) with the
                            DAPI mosaic, its transform, detected transcripts
                            and the cell polygons (cell_boundaries_z2.csv.gz)
    sample_manifest.csv     ROI
