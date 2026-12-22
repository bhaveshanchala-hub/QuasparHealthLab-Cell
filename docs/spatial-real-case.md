# A real case with recorded biopsy sites: what was found, and what is still needed

The example shipped with Helios Studio is invented. This note records the attempt to replace it with
one independently checked public case, why that was not done, and exactly what a data custodian would
need to supply for it to be done properly.

**Outcome: no real case was opened, downloaded or displayed. The example stays synthetic.**

## 1. The collection that was investigated

*Prostate MRI and Ultrasound With Pathology and Coordinates of Tracked Biopsy
(Prostate-MRI-US-Biopsy)*, The Cancer Imaging Archive, DOI `10.7937/TCIA.2020.A61IOC1A`.

### How it was investigated, and the limit of that

The archive's own pages, the DOI resolver and the archive's programming interface are not reachable
from the machine this work was done on: every request was refused by its network rules. Nothing was
downloaded. What follows was read from **search-engine summaries of the archive's pages**, not from the
pages themselves, and every line of it has to be confirmed on the live collection page before anyone
relies on it.

| Question | What the summaries say | Status |
|---|---|---|
| Citation | Natarajan S, Priester A, Margolis D, Huang J, Marks L (2020). *Prostate MRI and Ultrasound With Pathology and Coordinates of Tracked Biopsy (Prostate-MRI-US-Biopsy)*, version 2. The Cancer Imaging Archive. `10.7937/TCIA.2020.A61IOC1A`. The archive also asks for its own 2013 repository paper to be cited | not confirmed on the primary page |
| Size | 1,151 participants | not confirmed |
| Access | public download: DICOM images, a target spreadsheet, a biopsy spreadsheet, a ZIP of STL surfaces, a ZIP of biopsy overlays | not confirmed; whether a single participant can be fetched without the whole collection was not established |
| Licence | the archive's data-access table lists **CC BY 4.0** for the images, target data, biopsy data, STL files and overlays, under the archive's Data Usage Policy. A second summary quoted CC BY **3.0** from an archive page that did not name this collection | **unresolved**: two different licence versions appeared. Read the collection page |
| Recorded sites | one row per biopsy core; coordinates relative to the ultrasound volume and, where available, to the MRI volume; present for about 70% of the collection; the value `-1000` is a placeholder for a missing coordinate | not confirmed |
| Geometry of a core | a tracked needle path, drawn in the overlays as a line | not confirmed; whether both endpoints are tabulated was not established |
| Contours | STL surfaces of anatomic regions in the ultrasound or MRI frame; each file name carries the participant number and the series instance UID of the images it belongs to | not confirmed |
| Stated registration limit | regions of interest carried to ultrasound are subject to misregistration, with an average accuracy of 3–4 mm | not confirmed |

The clinical programme the collection comes from is described in the peer-reviewed literature.
According to PubMed, magnetic-resonance lesions in that programme were outlined by a uroradiologist and
graded for suspicion, and a tracking device fused the stored MRI with live ultrasound to guide and
record targeted and systematic cores (Sonn et al., *J Urol* 2013,
[doi:10.1016/j.juro.2012.08.095](https://doi.org/10.1016/j.juro.2012.08.095); Sonn et al., *Eur Urol*
2014, [doi:10.1016/j.eururo.2013.03.025](https://doi.org/10.1016/j.eururo.2013.03.025)); the same
system was used to return to recorded sites at a later biopsy (Sonn et al., *Urol Oncol* 2014,
[doi:10.1016/j.urolonc.2014.04.003](https://doi.org/10.1016/j.urolonc.2014.04.003)). Those papers
describe the method. They do not establish what any file in the public collection contains, and they
are not cited here for that.

Summaries read: the archive's collection page
(<https://www.cancerimagingarchive.net/collection/prostate-mri-us-biopsy/>), its wiki page
(<https://wiki.cancerimagingarchive.net/pages/viewpage.action?pageId=68550661>), and the Imaging Data
Commons listing (<https://portal.imaging.datacommons.cancer.gov/collections/prostate_mri_us_biopsy>).

## 2. Why Helios cannot show such a case today, even with the files in hand

These are software facts, checked against this repository, and they hold whatever the licence says.

1. **Helios reads NIfTI-1 volumes and a binary voxel segmentation.** It does not read DICOM series or
   STL surfaces. Turning a surface into voxels is a transformation someone has to choose, perform and
   review; Helios does not do it, and a mask made that way would be a derived object, not the
   collection's record.
2. **Helios has one position per specimen.** A tracked core is a line between two recorded points.
   There is no line-segment geometry in the position table, the engine or the view. Helios will not
   reduce a core to its midpoint, its tip or any other guessed point, and it has no way to draw the
   segment. A table with no `x`, `y`, `z` columns places nothing.
3. **Helios labels the outlined object "the lesion" and "reviewed segmentation".** The contour in this
   collection is a radiologist's region of interest on MRI. It is not a pathologically established
   tumour margin and must not be shown under a label that suggests one. The view has no way to carry
   the label "radiologist's region of interest" today.
4. **Two frames, one of them registered.** A core recorded in the ultrasound frame and a contour drawn
   on MRI are in the same frame only through the device's registration, which the collection itself
   is reported to bound at 3–4 mm on average. Helios requires one stated frame and refuses a position
   from another; it has no way to show a registration error around a site.
5. **The evidence table is for vaccine-candidate assays.** A biopsy core's histology is a different
   kind of record. Nothing in this collection is a vaccine assay and none may be invented for it. A
   real case from it would be an imaging-and-sites case with no evidence table, kept apart from the
   demonstration evidence.
6. **No independent viewer was available.** 3D Slicer is not installed on the machine this was done on
   and could not be fitted on it. The independent overlay comparison the work calls for was therefore
   not possible here under any circumstances.

Any one of 1, 2 or 6 is enough to stop. A real overlay produced by working around them would be
unverified, and showing it would be exactly the mistake this view exists to prevent.

## 3. What a data custodian would need to supply

One participant, one session. Not the collection.

**Permission and provenance**

- [ ] The licence as stated on the live collection page on the day of download, with the date, and the
      archive's Data Usage Policy version. Resolve the 3.0 / 4.0 discrepancy above.
- [ ] Confirmation that redistribution of a derived picture (a screenshot showing one participant's
      contour and core positions) is permitted under that licence, and the attribution text to show.
- [ ] The required citation text, copied from the page.
- [ ] Confirmation that the records are de-identified as released, and that nothing added during
      conversion reintroduces an identifier (file names, private DICOM tags, dates).
- [ ] The collection version and the download date, and a checksum of every file used.

**Identifiers, so nothing unmatched is combined**

- [ ] Participant number as released.
- [ ] The MRI Study Instance UID and the Series Instance UID of the one series the contour was drawn on.
- [ ] The ultrasound Study and Series Instance UIDs of the biopsy session.
- [ ] The STL file names used, each showing the participant number and the Series Instance UID it
      belongs to, matched by eye against the two lines above.
- [ ] The biopsy spreadsheet rows for that participant and that session only, with the row numbers.

**Geometry**

- [ ] The image frame of every coordinate: which series it is relative to, patient coordinate system
      (LPS for DICOM), and unit. Stated by the collection's documentation, not inferred from the numbers.
- [ ] The affine of each image series: Image Position (Patient), Image Orientation (Patient), Pixel
      Spacing, slice spacing, and how they were assembled into a volume.
- [ ] The contour's definition in the documentation's own words: whose contour, of what, drawn on
      which sequence. If it is a radiologist's region of interest it keeps that name everywhere.
- [ ] Laterality as recorded, and a check that the converted volume is not mirrored.
- [ ] For each core: **both** recorded endpoints, the frame they are in, and whether an MRI-frame
      position was recorded or only an ultrasound-frame one.
- [ ] Every coordinate equal to the missing-value placeholder (`-1000`) identified and left blank.
      A core with a placeholder in either endpoint has no position.
- [ ] The transform accepted between ultrasound and MRI, if one is used: where it came from, and the
      registration accuracy the collection states for it.

**Independent check, before anything is called verified**

- [ ] The source DICOM, the STL contour and the core segments loaded in 3D Slicer by someone who did
      not do the conversion, and a screenshot of that overlay in each of the three planes.
- [ ] The same case opened in Helios, and the two compared: contour extent in millimetres on each axis,
      and every core endpoint within a stated tolerance.
- [ ] Every discrepancy explained in writing, or the case is not shown.
- [ ] A named reviewer and a date.

## 4. What Helios would need before it could open that case

In this order; none of it has been built.

1. A **recorded line segment** as its own geometry type: two endpoints kept as written, drawn as a
   segment, labelled as an observed needle path, with its source row. Never derived from a point and
   never reduced to one.
2. A **label carried from the files** for what the contour is, so that "radiologist's region of
   interest" replaces "lesion" wherever the outline is named, including exported pictures.
3. An **image-only case**: imaging and sites, no evidence table, with the evidence panels absent rather
   than empty, and no route by which demonstration evidence could be attached to it.
4. A **stated registration error** shown at a site whose position reached the displayed frame through
   a registration.
5. A reviewed, documented conversion from DICOM series and surfaces to the files Helios reads, done
   outside Helios, with its own checks.

Until then a real case can honestly be shown only as a segmentation with no markers at all, and only
if items 2 and 5 are done and the independent check in section 3 has passed.

## 5. Scope

Retrospective research visualisation. A site here is where a specimen was collected. Nothing in
Helios, in this note or in the collection as investigated describes an intervention, a route, a dose,
an injection target or a treatment plan, and nothing simulates the effect of a vaccine.
