# QuasparHealthLab Virtual Cell

Explore how two cholesterol-related genes responded when researchers exposed primary human liver cells to activated simvastatin. Open **[index.html](index.html)** in a browser after downloading the repository. The interactive viewer runs offline. It needs no account, model API or GPU.

Select either published concentration and compare RNA differences for HMGCR and LDLR. Each dot pairs a treated sample with the same donor's untreated control. Open the study details to inspect the original sample records. The adjacent illustration shows where the encoded proteins usually function. The experiment measured bulk RNA at 24 hours. Cell movement, protein activity and clinical response would each need their own supporting observations. [GEO GSE191092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191092)

## Evidence and scope

The statin study includes 11 samples across four donors. Four donors have a control and a 500 nM measurement. Three have a control and a 2,000 nM measurement. Values are differences in the authors' variance-stabilized expression units. A positive HMGCR RNA difference can coexist with inhibition of its encoded enzyme. The study uses nominal extracellular concentrations. The fetcher reads each donor's treated and control sample IDs by column name. Only those anonymous sample accessions and two selected readouts appear in the viewer.

The accompanying inventory covers a separate human hepatocyte study, E-MTAB-798. It contains 2,004 assays, including 572 controls and 1,432 treated assays, across 119 noncontrol compound labels and three sampling times (2, 8 and 24 hours). Multiple assays can belong to one drug. [ArrayExpress study](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-798) · [Metadata table](https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/798/E-MTAB-798/Files/E-MTAB-798.sdrf.txt)

## PRISM secondary screen

GSE191092 stays a separate bulk RNA assay. The loader adds Broad's PRISM Repurposing 19Q4 secondary screen, Figshare [9393293 version 4](https://doi.org/10.6084/m9.figshare.9393293.v4), as its own viability assay. It fetches the secondary-screen README, cell-line metadata, replicate-collapsed treatment metadata, and replicate-collapsed log-fold-change matrix, and checks each file against the MD5 checksum Figshare publishes for that version. Raw files and the Parquet warehouse stay in `.data-cache/` and are not part of this repository.

```bash
pip install -r requirements.txt
python src/prism_loader.py load
python src/prism_loader.py query tamoxifen MCF7
python src/prism_loader.py query tamoxifen A549
```

Matrix columns join to treatment `column_name`. Matrix rows join to cell-line `row_name`. The query returns the published dose text, in the README's `uM` unit, and the published log-fold-change text. `NA` and blank matrix entries stay null. The secondary-screen README does not document exposure duration. `MCF7` and `A549` resolve to the CCLE names `MCF7_BREAST` and `A549_LUNG`. Screen `MTS010` is the publisher's recommended technical redo when both screens exist; the loader keeps every screen. In this release, tamoxifen is screen `HTS002` and has eight concentrations in both cell lines.

The dataset is CC BY 4.0. Cite DepMap, Broad; Corsello, Steven; Kocak, Mustafa; Golub, Todd (2019). PRISM Repurposing 19Q4 Dataset. figshare. Dataset. https://doi.org/10.6084/m9.figshare.9393293.v4. The MIT license does not cover it.

## Attribution and reuse

The MIT license covers this repository's software and original cell illustration. Source datasets keep their own terms. GSE191092 was deposited by the Medina lab. GEO places no additional restrictions on public data and notes that submitters may retain rights. The viewer links the source for each paired observation. [GEO policy](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)

Open TG-GATEs attribution requested by its archive is “Toxicogenomics Project and Toxicogenomics Informatics Project under CC Attribution-Share Alike 2.1 Japan”. Its archive specifies share-alike for redistributed derivative data. The inventory fetches the sample table from its source. [Open TG-GATEs terms](https://dbarchive.biosciencedbc.jp/en/open-tggates/lic.html)
