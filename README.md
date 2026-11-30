# QuasparHealthLab Virtual Cell

Explore how two cholesterol-related genes responded when researchers exposed primary human liver cells to activated simvastatin. Open **[index.html](index.html)** in a browser after downloading the repository. The interactive viewer runs offline. It needs no account, model API or GPU.

Select either published concentration and compare RNA differences for HMGCR and LDLR. Each dot pairs a treated sample with the same donor's untreated control. Open the study details to inspect the original sample records. The adjacent illustration shows where the encoded proteins usually function. The experiment measured bulk RNA at 24 hours. Cell movement, protein activity and clinical response would each need their own supporting observations. [GEO GSE191092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191092)

## Evidence and scope

The statin study includes 11 samples across four donors. Four donors have a control and a 500 nM measurement. Three have a control and a 2,000 nM measurement. Values are differences in the authors' variance-stabilized expression units. A positive HMGCR RNA difference can coexist with inhibition of its encoded enzyme. The study uses nominal extracellular concentrations. The fetcher reads each donor's treated and control sample IDs by column name. Only those anonymous sample accessions and two selected readouts appear in the viewer.

The accompanying inventory covers a separate human hepatocyte study, E-MTAB-798. It contains 2,004 assays, including 572 controls and 1,432 treated assays, across 119 noncontrol compound labels and three sampling times (2, 8 and 24 hours). Multiple assays can belong to one drug. [ArrayExpress study](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-798) · [Metadata table](https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/798/E-MTAB-798/Files/E-MTAB-798.sdrf.txt)

## Attribution and reuse

The MIT license covers this repository's software and original cell illustration. Source datasets keep their own terms. GSE191092 was deposited by the Medina lab. GEO places no additional restrictions on public data and notes that submitters may retain rights. The viewer links the source for each paired observation. [GEO policy](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)

Open TG-GATEs attribution requested by its archive is “Toxicogenomics Project and Toxicogenomics Informatics Project under CC Attribution-Share Alike 2.1 Japan”. Its archive specifies share-alike for redistributed derivative data. The inventory fetches the sample table from its source. [Open TG-GATEs terms](https://dbarchive.biosciencedbc.jp/en/open-tggates/lic.html)
