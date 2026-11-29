# Third-party resources and notices

MiSCAN-mt is distributed under the [MIT license](LICENSE) for the project-owned software and documentation covered by that license.

Third-party reference resources, annotation datasets, software dependencies and container components retain their respective licenses, attribution requirements and usage conditions.

The project license does not supersede these terms.

## 1. Reference genome resources

### 1.1. Mitochondrial reference sequence

MiSCAN-mt uses the revised Cambridge Reference Sequence (rCRS), distributed through NCBI RefSeq under accession `NC_012920.1`.

The software includes the mitochondrial reference FASTA and project-prepared target coordinates and feature information derived from the corresponding reference record.

Reference identity and file integrity are documented through the associated accession and checksum records.

Resources:

- [NCBI RefSeq record — NC_012920.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1)
- [NCBI policies and guidelines](https://www.ncbi.nlm.nih.gov/home/about/policies/)

### 1.2. Nuclear reference assembly

The nuclear alignment workflow uses GRCh38.p14, NCBI RefSeq assembly accession `GCF_000001405.40`.

The reference preparation procedure retains the nuclear Primary Assembly and excludes the mitochondrial chromosome.

The full nuclear assembly and its minimap2 index are not distributed in the MiSCAN-mt source repository.

The repository provides acquisition and preparation scripts, reference metadata and checksum information.

Resources:

- [NCBI GRCh38.p14 assembly](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/)
- [NCBI policies and guidelines](https://www.ncbi.nlm.nih.gov/home/about/policies/)

## 2. External annotation resources

MiSCAN-mt supports reference-based structural annotation and selected exact variant lookups.

The availability and provenance of external annotation resources are recorded in the [annotation manifest](assets/external_annotations/manifest.tsv).

| Resource | Distributed content | Attribution and usage |
|---|---|---|
| dbSNP | Compact mitochondrial SNV snapshot derived from Build 157 | Attribute NCBI dbSNP and underlying contributors as appropriate. |
| ClinVar | Compact mitochondrial SNV snapshot derived from release 20260804 | Follow the applicable NCBI ClinVar data usage policies and attribution requirements. |
| MITOMAP | Project-prepared schema header only; no imported annotation snapshot | Separate acquisition and use remain subject to MITOMAP terms. |
| gnomAD | Resource provenance only; no imported mitochondrial snapshot | Separate acquisition and use remain subject to gnomAD terms. |

The compact dbSNP and ClinVar snapshots are derived resources rather than complete copies of the original databases.

The annotation manifest identifies the corresponding source locations, versions, retrieval information and available checksums.

Database-specific annotation fields should be interpreted according to their originating resources.

Resources:

- [NCBI dbSNP](https://www.ncbi.nlm.nih.gov/snp/)
- [NCBI ClinVar data maintenance and use](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/)
- [MITOMAP](https://www.mitomap.org/MITOMAP)
- [gnomAD](https://gnomad.broadinstitute.org/)

## 3. Principal software dependencies

MiSCAN-mt relies on established open-source scientific software.

The following table summarizes selected principal dependencies and the corresponding licenses identified in the reviewed upstream or installed package metadata.

| Software or package | License |
|---|---|
| minimap2 | MIT |
| sangerseqR | GPL-2 |
| Biostrings | Artistic-2.0 |
| dplyr | MIT |
| readr | MIT |
| tidyr | MIT |
| ggplot2 | MIT |
| jsonlite | MIT |

The MIT-licensed dependencies retain their own copyright and license notices.

Other components, including R, Python, yaml, system libraries and transitive package dependencies, retain their respective upstream terms.

The applicable license information should be obtained from the corresponding installed package metadata and accompanying license files.

Principal upstream resources:

- [minimap2](https://github.com/lh3/minimap2)
- [R Project](https://www.r-project.org/)
- [Python](https://www.python.org/)
- [CRAN](https://cran.r-project.org/)
- [Bioconductor](https://bioconductor.org/)

The verified runtime versions and installation requirements are described in the [installation guide](docs/install.md).

This dependency summary is not an exhaustive inventory of every component installed in a particular execution environment.

## 4. Container environment

The MiSCAN-mt Apptainer recipe uses upstream container, operating-system and scientific software resources.

The resulting execution environment includes components originating from Rocker, Linux distribution repositories, R, CRAN, Bioconductor and other upstream providers.

Each component retains its applicable license and redistribution requirements.

The MiSCAN-mt source repository includes the container build recipe.

The redistribution of a built SIF image must be assessed separately from distribution of the MiSCAN-mt source code.

When redistributing a built image, preserve the applicable third-party notices and satisfy the corresponding license obligations, including any applicable source-code availability requirements.

Relevant information may be obtained from:

- Installed package metadata.
- Package-specific license files.
- System package copyright documentation.
- Upstream source repositories.
- Container build and dependency provenance records.

Resources:

- [Rocker Project](https://rocker-project.org/)
- [Apptainer](https://apptainer.org/)

## 5. Scientific evaluation resources

The separate MiSCAN-mt scientific reproducibility companion contains project-generated synthetic resources, archived analytical evidence and authorized aggregate results from external evaluations.

External resources used in the methodological evaluations remain subject to the terms of their original providers.

The software MIT license does not automatically apply to external chromatograms, third-party scientific datasets, reference resources or every component of the scientific companion.

Consult the companion's resource-specific attribution and availability information for the corresponding evaluation materials.

Individual chromatograms and restricted research records from internal human datasets are not included in the public software distribution.

See the [scientific reproducibility guide](docs/reproducibility.md).

## 6. Attribution and citation

Researchers using MiSCAN-mt should cite the software and, where applicable, the reference resources, annotation databases, external datasets and third-party analytical methods relevant to their work.

Software citation information is provided in [CITATION.cff](CITATION.cff).

The appropriate citations for externally obtained scientific resources should follow the recommendations of their original providers.