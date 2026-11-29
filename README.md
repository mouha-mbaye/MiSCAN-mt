# MiSCAN-mt

<img src="docs/figures/miscan-mt-logo.png" alt="MiSCAN-mt logo with a focused chromatogram, check mark and filter" width="320">

**Mitochondrial Sanger Callability Analysis and NUMT screening**

*NUMT- and callability-aware mitochondrial DNA analysis from Sanger sequencing data.*

**Version 1.0.0 | MIT License | Linux x86_64 | Apptainer**

## Overview

The analysis of mitochondrial DNA (mtDNA) from Sanger sequencing data requires more than identifying sequence differences relative to a reference genome. Nuclear mitochondrial DNA segments (NUMTs), variable sequence quality, incomplete coverage and the circular organization of the mitochondrial genome can affect variant detection and interpretation.

MiSCAN-mt is an open-source workflow designed to address these challenges through explicit alignment evidence, analytical eligibility assessment, read-level contribution rules and position-specific callability.

Rather than treating the absence of a reported variant as evidence of a reference allele, MiSCAN-mt distinguishes callable observations from positions for which the available data are insufficient. This distinction enables variant summaries to account for differences in usable coverage across samples and groups.

MiSCAN-mt also includes Frozen v3, a complementary chromatographic screening module that identifies candidate and high-confidence signals directly from AB1 chromatograms.

The current distribution supports the mitochondrial control region (D-loop) and the mitochondrially encoded cytochrome b gene (MT-CYB), using the revised Cambridge Reference Sequence (rCRS, NC_012920.1).

## Key features

- **Sanger chromatogram processing:** AB1 inventory, quality assessment, sequence extraction and modified Mott trimming.
- **NUMT-aware alignment assessment:** comparison of mitochondrial and nuclear alignment evidence to characterize observed read identity.
- **Circular genome handling:** alignment and coordinate projection for D-loop reads spanning the mitochondrial reference origin.
- **Analytical eligibility:** explicit subject–locus decisions and separate read-level contribution requirements.
- **Variant detection and callability:** reference-based variant identification, reconciliation of read observations and position-specific callable denominators.
- **Variant annotation:** mitochondrial feature annotation and exact variant lookups against supported reference snapshots.
- **Chromatographic screening:** automated extraction of trace metrics and application of the locked Frozen v3 candidate and high-confidence rules.
- **Traceable execution:** explicit configurations, reference checksums, intermediate evidence and containerized deployment.

## Workflow

MiSCAN-mt provides two complementary analytical routes starting from Sanger AB1 chromatograms and trace metadata.

### Variant analysis

The variant analysis workflow combines sequence quality assessment, mitochondrial and nuclear alignments, and analytical eligibility assessment. Individual reads contribute to variant calling only when both subject–locus eligibility and read-level evidence requirements are satisfied.

The resulting position-level observations support variant identification, callable denominators, validation and annotation.

### Chromatographic screening

The Frozen v3 workflow reads AB1 signal intensities, base-call locations and quality values. After trimming and mitochondrial alignment, it calculates chromatographic metrics and applies a locked configuration to identify candidate and high-confidence signals.

This route does not require nuclear alignment and does not automatically apply the NUMT or analytical eligibility filters used in variant analysis.

The two routes address distinct analytical questions. Chromatographic evaluability should not be confused with variant callability.

![MiSCAN-mt workflow showing the NUMT-aware variant analysis and the separate Frozen v3 screening route](docs/figures/workflow.svg)


## Installation

MiSCAN-mt is distributed for Linux x86_64 using Apptainer.

The container environment includes R, Python, minimap2 and the required analytical packages. The mitochondrial reference and configured target intervals are included in the software distribution.

Java and Nextflow are required only when using the optional prepared-input variant-calling wrapper.

The full nuclear reference and its index are required for generating new nuclear alignments, but are not needed for the bundled Quick Start or the Frozen v3 AB1 screening workflow.

See the [installation and reference preparation guide](docs/install.md) for environment setup, dependency versions, reference acquisition, storage requirements and checksum verification.

## Quick Start

The bundled example demonstrates variant calling and position-specific callability using a synthetic MT-CYB read and archived alignment evidence.

No AB1 files or nuclear genome index are required for this example.

From the MiSCAN-mt source directory, set `IMAGE` to the absolute path of your verified Apptainer image and run:

```bash
run=$(mktemp -d)

apptainer exec --cleanenv --no-mount home \
  --bind "$PWD:$PWD,$run:$run" \
  --pwd "$PWD" "$IMAGE" \
  bash examples/prealigned/run.sh "$run/variant-calling"
```

### Expected results

| Output | Expected value |
|---|---:|
| Eligible subject–locus units | 1 |
| Detected SNV | m.15664C>T |
| Subject–position rows | 1,141 |
| Reference states | 587 |
| Variant states | 1 |
| Non-callable states | 553 |

The example illustrates why the absence of a variant call does not necessarily establish a reference observation.

The Quick Start begins from prepared alignment and eligibility inputs. It is not an end-to-end AB1 processing example.

See the [example documentation](examples/prealigned/README.md) for input provenance and expected outputs.

![Archived Quick Start log and verified counts for m.15664C>T and 1,141 subject-position rows](docs/figures/quickstart-terminal.png)

Verified Quick Start execution using prepared synthetic MT-CYB inputs. The visualization was rendered from the archived execution log and confirmed output counts.


## Analyze your own data

### Variant analysis from AB1 files

Prepare a metadata table linking each chromatogram to its subject, group and target locus.

The analytical workflow includes:

1. AB1 inventory and quality assessment.
2. Sequence trimming.
3. Mitochondrial and nuclear alignment.
4. Alignment evidence assessment and analytical eligibility.
5. Variant calling and callability summaries.
6. Variant validation and annotation.

The upstream stages are executed through documented command-line interfaces. An optional Nextflow wrapper supports variant calling from prepared inputs.

Follow the [AB1 analysis guide](docs/analyze.md) for the required inputs, commands and output files.

### Chromatographic screening from AB1 files

Frozen v3 provides a dedicated command for screening chromatograms without preparing signal metrics manually.

From the software root, define `IMAGE` and `DATA` as the absolute paths to the Apptainer image and your user-data directory, respectively.

```bash
apptainer exec --cleanenv \
  --bind "$PWD:$PWD:ro,$DATA:$DATA" \
  --pwd "$PWD" "$IMAGE" \
  Rscript --vanilla bin/screen_frozen_v3_ab1.R \
  "$DATA/study_metadata.tsv" \
  "$DATA/screen-v3"
```

The command generates event-level metrics, screening decisions, trace summaries, diagnostic issues and execution provenance.

An advanced interface is also available for researchers working with prepared chromatographic metrics.

See the [Frozen v3 screening guide](docs/frozen-v3.md) for the input contract, coordinate conventions, signal metrics and interpretation of the two screening tiers.

## Scientific evaluation

MiSCAN-mt has been evaluated using complementary synthetic benchmarks, external chromatogram datasets and targeted software verification.

The evaluation framework includes:

- Recovery of qualified synthetic single-nucleotide variants.
- Position-specific callability assessment.
- Comparison of mitochondrial and nuclear alignment classifications against an operational reference.
- Assessment of the effect of alignment evidence on analytical eligibility.
- Ablation of nuclear alignment evidence and callable denominator handling.
- External chromatographic screening evaluations, including comparison with Tracy.

The public Frozen v3 AB1 interface was additionally verified end to end using four human mitochondrial chromatograms covering D-loop and MT-CYB in both sequencing orientations. Both D-loop chromatograms crossed the mitochondrial reference origin.

These checks establish technical functionality and concordance with historical processing within the evaluated inputs. They do not constitute independent biological validation of the public screening profile.

The synthetic benchmark datasets, archived analytical evidence, evaluation scripts and authorized result tables are organized in a separate scientific reproducibility package.

See the [scientific reproducibility guide](docs/reproducibility.md) for the available evidence and reproduction scope. The software’s [scientific companion](https://github.com/mouha-mbaye/MiSCAN-mt-reproducibility) is distributed separately. Its [version DOI](https://doi.org/10.5281/zenodo.24658596) identifies the distributed evidence. The [software version DOI](https://doi.org/10.5281/zenodo.24658594) identifies this release.

## Documentation

| Guide | Description |
|---|---|
| [Installation and references](docs/install.md) | Container setup, dependencies and reference resources |
| [Analyze your AB1 files](docs/analyze.md) | Input preparation and staged variant analysis |
| [Scientific methodology](docs/methodology.md) | Analytical principles, NUMT evidence, eligibility and callability |
| [Frozen v3 screening](docs/frozen-v3.md) | Chromatographic screening from AB1 files or prepared metrics |
| [Outputs and troubleshooting](docs/outputs.md) | Output interpretation, decision classes and diagnostic issues |
| [Scientific reproducibility](docs/reproducibility.md) | Benchmark resources and reproduction scope |
| [Prepared MT-CYB example](examples/prealigned/README.md) | Quick Start input provenance and expected results |
| [Third-party resources](THIRD_PARTY.md) | Resource attribution and applicable third-party terms |

## Scope and limitations

MiSCAN-mt is a research software workflow designed for the configured human mitochondrial D-loop and MT-CYB regions.

Alignment classifications describe observed evidence rather than independently established biological sequence origin. Analytical eligibility and individual read contribution are assessed separately.

Position-specific callable denominators describe the observations available for analysis and do not necessarily yield unbiased estimates of population variant frequencies.

Frozen v3 candidate and high-confidence signals are chromatographic screening results. They neither establish molecular heteroplasmy nor provide a direct estimate of its molecular fraction.

The current distribution has not been established as a whole-mitochondrial-genome or clinical diagnostic workflow.

## Citation

MiSCAN-mt is developed by Mouhamed Mbaye and Fatimata Mbaye.

Please refer to [CITATION.cff](CITATION.cff) for software citation metadata.

## License

MiSCAN-mt project code is distributed under the MIT License.

Copyright (c) 2026 Mouhamed Mbaye and Fatimata Mbaye.

See [LICENSE](LICENSE) for the license text and [THIRD_PARTY.md](THIRD_PARTY.md) for the attribution and applicable terms of third-party resources and dependencies.