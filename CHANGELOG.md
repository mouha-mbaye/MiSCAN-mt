# Changelog

This file documents notable changes in MiSCAN-mt.

## 1.0.1

### Documentation

- Clarified terminology describing scientific reproducibility and the original companion snapshot.
- Updated references to the corresponding scientific companion release.
- Updated release and citation metadata.

### Analytical scope

- Analytical algorithms, configurations, reference resources and scientific results are unchanged.

## 1.0.0

First stable public release of MiSCAN-mt.

### Analytical functionality

- NUMT-aware mitochondrial sequence analysis from Sanger AB1 chromatograms.
- Support for the configured human D-loop and MT-CYB loci using the revised Cambridge Reference Sequence (rCRS).
- Circular mitochondrial alignment and canonical coordinate projection for origin-spanning D-loop reads.
- Read-level Identity/NUMT classification and separate subject–locus analytical eligibility decisions.
- Individual mitochondrial read contribution requirements and analytical protection against eligible units without qualifying contributors.
- Reference-relative variant calling, position-specific callability and callable-denominator variant frequency summaries.
- Computational variant validation and stability assessment.
- Reference-based structural annotation and supported external annotation snapshot lookups.
- Frozen v3 chromatographic screening from AB1 files and prepared event metrics using the locked V2_154 configuration.

### Software distribution

- Independent source distribution with documented R, Python and shell interfaces.
- Apptainer build recipe and documented reference acquisition procedures.
- Optional Nextflow wrapper for variant calling from prepared analytical inputs.
- Prepared synthetic MT-CYB Quick Start example.
- Synthetic Frozen v3 prepared-metrics example.
- Explicit input metadata, analytical configuration and output interpretation guides.

### Documentation

- Expanded installation and reference preparation instructions.
- Scientific methodology guide.
- Staged AB1 analysis guide.
- Dedicated Frozen v3 chromatographic screening guide.
- Output interpretation and troubleshooting guide.
- Scientific reproducibility guide.
- Illustrations explaining workflow architecture, circular alignment, callability and chromatographic screening.

### Verification and reproducibility

- Verified prepared-input Quick Start execution using the retained release-candidate container.
- Targeted direct AB1 screening verification covering both configured loci, both sequencing orientations and origin-spanning D-loop reads.
- Separate scientific reproducibility companion containing frozen synthetic benchmark resources and archived evaluation evidence.
- Execution-based verification of the four distributed scientific recalculation interfaces, reproducing five evaluations with exact analytical concordance within the compared scope.
- Documented reproduction limitations, including archived fixture evidence and external evaluations available at aggregate level.

### Scope

- Supported analytical loci are D-loop and MT-CYB.
- The optional Nextflow interface begins from prepared variant-calling inputs.
- Frozen v3 reports chromatographic screening evidence rather than independently confirmed molecular heteroplasmy.
- Full historical re-execution of all methodological evaluations is outside the distributed reproduction scope.
- Individual human research chromatograms and restricted subject-level data are not redistributed.

## 1.0.0-rc.1

- Prepared an independent distribution of the reviewed analytical code and locked configurations.
- Added explicit trace metadata, run directories and a prepared-input Quick Start.
- Added the Frozen v3 prepared-metrics interface.
- Added an Apptainer recipe for R, Python and minimap2 and documented reference acquisition.
- Added the public Frozen v3 AB1 screening interface for the configured rCRS loci.
- Verified selected software interfaces and prepared the initial scientific reproducibility companion.