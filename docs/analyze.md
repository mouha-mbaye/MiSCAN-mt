# Analyze your AB1 files

This guide describes how to perform mitochondrial sequence variant analysis with MiSCAN-mt, starting from Sanger AB1 chromatograms and associated sample metadata.

The workflow proceeds through trace inventory, quality assessment, sequence trimming, mitochondrial and nuclear alignment, analytical eligibility assessment, variant calling, validation and annotation.

Each analytical stage is available through a documented command-line interface. The optional Nextflow wrapper supports variant calling from prepared analytical inputs.

For direct chromatographic screening of secondary fluorescence signals, see the separate [Frozen v3 screening guide](frozen-v3.md).

## 1. Before you begin

### 1.1. Prerequisites

Before analyzing your own data, ensure that you have:

- Obtained the MiSCAN-mt source files.
- Installed Apptainer on a compatible Linux x86_64 system.
- Obtained or built the MiSCAN-mt SIF image.
- Verified the execution environment using the bundled Quick Start.
- Prepared your AB1 chromatograms and associated metadata.
- Obtained the nuclear reference and its alignment index, if generating new nuclear alignments.

Refer to the [installation and reference preparation guide](install.md) for detailed instructions.

Verified archived mitochondrial and nuclear alignment files can be reused when their correspondence with the analytical inputs and reference configuration has been established.

### 1.2. Supported analytical targets

The distributed analytical configuration supports two human mitochondrial regions.

| Locus | Metadata label | Canonical rCRS coordinates |
|---|---|---|
| D-loop | `DLOOP` | 16024–16569 and 1–576 |
| MT-CYB | `MTCYB` | 14747–15887 |

Coordinates are one-based and inclusive.

Each AB1 file must be associated with its intended target locus.

MiSCAN-mt accommodates forward and reverse sequencing orientations. Different chromatograms from the same subject and locus can contribute complementary sequence observations.

The supported analytical configuration should not be assumed to apply to arbitrary mitochondrial regions without additional methodological assessment.

### 1.3. Analytical workflow

The sequence variant analysis route combines mitochondrial and nuclear alignment evidence to assess analytical eligibility and individual read contribution.

Only qualifying reads from eligible subject–locus units contribute to variant calling.

Position-level observations are subsequently reconciled to establish definitive sequence states and position-specific callable denominators.

The chromatographic screening route is separate and does not automatically apply the nuclear alignment, analytical eligibility or individual read contribution requirements described in this guide.

See the [scientific methodology guide](methodology.md) for an explanation of these analytical distinctions.

![MiSCAN-mt workflow showing the NUMT-aware variant analysis and the separate Frozen v3 screening route](figures/workflow.svg)


## 2. Organize your input data

### 2.1. Recommended directory structure

Keep user chromatograms, metadata and analytical outputs separate from the MiSCAN-mt software source files.

The following example illustrates one possible organization:

```text
my_workspace/
├── MiSCAN-mt/
├── containers/
│   └── miscan-mt-1.0.0.sif
└── my_study/
    ├── study_metadata.tsv
    ├── reads/
    │   ├── subject01_DLOOP_F.ab1
    │   ├── subject01_DLOOP_R.ab1
    │   ├── subject01_MTCYB_F.ab1
    │   ├── subject01_MTCYB_R.ab1
    │   ├── subject02_DLOOP_F.ab1
    │   └── subject02_MTCYB_F.ab1
    └── references/
        └── GRCh38.p14.primary_assembly.nuclear_only.mmi
```

This directory structure is illustrative. Adapt it to the location of your software, chromatograms and reference resources.

The nuclear index may be stored in another directory, provided that its path is accessible during container execution.

Analytical output directories will be created separately for each run.

### 2.2. Prepare the trace metadata table

MiSCAN-mt uses an explicit tab-separated metadata file to associate individual chromatograms with subjects, analytical groups and target loci.

An example metadata file is distributed with the software:

```text
config/study_metadata.example.tsv
```

Create a study-specific metadata file containing one row per chromatogram.

The required columns are:

| Column | Description |
|---|---|
| `source_file` | Relative or absolute path to the original AB1 file. |
| `filename` | Unique filename identifying the chromatogram, including its `.ab1` extension. |
| `candidate_subject_id` | Stable identifier associating the chromatogram with its subject. |
| `group` | Analytical group assigned to the subject. |
| `locus` | Intended mitochondrial target: `DLOOP` or `MTCYB`. |

Use the exact column names shown above.

### 2.3. Example metadata table

The following fictitious example describes two subjects, each with chromatograms from one or both mitochondrial target regions.

| source_file | filename | candidate_subject_id | group | locus |
|---|---|---|---|---|
| reads/subject01_DLOOP_F.ab1 | subject01_DLOOP_F.ab1 | subject01 | group_A | DLOOP |
| reads/subject01_DLOOP_R.ab1 | subject01_DLOOP_R.ab1 | subject01 | group_A | DLOOP |
| reads/subject01_MTCYB_F.ab1 | subject01_MTCYB_F.ab1 | subject01 | group_A | MTCYB |
| reads/subject01_MTCYB_R.ab1 | subject01_MTCYB_R.ab1 | subject01 | group_A | MTCYB |
| reads/subject02_DLOOP_F.ab1 | subject02_DLOOP_F.ab1 | subject02 | group_B | DLOOP |
| reads/subject02_MTCYB_F.ab1 | subject02_MTCYB_F.ab1 | subject02 | group_B | MTCYB |

Save the actual metadata file using tab-separated values rather than Markdown table formatting.

In this example, Subject 01 has four chromatograms distributed across two target loci. Subject 02 has two chromatograms, one for each target locus.

The software therefore receives six individual reads associated with four distinct subject–locus units.

The number of chromatograms is not equivalent to the number of subjects or subject–locus units.

### 2.4. Metadata consistency requirements

Before proceeding, verify that:

- Each row corresponds to one existing AB1 chromatogram.
- Each `filename` is unique and ends in lowercase `.ab1`.
- The filename matches the basename of the corresponding source file.
- Filenames contain neither spaces nor vertical bars.
- Filename stems are unique.
- Each subject has one consistent group assignment.
- Each chromatogram has an explicit supported locus.
- Repeated chromatograms from the same subject use the same subject identifier.
- Relative source paths are resolved against the directory containing the metadata file.

The optional columns `diagnostic_qc`, `diagnostic_trim` and `diagnostic_numt` accept `TRUE` or `FALSE` values.

A single group label may be used when the analytical dataset does not require group comparisons.

The `F` and `R` suffixes in the example filenames are organizational conventions. They do not replace alignment-based orientation assessment.

The standalone Frozen v3 AB1 interface allows a unique trace alias in its `filename` field. Using the actual AB1 basename, as described here, provides a metadata convention compatible with both analytical routes.

### 2.5. Data confidentiality

Use non-identifying subject and trace identifiers whenever possible.

AB1 files, metadata, sequence files, alignment evidence, diagnostic logs and derived results may contain sensitive biological or personal information.

Store these resources according to the applicable ethical approvals, data management requirements and access restrictions.

Do not place individual patient data in a public software repository.

## 3. Initialize the analysis environment

### 3.1. Set the software and data paths

Open a Bash terminal and navigate to the MiSCAN-mt source directory.

```bash
cd /path/to/MiSCAN-mt
```

Define the paths to the Apptainer image and study directory.

```bash
IMAGE="/absolute/path/to/miscan-mt-1.0.0.sif"

DATA="/absolute/path/to/my_study"
```

Replace the example paths with the actual locations of your resources.

Define the study metadata file:

```bash
metadata="$DATA/study_metadata.tsv"
```

For a new analysis involving nuclear alignment, define the path to the prepared nuclear index:

```bash
index="$DATA/references/GRCh38.p14.primary_assembly.nuclear_only.mmi"
```

If your nuclear index is stored outside the study directory, use its actual absolute path and ensure that the containing directory is mounted inside the container.

Check that the required files exist:

```bash
test -f "$IMAGE" && echo "SIF image found"

test -f "$metadata" && echo "Metadata file found"
```

When generating new nuclear alignments, also check:

```bash
test -f "$index" && echo "Nuclear index found"
```

Do not proceed until the required paths have been established.

### 3.2. Define the container execution function

The following Bash function simplifies the execution of MiSCAN-mt commands inside Apptainer.

```bash
miscan() {
    apptainer exec --cleanenv \
      --bind "$PWD:$PWD:ro,$DATA:$DATA" \
      --pwd "$PWD" "$IMAGE" "$@"
}
```

This configuration mounts the MiSCAN-mt software directory as read-only and the study directory as writable.

The commands that follow use this function to execute R, Python and Bash scripts inside the container environment.

The function is defined for the current shell session. Define it again if you start a new terminal session.

Keep the terminal working directory at the MiSCAN-mt source root.

### 3.3. Access resources outside the study directory

If the nuclear index is stored outside `DATA`, the directory containing the index must also be visible inside Apptainer.

For example, when the index path points to a separate reference directory:

```bash
INDEX_DIR="$(dirname "$index")"

miscan() {
    apptainer exec --cleanenv \
      --bind "$PWD:$PWD:ro,$DATA:$DATA,$INDEX_DIR:$INDEX_DIR:ro" \
      --pwd "$PWD" "$IMAGE" "$@"
}
```

Adapt the bind mounts if AB1 source paths or other required resources are located outside the study directory.

Mount only the resources needed for the analysis.

The execution commands use paths visible inside the container, not merely paths accessible on the host.

### 3.4. Create a fresh analysis directory

Create a new run directory under the study directory:

```bash
run=$(mktemp -d "$DATA/miscan.XXXXXX")
```

Display its location:

```bash
printf 'Analysis directory: %s\n' "$run"
```

Define the principal reference and target paths:

```bash
ref="assets/reference/NC_012920.1.fasta"

targets="assets/regions/mtDNA_targets.tsv"
```

The analytical outputs will be stored under the run directory.

Use a fresh run directory for each independent analysis to avoid mixing intermediate files generated under different inputs or configurations.

### 3.5. Verify container access

Before beginning the analysis, check that the container can access the metadata and mitochondrial reference:

```bash
miscan test -r "$metadata"

miscan test -r "$ref"
```

Check the nuclear index when new nuclear alignments are required:

```bash
miscan test -r "$index"
```

These commands return a successful exit status when the corresponding files are readable.

Check the return status immediately after any command when necessary:

```bash
echo "$?"
```

A return status of zero indicates successful command completion. A nonzero status indicates that the command did not complete successfully under its expected execution contract.

Inspect diagnostic messages and output files before continuing after a nonzero status.

A zero exit status alone does not establish that every biological observation is usable.

## 4. Step 1 — Prepare the AB1 inventory

### Purpose

The inventory associates the chromatograms listed in the metadata table with the files used during subsequent trace processing.

It establishes a consistent set of read identifiers and input paths.

### Required input

- Study metadata table.
- AB1 files referenced by the metadata.

### Command

```bash
miscan python3 bin/prepare_ab1_inventory.py \
  "$metadata" \
  "$run/inventory.tsv"
```

### Expected output

```text
inventory.tsv
```

The inventory is used as input to the quality assessment and trimming stages.

### Before continuing

Confirm that the inventory was generated successfully.

Check that the listed chromatograms correspond to the intended analytical dataset and that the required metadata are consistent.

Resolve missing files, duplicate read identifiers and metadata errors before running the next stage.

Successful inventory preparation establishes that the inputs satisfy the inventory requirements. It does not establish that every chromatogram can be decoded successfully.

## 5. Step 2 — Assess chromatogram quality

### Purpose

Quality assessment describes the properties of the AB1 chromatograms and identifies technical issues that may affect subsequent processing.

It provides information about the called sequences and their associated quality values.

### Required inputs

- Prepared AB1 inventory.
- Study metadata table.
- Original chromatograms accessible inside the container.

### Command

```bash
miscan Rscript bin/qc_ab1.R \
  "$run/inventory.tsv" \
  "$run/qc" \
  --study-metadata "$metadata"
```

### Principal outputs

| File | Description |
|---|---|
| `qc/ab1_qc_metrics.tsv` | Read-level chromatogram quality metrics. |
| `qc/ab1_read_errors.tsv` | Technical issues associated with AB1 reading or processing. |

Review the other files generated by the quality assessment stage where applicable.

### Before continuing

Inspect the quality metrics and technical error report.

Distinguish chromatograms that provide usable sequence information from chromatograms affected by decoding failures or other technical problems.

Do not assume that a chromatogram with favorable quality metrics necessarily has a mitochondrial origin.

Mitochondrial and nuclear alignment evidence will be evaluated in later stages.

## 6. Step 3 — Trim the called sequences

### Purpose

Modified Mott trimming identifies a retained sequence interval based on base quality.

The retained sequences and corresponding quality values are subsequently used for alignment and sequence variant analysis.

### Required inputs

- Prepared AB1 inventory.
- Study metadata table.
- Original AB1 chromatograms.

### Command

```bash
miscan Rscript bin/trim_ab1.R \
  "$run/inventory.tsv" \
  "$run/trim" \
  --cutoff 0.02 \
  --study-metadata "$metadata"
```

The primary distributed variant analysis configuration uses a Mott cutoff of 0.02.

The standalone trimming command has a default cutoff of 0.05. The cutoff of 0.02 must therefore be supplied explicitly when preparing the primary analytical inputs.

### Principal outputs

| File | Description |
|---|---|
| `trim/trimmed_metrics.tsv` | Read identifiers, trimming information, retained sequences, quality values and processing status. |
| `trim/all_trimmed.fasta` | Combined retained sequences used for alignment. |

Additional sequence and diagnostic files may be generated by this stage.

Define the trimmed metrics path for subsequent commands:

```bash
metrics="$run/trim/trimmed_metrics.tsv"
```

### Before continuing

Review the trimming statuses and retained read lengths.

Some chromatograms may provide insufficient retained sequence for subsequent interpretation.

Confirm that the trimmed metrics and FASTA files belong to the same run and trimming configuration.

Do not combine sequences generated at one trimming cutoff with quality metrics or alignment files generated at another cutoff.

See the [scientific methodology guide](methodology.md) for the interpretation of Mott trimming.

## 7. Step 4 — Generate mitochondrial and nuclear alignments

### Purpose

The variant analysis workflow uses mitochondrial and nuclear alignment evidence to evaluate the observed relationships between the retained sequences and their possible reference origins.

Mitochondrial alignment provides the reference context for downstream coordinate projection.

Nuclear alignment provides complementary evidence for NUMT-aware interpretation.

### Required inputs

- Retained sequence FASTA.
- Trimmed read metrics.
- Bundled mitochondrial reference.
- Prepared nuclear reference index, when generating new nuclear alignments.

Define the alignment output paths:

```bash
mt="$run/mt.paf"

nuc="$run/nuclear.paf"
```

### 7.1. Generate mitochondrial alignments

Run the native mitochondrial alignment interface:

```bash
miscan bash bin/run_alignment.sh \
  "$ref" \
  "$run/trim/all_trimmed.fasta" \
  "$mt" \
  "$metrics"
```

The mitochondrial alignment interface uses the retained sequences and associated locus information.

It supports the circular alignment and canonical coordinate projection required for D-loop reads spanning the mitochondrial reference origin.

MT-CYB uses the corresponding linear mitochondrial alignment route.

The principal output is:

```text
mt.paf
```

Inspect the command status and diagnostic messages before continuing.

### 7.2. Generate nuclear alignments

Confirm that `index` points to the prepared nuclear Primary Assembly index described in the [installation guide](install.md).

Run the nuclear alignment interface:

```bash
miscan bash bin/run_numt_alignment.sh \
  "$index" \
  "$run/trim/all_trimmed.fasta" \
  "$nuc"
```

The principal output is:

```text
nuclear.paf
```

The nuclear alignment stage may require substantially more memory and storage than mitochondrial alignment.

If the command stops unexpectedly, inspect the execution environment and diagnostic logs before interpreting the resulting file.

An interrupted nuclear alignment must not be treated as evidence that no nuclear alignments were detected.

### 7.3. Alternative — Reuse verified archived PAFs

If corresponding mitochondrial and nuclear alignments have already been generated, the alignment commands can be replaced by the use of verified archived PAF files.

For example:

```bash
mt="/absolute/path/to/archived_mt.paf"

nuc="/absolute/path/to/archived_nuclear.paf"
```

The archived files must be accessible inside the container.

Before reuse, establish their correspondence with:

- The retained sequences used in the current analysis.
- The read identifiers and sequence lengths.
- The selected trimming cutoff.
- The mitochondrial and nuclear reference sequences.
- The alignment settings and coordinate conventions.
- Successfully completed alignment runs.

Matching filenames or read counts alone are insufficient to establish this correspondence.

The mitochondrial PAF must also be compatible with the native coordinate and circular alignment conventions required by the downstream workflow.

### 7.4. Check alignment input compatibility

Run the distributed PAF precheck:

```bash
miscan python3 bin/check_paf.py \
  "$metrics" \
  "$mt" \
  "$nuc"
```

This command examines structural compatibility between the trimmed read metrics and both alignment files.

The checks include properties such as query identifiers, query lengths, alignment intervals and CIGAR information.

A successful precheck does not independently establish the biological accuracy or complete provenance of the alignments.

### 7.5. Handle empty alignment files

An empty PAF may result from a successfully completed alignment with no reported hits or from an incomplete or failed alignment operation.

These situations have different analytical meanings.

First establish whether the corresponding alignment command completed successfully.

For an empty mitochondrial PAF from a verified successful alignment, use the applicable precheck option:

```bash
miscan python3 bin/check_paf.py \
  "$metrics" \
  "$mt" \
  "$nuc" \
  --confirmed-empty mt
```

For an empty nuclear PAF from a verified successful alignment:

```bash
miscan python3 bin/check_paf.py \
  "$metrics" \
  "$mt" \
  "$nuc" \
  --confirmed-empty nuclear
```

These options apply only to the structural precheck.

They do not override the evidence requirements of downstream analytical routines or guarantee that an empty alignment file can be used throughout the remaining workflow.

Do not use an empty-file confirmation option merely to bypass an alignment failure.

### Before continuing

Confirm that both alignment files correspond to the same retained read dataset.

Preserve the alignment evidence and relevant execution information.

Resolve structural errors and unexplained empty files before progressing to alignment summaries and analytical decisions.

## 8. Step 5 — Summarize mitochondrial alignment evidence

### Purpose

Mitochondrial alignment summaries describe the observed properties of the alignments, including their relationship to the configured mitochondrial targets.

They provide intermediate evidence for post-alignment quality assessment and subsequent Identity/NUMT interpretation.

### Required inputs

- Trimmed read metrics.
- Mitochondrial PAF.
- Configured mitochondrial targets.
- Study metadata.

### Command

```bash
miscan Rscript bin/summarize_alignment.R \
  "$metrics" \
  "$mt" \
  "$targets" \
  "$run/alignment" \
  --study-metadata "$metadata"
```

Define the resulting alignment summary path:

```bash
summary="$run/alignment/alignment_summary.tsv"
```

### Principal output

```text
alignment/alignment_summary.tsv
```

### Before continuing

Review the alignment summary and examine reads with missing or limited mitochondrial alignment evidence.

Confirm that the summary corresponds to the expected read identifiers and target loci.

A mitochondrial alignment, even when favorable, is not by itself sufficient to establish mitochondrial molecular origin or downstream read contribution.

## 9. Step 6 — Perform post-alignment quality assessment

### Purpose

Post-alignment quality assessment brings together retained sequence information, mitochondrial alignment evidence, configured targets and initial chromatogram quality metrics.

It provides the read-level information needed for subsequent analytical eligibility assessment.

### Required inputs

- Trimmed read metrics.
- Mitochondrial PAF.
- Mitochondrial alignment summary.
- Configured targets.
- Initial AB1 quality metrics.
- Study metadata.

### Command

```bash
miscan Rscript bin/post_alignment_qc.R \
  "$metrics" \
  "$mt" \
  "$summary" \
  "$targets" \
  "$run/qc/ab1_qc_metrics.tsv" \
  "$run/post-qc" \
  --study-metadata "$metadata"
```

### Principal output

```text
post-qc/read_post_alignment_qc.tsv
```

### Before continuing

Inspect the post-alignment quality information.

Review reads with insufficient target coverage, missing alignment evidence or other diagnostic issues.

Post-alignment quality information should be interpreted as intermediate read-level evidence rather than as the final subject-level callability assessment.

## 10. Step 7 — Perform Identity/NUMT assessment

### Purpose

Identity/NUMT assessment compares mitochondrial and nuclear alignment evidence to characterize individual reads.

It records the observed alignment properties and their corresponding evidence classifications.

### Required inputs

- Trimmed read metrics.
- Mitochondrial alignment summary.
- Mitochondrial PAF.
- Nuclear PAF.
- Study metadata.

### Command

```bash
miscan Rscript bin/summarize_numt_screen.R \
  "$metrics" \
  "$summary" \
  "$mt" \
  "$nuc" \
  "$run/numt" \
  --study-metadata "$metadata"
```

### Principal output

```text
numt/numt_screen_summary.tsv
```

The output describes mitochondrial and nuclear alignment evidence and the associated read-level Identity/NUMT classifications.

MiSCAN-mt distinguishes nine evidence classes, including:

- `mt_only_detected`
- `nuclear_only_detected`
- `mitochondrial_preferred`
- `nuclear_preferred`
- `competitive_mt_nuclear`
- `complex_alignment`
- `unmapped_both`
- `too_short_to_interpret`
- `uncertain`

### Before continuing

Examine the distribution of read classifications and the underlying alignment evidence.

A read classified as `mt_only_detected` does not establish that no homologous nuclear sequence exists.

The classes describe observed alignment evidence under the corresponding reference, alignment and classification conditions.

Do not manually convert Identity/NUMT class labels into analytical eligibility decisions.

The eligibility procedure uses its own decision rules and evaluates information at the subject–locus level.

Refer to the [scientific methodology guide](methodology.md) for the interpretation of the nine classes.

## 11. Step 8 — Define the analytical dataset

### Purpose

The analytical eligibility procedure determines which subject–locus units satisfy the requirements for inclusion in mitochondrial sequence variant analysis.

It evaluates alignment evidence and the consistency of information associated with the corresponding reads.

### Required inputs

- Distributed analytical eligibility configuration.
- Trimmed read metrics.
- Post-alignment quality information.
- NUMT screening summary.
- Study metadata.

### Command

```bash
miscan Rscript bin/define_analytical_set.R \
  config/analytical_eligibility.yml \
  "$metrics" \
  "$run/post-qc/read_post_alignment_qc.tsv" \
  "$run/numt/numt_screen_summary.tsv" \
  "$run/eligibility.tsv" \
  --study-metadata "$metadata"
```

### Principal output

```text
eligibility.tsv
```

The eligibility table contains subject–locus decisions and their associated analytical reasons.

The six eligibility statuses are:

| Status | General interpretation |
|---|---|
| `eligible_mtDNA` | Meets the analytical inclusion requirements. |
| `excluded_nuclear_signal` | Excluded under the nuclear evidence rules. |
| `excluded_complex_alignment` | Excluded under the complex alignment rules. |
| `excluded_conflicting_reads` | Excluded under the configured read conflict rules. |
| `excluded_low_mt_support` | Insufficient mitochondrial support. |
| `insufficient_information` | Insufficient information to establish eligibility. |

### Before continuing

Inspect the `analytical_status` and `analytical_reason` fields.

Review the number of eligible and excluded subject–locus units, taking into account the loci and analytical groups represented in the metadata.

Verify that exclusions and insufficient-information decisions are retained as analytical information rather than interpreted as reference sequence observations.

An eligible subject–locus unit does not automatically authorize every associated read to contribute to variant calling.

The caller applies an additional individual read-evidence requirement.

## 12. Step 9 — Call sequence variants and assess callability

### Purpose

The variant caller reconstructs individual read evidence from the mitochondrial and nuclear alignments.

Reads contribute when their subject–locus unit is eligible and their individual evidence satisfies the mitochondrial contribution requirement.

Contributing sequence observations are projected onto canonical rCRS coordinates and reconciled at the subject-position level.

The resulting outputs distinguish definitive sequence states from non-callable positions.

### Required inputs

- Distributed variant-calling configuration.
- Distributed analytical eligibility configuration.
- Trimmed read metrics.
- Mitochondrial PAF.
- Nuclear PAF.
- Analytical eligibility table.
- Mitochondrial reference.
- Configured target intervals.

Define the variant-calling output directory:

```bash
calls="$run/calls"
```

### Command

```bash
miscan Rscript bin/call_variants.R \
  config/variant_calling.yml \
  config/analytical_eligibility.yml \
  "$metrics" \
  "$mt" \
  "$nuc" \
  "$run/eligibility.tsv" \
  "$ref" \
  "$targets" \
  "$calls"
```

### Principal outputs

| File | Description |
|---|---|
| `read_position_observations.tsv` | Projected position-level observations from contributing reads. |
| `read_insertion_observations.tsv` | Projected read-level insertion evidence. |
| `subject_position_calls.tsv` | Reconciled subject-level position states. |
| `subject_variants.tsv` | Definitive reference-relative variant observations. |
| `position_callability_summary.tsv` | Position-specific eligible and callable denominators. |
| `position_variant_summary.tsv` | Variant counts and corresponding callable frequency summaries. |

These files are stored in the variant-calling output directory.

### 12.1. Review read contribution

Analytical eligibility and individual read contribution are separate requirements.

The caller reconstructs read-level evidence and requires the `mt` evidence state for individual contributors.

If an eligible subject–locus unit lacks a qualifying contributor, the caller stops the batch and reports the inconsistency.

In this situation, inspect:

- The corresponding eligibility decision and reason.
- The trimmed read metrics.
- The mitochondrial and nuclear PAFs.
- The reconstructed evidence reported by the caller.
- The consistency of the analytical configurations.

Do not manually override the eligibility table or remove the read contribution requirement simply to obtain a completed run.

### 12.2. Review position-level states

The position-level outputs distinguish definitive reference, variant and deletion states from observations that cannot be interpreted definitively under the applicable rules.

A non-callable position must not be interpreted as a reference observation.

Inspect position states before drawing conclusions from the absence of a variant in `subject_variants.tsv`.

### 12.3. Review callable denominators

The callability summary includes the eligible and callable denominators for the corresponding reference positions and analytical groups.

In particular:

- `n_eligible_subjects` describes the eligible denominator.
- `n_callable` describes the number of subjects with definitive observations at the corresponding position.

These denominators should be interpreted within their associated locus and analytical group.

For example, the absence of a variant observation among ten callable subjects has a different evidential basis from the absence of a variant observation among one hundred callable subjects.

Similarly, a reported variant count should not be interpreted without its corresponding callable denominator.

A callable denominator of zero does not support a variant frequency estimate.

### Before continuing

Verify that the caller completed successfully.

Review the position-level outputs, variant counts and callability summaries together.

Preserve non-callable observations and analytical exclusions when preparing subsequent statistical summaries.

Do not interpret an eligible subject–locus unit as fully callable across its entire target region.

See the [outputs and troubleshooting guide](outputs.md) for further interpretation.

## 13. Step 10 — Validate variant observations

### Purpose

The variant validation stage examines the available sequence observations under the configured computational validation rules.

It assesses quality-related support and the stability of variant observations within the applicable analytical criteria.

This stage is not an independent experimental confirmation of the reported variants.

### Required inputs

- Variant validation configuration.
- Variant-calling configuration.
- Subject-level position calls.
- Subject-level variant observations.
- Read-level position observations.
- Read-level insertion observations.
- Position callability summaries.
- Trimmed read metrics.
- Mitochondrial PAF.
- Mitochondrial reference.

Define the validation output directory:

```bash
valid="$run/validation"
```

### Command

```bash
miscan Rscript bin/validate_variant_calls.R \
  config/variant_validation.yml \
  config/variant_calling.yml \
  "$calls/subject_position_calls.tsv" \
  "$calls/subject_variants.tsv" \
  "$calls/read_position_observations.tsv" \
  "$calls/read_insertion_observations.tsv" \
  "$calls/position_callability_summary.tsv" \
  "$metrics" \
  "$mt" \
  "$ref" \
  "$valid"
```

### Principal outputs

| File | Description |
|---|---|
| `snv_validation.tsv` | Computational validation information for single-nucleotide variants. |
| `snv_stability.tsv` | Information about the stability of SNV observations under the applicable quality-related criteria. |
| `indel_validation.tsv` | Computational validation information for insertion and deletion observations. |

Review the available validation outputs in the context of their associated analytical configuration.

### Before continuing

Confirm that the validation inputs originate from the corresponding variant-calling run.

Examine the validation and stability information before selecting variants for downstream interpretation.

Do not interpret a computationally supported reference-relative difference as an experimentally confirmed pathogenic or somatic variant.

The methodological performance established by the synthetic SNV evaluations should not automatically be extended to all insertion and deletion observations.

## 14. Step 11 — Annotate sequence variants

### Purpose

The annotation stage associates supported mitochondrial SNV observations with reference-derived feature information and available external annotation snapshots.

It provides additional information for interpreting the reported sequence differences.

### Required inputs

- SNV validation and stability tables.
- Read-level position observations.
- Subject-level position calls.
- Indel validation table.
- Mitochondrial feature table.
- External annotation manifest.
- Distributed dbSNP and ClinVar snapshots.
- MITOMAP schema or compatible user-supplied snapshot.
- Mitochondrial reference.

Define the external annotation resource directory:

```bash
ext="assets/external_annotations"
```

### Command

```bash
miscan Rscript bin/annotate_variants.R \
  "$valid/snv_validation.tsv" \
  "$valid/snv_stability.tsv" \
  "$calls/read_position_observations.tsv" \
  "$calls/subject_position_calls.tsv" \
  "$valid/indel_validation.tsv" \
  assets/annotation/NC_012920.1_features.tsv \
  "$ext/manifest.tsv" \
  "$ext/dbsnp/dbsnp_snapshot.tsv" \
  "$ext/clinvar/clinvar_20260804_mt.tsv" \
  "$ext/mitomap_snapshot.tsv" \
  "$ref" \
  "$run/annotation"
```

### Principal outputs

| File | Description |
|---|---|
| `unique_variant_annotation.tsv` | Feature and coding annotation for retained SNVs, with supported external resource lookups. |
| `variant_group_frequencies.tsv` | Variant counts and corresponding callable denominators at the annotation quality level. |

Additional annotation and diagnostic outputs should be interpreted according to their corresponding schemas.

### 14.1. Understand resource availability

The distributed annotation resources include compact mitochondrial SNV snapshots from dbSNP Build 157 and ClinVar 20260804.

The bundled MITOMAP table contains a schema header rather than an imported annotation dataset.

A gnomAD mitochondrial snapshot is not included.

The annotation resource manifest records the provenance and import status of these resources.

Unavailable annotations should remain distinguishable from variants that were not matched in an available resource.

### 14.2. Interpret annotated frequencies

The annotation stage may summarize observations under its own quality-related requirements.

Its corresponding variant counts and callable denominators should therefore be interpreted together.

Do not combine a numerator from the annotation output with a denominator from another analytical stage without establishing their compatibility.

### Before continuing

Review the annotation resource manifest and the resulting annotation tables.

Database presence does not establish pathogenicity.

Absence from a bundled annotation snapshot does not establish that a variant is novel.

The distributed annotation workflow does not replace independent clinical interpretation or study-specific statistical analysis.

See the [installation guide](install.md) for resource availability and the [scientific methodology guide](methodology.md) for interpretation principles.

## 15. Optional Nextflow variant-calling wrapper

MiSCAN-mt includes an optional Nextflow workflow for variant calling from prepared analytical inputs.

The wrapper does not orchestrate the complete workflow from AB1 chromatograms.

It begins after the required trimming, alignment and analytical eligibility inputs have been prepared.

### 15.1. Prerequisites

The host must provide a compatible Java and Nextflow installation.

The analytical R environment is supplied through the MiSCAN-mt Apptainer image.

Prepare the trimmed metrics, mitochondrial PAF, nuclear PAF and eligibility table using the preceding stages or equivalent verified archived inputs.

Perform the PAF precheck before starting the Nextflow wrapper.

### 15.2. Run the wrapper

From the MiSCAN-mt source directory, use absolute paths for the prepared inputs, output directory and container image.

```bash
nextflow run ./main.nf \
  -work-dir "$run/work" \
  --container "$IMAGE" \
  --metrics "$metrics" \
  --mt_paf "$mt" \
  --nuclear_paf "$nuc" \
  --eligibility "$run/eligibility.tsv" \
  --outdir "$run/nextflow"
```

The bundled mitochondrial reference, target intervals, variant-calling configuration and analytical eligibility configuration are used as defaults.

The following options accept explicit paths:

| Option | Purpose |
|---|---|
| `--reference` | Mitochondrial reference path. |
| `--targets` | Mitochondrial target interval table. |
| `--variant_config` | Variant-calling configuration. |
| `--eligibility_config` | Analytical eligibility configuration. |

Explicit paths must remain compatible with the requirements of the analytical caller.

### 15.3. Manage workflow execution

Review the Nextflow execution information and the resulting caller outputs.

Reuse an existing work directory with `-resume` only when continuing the corresponding workflow with unchanged analytical inputs.

Use a fresh output directory when performing an independent analysis or changing analytical inputs.

The Nextflow wrapper and the direct R command are alternative entry points to the prepared-input variant-calling route.

The distributed Quick Start demonstrates direct execution of the prepared-input caller within Apptainer. It is not a complete end-to-end Nextflow verification.

## 16. Chromatographic screening with Frozen v3

Frozen v3 provides a separate analytical route for screening chromatographic signals directly from AB1 files.

This route does not require the nuclear reference, nuclear PAF, analytical eligibility table or sequence variant callability outputs.

If the study metadata and original chromatograms have already been prepared, the same container execution function can be used.

Run:

```bash
miscan Rscript --vanilla \
  bin/screen_frozen_v3_ab1.R \
  "$metadata" \
  "$run/frozen-v3"
```

The output directory must be fresh and its parent directory must exist.

The command prepares its own mitochondrial alignment evidence and chromatographic metrics using the public Frozen v3 profile.

The principal outputs are:

| File | Description |
|---|---|
| `event_metrics.tsv` | Event-level chromatographic metrics and coordinate information. |
| `screening_results.tsv` | Screening evaluability, candidate and high-confidence decisions. |
| `trace_summary.tsv` | Per-trace screening summaries. |
| `issues.tsv` | Technical, scope-related and evaluability issues. |
| `provenance.tsv` | Screening configuration and execution provenance. |

The workflow also retains native alignment evidence in its alignment directory.

The screening output uses the field `callable` to describe chromatographic evaluability.

This field must not be confused with the position-specific variant callability used by the sequence variant caller.

Candidate and high-confidence screening signals are not confirmed molecular variants.

See the [Frozen v3 screening guide](frozen-v3.md) for detailed instructions, metric definitions and interpretation.

## 17. Review the analytical outputs

At the end of the analysis, the run directory may contain the following principal files and directories, depending on the stages executed.

```text
miscan.<run_id>/
├── inventory.tsv
├── qc/
├── trim/
├── mt.paf
├── nuclear.paf
├── alignment/
├── post-qc/
├── numt/
├── eligibility.tsv
├── calls/
├── validation/
├── annotation/
└── frozen-v3/
```

This is an illustrative organization of the principal outputs. Individual stages may generate additional files.

The `frozen-v3/` directory is present only when chromatographic screening has been performed.

When the optional Nextflow wrapper is used, its work and output directories are managed separately.

### 17.1. Recommended review sequence

| Analytical question | Principal file or resource |
|---|---|
| Were the intended chromatograms included in the input inventory? | `inventory.tsv` |
| Were technical trace-processing errors reported? | `qc/ab1_read_errors.tsv` |
| Which retained sequences were used for alignment? | `trim/trimmed_metrics.tsv` |
| What mitochondrial alignment evidence was reported? | `alignment/alignment_summary.tsv` |
| What mitochondrial and nuclear evidence was available? | `numt/numt_screen_summary.tsv` |
| Which subject–locus units were eligible? | `eligibility.tsv` |
| Which read-level observations contributed to the analysis? | `calls/read_position_observations.tsv` |
| Which definitive position states were established? | `calls/subject_position_calls.tsv` |
| Which reference-relative variants were reported? | `calls/subject_variants.tsv` |
| How many subjects were callable at each position? | `calls/position_callability_summary.tsv` |
| How were variant observations assessed computationally? | `validation/snv_validation.tsv` and associated validation tables |
| What annotation information was available? | `annotation/unique_variant_annotation.tsv` |

For chromatographic screening, review the trace summaries, evaluability information and event-level screening decisions separately.

### 17.2. Distinguish analytical outcomes

Several distinct outcomes may explain the absence of a variant observation:

- The chromatogram could not be decoded.
- The retained sequence was insufficient for interpretation.
- The alignment evidence did not satisfy the analytical requirements.
- The subject–locus unit was excluded.
- The read did not satisfy the individual contribution requirement.
- The corresponding reference position was non-callable.
- A definitive reference observation was established.

These outcomes should not be combined into a single category of variant absence.

The [outputs and troubleshooting guide](outputs.md) provides further guidance on distinguishing these situations.

## 18. Preserve execution provenance

Retain the information necessary to identify and interpret the analysis.

This includes:

- Software version and release identifier.
- Apptainer image checksum.
- Study metadata and input provenance.
- Analytical configuration files.
- Trimming cutoff.
- Mitochondrial and nuclear reference checksums.
- Nuclear index checksum, when applicable.
- Alignment files and associated execution information.
- Analytical eligibility decisions.
- Position-level outputs and callable denominators.
- Annotation resource manifest.
- Relevant command logs and diagnostic information.

For each analytical stage, preserve the correspondence between its inputs and outputs.

Do not combine intermediate files from different analyses without establishing their compatibility.

If a stage fails, retain sufficient information to identify the failure. Use a fresh destination for a new execution where required by the corresponding interface.

Changing analytical thresholds merely to bypass an unexpected result can alter the scientific meaning of the analysis.

## 19. Troubleshooting and further guidance

When an analytical command does not complete successfully, examine its exit status, diagnostic messages and input provenance before proceeding.

An existing output file does not necessarily establish that its generating command completed successfully.

A successful command also does not imply that every input read or reference position satisfies the analytical requirements.

The following guides provide complementary information:

| Guide | Purpose |
|---|---|
| [Installation and reference preparation](install.md) | Runtime environment, reference resources and installation issues. |
| [Scientific methodology](methodology.md) | Analytical concepts and interpretation of decision rules. |
| [Outputs and troubleshooting](outputs.md) | Output schemas, analytical statuses and diagnostic issues. |
| [Frozen v3 chromatographic screening](frozen-v3.md) | Direct screening of AB1 chromatograms and advanced metric inputs. |
| [Scientific reproducibility companion](reproducibility.md) | Evaluation resources and reproduction scope. |

MiSCAN-mt is intended for research applications within its supported analytical configuration.

The reported sequence observations, alignment classifications and chromatographic screening decisions require interpretation according to their respective analytical meanings and the biological context of the study.