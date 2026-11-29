# Installation and reference preparation

This guide describes how to obtain MiSCAN-mt, configure its execution environment, verify the installation and prepare the reference resources required for mitochondrial DNA analysis.

MiSCAN-mt is distributed for Linux x86_64 using Apptainer. Its analytical environment includes the required R and Python packages and the minimap2 alignment software.

The resources required for installation depend on the analytical route you intend to use.

## 1. Choose your analysis route

MiSCAN-mt supports several entry points, ranging from a prepared-input example to sequence variant analysis and direct chromatographic screening.

| Resource | Quick Start | Variant analysis from AB1 | Frozen v3 from AB1 |
|---|---|---|---|
| MiSCAN-mt source files | Required | Required | Required |
| Apptainer | Required | Required | Required |
| MiSCAN-mt SIF image | Required | Required | Required |
| Mitochondrial reference (rCRS) | Bundled | Bundled | Bundled |
| User AB1 chromatograms | Not required | Required | Required |
| Trace metadata | Not required | Required | Required |
| Nuclear reference and index | Not required | Required for new nuclear alignments | Not required |
| Java and Nextflow | Not required | Optional | Not required |
| External annotation resources | Not required | According to annotation needs | Not required |

The bundled Quick Start uses prepared synthetic inputs and archived alignment evidence. It provides a lightweight way to verify the variant-calling environment without downloading the human nuclear genome.

The Frozen v3 chromatographic screening workflow uses the bundled mitochondrial reference and does not require nuclear alignment.

For sequence variant analysis, the nuclear reference and index are necessary when generating new nuclear alignments. Verified archived alignment files can be reused when they correspond to the analytical inputs and reference configuration.

## 2. System requirements

### 2.1. Supported platform

The distributed execution environment targets:

- Linux x86_64.
- Apptainer.
- Bash and standard Unix command-line utilities.

The software and its container were verified in a Linux x86_64 environment.

Windows users may use a compatible Linux environment through Windows Subsystem for Linux 2 (WSL2), provided that Apptainer and the required container execution features are supported by their configuration.

Native Windows, native macOS and ARM environments have not been established as supported execution targets.

### 2.2. Host software

The host system requires Apptainer to execute the MiSCAN-mt container.

Building the image locally additionally requires rootless container build support or access to an appropriate Apptainer build environment.

Reference acquisition uses standard command-line utilities, including:

- `curl`
- `gzip`
- `awk`
- `sha256sum`

An internet connection is required to acquire the software, build dependencies and download external reference resources.

Once the required software and analytical resources are available locally, the containerized analytical commands do not require a continuous internet connection.

Java and Nextflow are necessary only when using the optional Nextflow wrapper for variant calling from prepared inputs.

The host does not require a separate R installation for the documented containerized analytical commands.

### 2.3. Storage and memory considerations

The bundled mitochondrial reference and the prepared Quick Start require substantially fewer resources than nuclear genome acquisition and alignment.

The following resource sizes were observed during preparation of the nuclear reference and execution environment.

| Resource | Approximate size |
|---|---:|
| Verified MiSCAN-mt candidate SIF image | 496 MiB |
| Compressed GRCh38 source archive | 0.91 GiB |
| Extracted nuclear Primary Assembly FASTA | 2.92 GiB |
| Nuclear minimap2 index | 8.09 GiB |

Additional storage is required for temporary files, chromatograms, intermediate alignment files and analytical outputs.

A historical nuclear alignment run recorded a peak resident memory usage of approximately 10.65 GiB.

This measurement describes a specific execution environment and input set. It should not be interpreted as a universal minimum memory requirement.

Plan memory and storage according to the number of reads, reference resources, available execution environment and other running processes.

Users working on memory-constrained systems may prepare the nuclear reference and generate alignment files on a suitably equipped computing system.

The Frozen v3 screening route and the bundled Quick Start do not require the nuclear genome or its index.

## 3. Obtain MiSCAN-mt

Obtain the software from the official MiSCAN-mt repository or its corresponding versioned release archive.

For reproducible analyses, prefer a versioned software release rather than an unspecified development revision.

The software source directory contains the analytical scripts, configurations, reference resources, examples and container definition file.

After extracting or cloning the software, navigate to its root directory.

```bash
cd /path/to/MiSCAN-mt
```

Replace `/path/to/MiSCAN-mt` with the actual location of the software on your system.

Check the distributed software version:

```bash
cat VERSION
```

The commands in this guide assume that they are executed from the MiSCAN-mt source directory unless otherwise indicated.

## 4. Set up the Apptainer environment

MiSCAN-mt can be executed using a supplied SIF image, when one is available, or an image built locally from the distributed Apptainer definition file.

Check that Apptainer is available on the host:

```bash
apptainer --version
```

Apptainer 1.5.2 was used in the verified execution environment. This version is recorded for deployment provenance rather than established as a minimum supported version.

### 4.1. Option A — Use a supplied SIF image

The MiSCAN-mt 1.0.0 source release provides the Apptainer recipe. The verified release-candidate SIF is retained locally and is not distributed with this release. To build an image, follow Option B.

Store the image outside the software source tree.

For example:

```text
my_workspace/
├── MiSCAN-mt/
└── containers/
    └── miscan-mt-1.0.0-rc.1.sif
```

If you already have that verified candidate image from an authorized source, define its absolute path from the software root:

```bash
IMAGE="$(realpath ../containers/miscan-mt-1.0.0-rc.1.sif)"
```

Adjust the filename and location to match the image you obtained.

Calculate its SHA-256 checksum:

```bash
sha256sum "$IMAGE"
```

Compare the reported checksum with the checksum provided with that specific image.

Do not proceed with an image whose checksum differs from its accompanying release information.

The verified candidate image was identified by the following SHA-256 digest:

```text
6e476ffd5f9809c327e94ab01d5285ecc905746448242d1b57552f8399aec606
```

The corresponding image contains the verified analytical execution environment.

The software source version and the image build identifier should both be recorded. An existing verified image may retain its original release-candidate metadata when associated with a subsequent software release whose analytical implementation and runtime requirements remain unchanged.

### 4.2. Option B — Build the image locally

The Apptainer definition file is provided in:

```text
containers/miscan-mt.def
```

The definition file specifies the container environment and the required analytical dependencies.

Create a directory outside the software source tree to store the image:

```bash
mkdir -p ../containers

IMAGE="$(realpath ../containers)/miscan-mt-1.0.0.sif"
```

Choose an unused image filename or destination if an image already exists.

Build the image from the software root:

```bash
apptainer build --fakeroot "$IMAGE" \
  containers/miscan-mt.def
```

Building requires network access to obtain the base container, operating-system packages, R packages and minimap2.

The `--fakeroot` option requires the corresponding support in the host Apptainer configuration. If it is unavailable, use an authorized Apptainer build environment rather than modifying the analytical container definition.

After a successful build, execute the image tests:

```bash
apptainer test "$IMAGE"
```

Record the resulting checksum:

```bash
sha256sum "$IMAGE"
```

The checksum of a locally rebuilt image is not necessarily identical to that of the original verified image.

The definition file specifies key analytical dependencies, but operating-system repositories and transitive package dependencies may change over time.

For exact deployment provenance, retain the checksum, build recipe and installed dependency versions associated with the image actually used.

### 4.3. Verify the execution environment

Check that the principal analytical programs can be executed inside the image.

```bash
apptainer exec --cleanenv "$IMAGE" Rscript --version

apptainer exec --cleanenv "$IMAGE" python3 --version

apptainer exec --cleanenv "$IMAGE" minimap2 --version
```

The verified execution environment contained R 4.5.1, Python 3.12.3 and minimap2 2.31-r1302.

Additional dependency versions are listed in Section 8.

These commands check the availability of the main runtime programs. They do not replace verification of the analytical workflow.

## 5. Verify the installation using the Quick Start

The bundled Quick Start demonstrates sequence variant calling and position-specific callability using prepared synthetic MT-CYB inputs.

The example does not require user chromatograms, the full nuclear genome or a nuclear alignment index.

From the MiSCAN-mt root, ensure that `IMAGE` points to the absolute path of your SIF image.

Create a fresh run directory:

```bash
run=$(mktemp -d)
```

Execute the bundled example:

```bash
apptainer exec --cleanenv --no-mount home \
  --bind "$PWD:$PWD,$run:$run" \
  --pwd "$PWD" "$IMAGE" \
  bash examples/prealigned/run.sh \
  "$run/variant-calling"
```

The container executes the example using the prepared inputs included with MiSCAN-mt.

The example script checks the alignment input structure and verifies the expected analytical outputs.

### 5.1. Expected results

| Output | Expected value |
|---|---:|
| Eligible subject–locus units | 1 |
| Definitive SNV | m.15664C>T |
| Subject–position rows | 1,141 |
| Reference states | 587 |
| Variant states | 1 |
| Non-callable states | 553 |

![Archived Quick Start log and verified counts for m.15664C>T and 1,141 subject-position rows](figures/quickstart-terminal.png)

Verified Quick Start execution using prepared synthetic MT-CYB inputs. The visualization was rendered from the archived execution log and confirmed output counts.

The output directory is:

```text
$run/variant-calling/
```

To display its location:

```bash
printf '%s\n' "$run/variant-calling"
```

The presence of 553 non-callable positions is expected. These positions lack the evidence required for a definitive analytical state.

They should not be interpreted as reference observations.

The verified example emitted a warning from `dplyr::summarise()` concerning a minimum calculated on an empty set. The expected output files and analytical counts were nevertheless verified successfully.

If this warning occurs, assess the command exit status and the expected output checks rather than interpreting the warning alone as evidence of a successful or failed run.

### 5.2. What the Quick Start verifies

The example exercises the prepared-input variant-calling route within the MiSCAN-mt execution environment.

It begins after base calling, trimming, alignment and analytical eligibility preparation.

Consequently, a successful Quick Start confirms the behavior of the demonstrated route but does not independently verify every upstream AB1 processing stage.

See the [prepared MT-CYB example](../examples/prealigned/README.md) for input provenance and additional information.

## 6. Prepare reference resources

MiSCAN-mt uses a mitochondrial reference for both analytical routes.

Sequence variant analysis additionally uses nuclear alignment evidence. The required nuclear resources depend on whether new alignments will be generated or verified archived PAF files will be reused.

### 6.1. Mitochondrial reference

The bundled mitochondrial reference is the revised Cambridge Reference Sequence (rCRS).

| Property | Value |
|---|---|
| Reference | Revised Cambridge Reference Sequence |
| NCBI accession | NC_012920.1 |
| Genome length | 16,569 bp |
| Coordinate system | Canonical rCRS |
| Distribution | Included with MiSCAN-mt |

The reference file is located at:

```text
assets/reference/NC_012920.1.fasta
```

The corresponding checksum is provided in the same directory.

Verify the bundled reference:

```bash
(
  cd assets/reference &&
  sha256sum -c NC_012920.1.fasta.sha256
)
```

The distributed variant caller checks the reference identity and genome length.

The public Frozen v3 AB1 screening command also uses the locked mitochondrial reference. An explicitly supplied alternative reference path must match the expected reference checksum.

Do not substitute another mitochondrial reference sequence without accounting for the resulting differences in coordinates and analytical interpretation.

### 6.2. Reacquire the mitochondrial reference if necessary

The distributed reference acquisition script can be used to retrieve the expected mitochondrial reference.

From the software root:

```bash
bash bin/fetch_reference.sh runs/reference
```

Compare the checksum record with that of the distributed reference:

```bash
diff \
  assets/reference/NC_012920.1.fasta.sha256 \
  runs/reference/NC_012920.1.fasta.sha256
```

Retain the original bundled reference and the separately acquired copy until their correspondence has been established.

### 6.3. Configured mitochondrial targets

The distributed analytical configuration defines the following target regions.

| Locus | rCRS intervals |
|---|---|
| D-loop (`DLOOP`) | 16024–16569 and 1–576 |
| MT-CYB (`MTCYB`) | 14747–15887 |

The target coordinates are one-based and inclusive.

The target configuration is provided in:

```text
assets/regions/mtDNA_targets.tsv
```

The supported intervals are part of the distributed analytical configuration.

The D-loop route accounts for the circular mitochondrial reference origin. MT-CYB does not cross that origin.

Refer to the [scientific methodology guide](methodology.md) for the associated coordinate conventions and analytical interpretation.

### 6.4. Nuclear reference

This section is required only when generating new nuclear alignments for NUMT-aware sequence variant analysis.

The nuclear reference used by the distributed workflow is derived from the GRCh38.p14 RefSeq assembly.

| Property | Value |
|---|---|
| Assembly | GRCh38.p14 |
| RefSeq accession | GCF_000001405.40 |
| Selected component | Nuclear Primary Assembly |
| Mitochondrial chromosome | Excluded |
| Alignment software | minimap2 |

The nuclear reference provides the sequence context against which competing nuclear alignment evidence is assessed.

The acquisition script uses the assembly report to select the nuclear Primary Assembly and exclude the mitochondrial chromosome.

The resulting reference should not be interpreted as an exhaustive catalogue of every possible nuclear mitochondrial insertion across human populations.

### 6.5. Acquire the nuclear reference

Ensure that sufficient storage is available before starting reference acquisition.

Run the distributed acquisition script from the software root:

```bash
bash bin/fetch_grch38.sh runs/grch38
```

Compare the acquired reference checksum record with the distributed checksum record:

```bash
diff \
  assets/reference/grch38/GRCh38.p14.primary_assembly.sha256 \
  runs/grch38/GRCh38.p14.primary_assembly.sha256
```

Verify the acquired reference files:

```bash
(
  cd runs/grch38 &&
  sha256sum -c GRCh38.p14.primary_assembly.sha256
)
```

Do not proceed to index construction if the expected reference integrity checks fail.

The prepared nuclear FASTA is:

```text
runs/grch38/GRCh38.p14.primary_assembly.nuclear_only.fasta
```

The exact reference accession and checksum should be retained with subsequent alignment provenance.

### 6.6. Build the nuclear alignment index

The nuclear reference must be indexed before generating new nuclear alignments.

From the software root, run:

```bash
apptainer exec --cleanenv \
  --bind "$PWD:$PWD" \
  --pwd "$PWD" "$IMAGE" \
  bash bin/build_grch38_index.sh \
  runs/grch38/GRCh38.p14.primary_assembly.nuclear_only.fasta \
  runs/grch38/GRCh38.p14.primary_assembly.nuclear_only.mmi
```

The resulting minimap2 index is:

```text
runs/grch38/GRCh38.p14.primary_assembly.nuclear_only.mmi
```

Record its checksum:

```bash
sha256sum \
  runs/grch38/GRCh38.p14.primary_assembly.nuclear_only.mmi
```

The archived nuclear alignment run used an index identified by the following SHA-256 digest:

```text
e7c2f7148a949cd1ca053839dcd17aeecdcfe41d428fba0d146ef7712ec41419
```

This digest describes the index used during the archived run.

Record the checksum of the index actually used in your analysis, together with the corresponding FASTA checksum and alignment software version.

An index should not be assumed to correspond to a particular nuclear reference solely from its filename.

### 6.7. Reuse archived alignment evidence

MiSCAN-mt can use prepared mitochondrial and nuclear PAF files.

Reusing archived alignment evidence can avoid repeating computationally demanding alignment operations.

Before reuse, establish that the PAF files correspond to:

- The same retained read sequences.
- The same read identifiers and sequence lengths.
- The appropriate trimming configuration.
- The expected reference sequences.
- The relevant alignment settings.
- Successfully completed alignment runs.

The distributed PAF precheck examines structural compatibility between the alignment files and trimmed read metrics.

A successful structural check alone does not establish the complete provenance of archived alignments.

Refer to the [AB1 analysis guide](analyze.md) for the prepared-input requirements and alignment precheck commands.

## 7. Annotation resources

MiSCAN-mt provides reference-based mitochondrial feature annotation and exact variant lookups against supported external annotation resources.

The availability of individual resources depends on the distributed snapshots and their import status.

### 7.1. Bundled and optional resources

| Resource | Version or reference | Availability |
|---|---|---|
| Mitochondrial feature annotation | NC_012920.1 | Bundled |
| dbSNP | Build 157 | Compact mitochondrial SNV snapshot bundled |
| ClinVar | 20260804 | Compact mitochondrial SNV snapshot bundled |
| MITOMAP | Compatible snapshot | Manual import required |
| gnomAD mitochondrial data | v3.1 referenced | Snapshot not included |

The bundled annotation resources are versioned snapshots rather than live database queries.

They should not be assumed to represent the most recent information available from their respective providers.

The MITOMAP table included with the distribution is a schema header and does not contain an imported annotation dataset.

The gnomAD mitochondrial snapshot has not been imported into the distributed configuration.

The availability of a resource in the reference manifest should not be interpreted as evidence that its data are included.

### 7.2. Resource provenance

The external annotation manifest is located at:

```text
assets/external_annotations/manifest.tsv
```

It records the reference context, upstream location, release or snapshot identifier, file checksum where applicable and import status.

Consult this manifest before interpreting database annotations.

The annotation interface supports structural annotation and exact lookups against dbSNP, ClinVar and a compatible user-supplied MITOMAP table.

Study-specific population aggregation is outside the distributed public interface.

### 7.3. Additional resource preparation

Optional annotation resource preparation may require additional utilities, depending on the resource and acquisition procedure.

These include `bcftools` for VCF-based resource processing and `jsonlite` for JSON-based resource preparation.

The availability of an upstream database does not automatically authorize redistribution of its raw or derived content.

Follow the terms associated with each resource.

See [third-party resources and notices](../THIRD_PARTY.md) for attribution and redistribution considerations.

## 8. Reproducible execution environment

The following analytical dependency versions were recorded in the verified MiSCAN-mt container.

| Component | Verified version |
|---|---|
| R | 4.5.1 |
| Python | 3.12.3 |
| minimap2 | 2.31-r1302 |
| Bioconductor | 3.21 |
| sangerseqR | 1.44.0 |
| Biostrings | 2.76.0 |
| dplyr | 1.1.4 |
| readr | 2.1.5 |
| tidyr | 1.3.1 |
| ggplot2 | 4.0.0 |
| yaml | 2.3.10 |
| jsonlite | 2.0.0 |

The container definition includes dependency checks and the checksum of the minimap2 binary archive.

The build uses upstream operating-system and package repositories, including CRAN and Bioconductor. Some transitive dependencies are therefore resolved during construction.

For each analysis, retain the information needed to identify the actual execution environment:

- MiSCAN-mt software version.
- Software revision or release identifier.
- Apptainer image checksum.
- Container definition file.
- Installed analytical dependency versions.
- Reference sequence checksums.
- Nuclear index checksum, when applicable.
- Analytical configuration identifiers.
- Input file provenance.

These records distinguish reproducible analytical configuration from exact reconstruction of an execution environment.

A matching software version alone does not guarantee that separately rebuilt containers contain byte-identical environments.

## 9. Installation troubleshooting

| Problem | Suggested action |
|---|---|
| `apptainer: command not found` | Confirm that Apptainer is installed and available through the host command search path. |
| Container build fails with a fakeroot or permission error | Verify that the host supports the requested build mode or use an authorized Apptainer builder. |
| Container build fails during dependency acquisition | Inspect the build log and identify the unavailable upstream resource or dependency. |
| SIF checksum differs from the supplied checksum | Verify the downloaded file and its release association before executing it. |
| `IMAGE` points to a missing file | Check the absolute image path and ensure that the file is accessible. |
| Files are visible on the host but not inside the container | Check the working directory and Apptainer bind mounts. |
| Reference checksum mismatch | Verify the accession, reference bytes and expected checksum record. |
| Insufficient disk space | Inspect available storage before acquiring or indexing the nuclear reference. |
| Nuclear alignment stops because of memory constraints | Review execution logs and use an appropriately resourced environment or verified archived alignments. |
| Quick Start reports unexpected analytical results | Preserve the output and logs, confirm the software and image versions, and examine the example checks before proceeding. |

Use fresh output directories when investigating installation or execution problems.

Avoid overwriting previously verified results or changing analytical configurations merely to bypass an installation failure.

## 10. Next steps

Once the software environment has been prepared and the appropriate reference resources are available, select the guide corresponding to your analytical objective.

| Objective | Guide |
|---|---|
| Understand the analytical principles | [Scientific methodology](methodology.md) |
| Analyze AB1 chromatograms and call sequence variants | [AB1 analysis guide](analyze.md) |
| Screen chromatographic signals directly from AB1 | [Frozen v3 screening](frozen-v3.md) |
| Interpret output files and diagnostic messages | [Outputs and troubleshooting](outputs.md) |
| Examine the scientific evaluation resources | [Scientific reproducibility companion](reproducibility.md) |

For a first installation, completing the bundled Quick Start is recommended before proceeding to the analysis of your own data.