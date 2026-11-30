# Scientific reproducibility companion

MiSCAN-mt is accompanied by a separate scientific reproducibility package that documents the methodological evaluations underlying the software.

The companion provides synthetic benchmark resources, archived analytical evidence, evaluation results, source correspondence and executable recalculation interfaces. It also includes aggregate results from external chromatographic screening evaluations.

The four distributed recalculation interfaces have been executed using an isolated, read-only copy of the companion. All five associated evaluations reproduced their archived analytical results exactly within the verified scope, without requiring modifications to the companion or numerical tolerance.

This guide describes the relationship between the software and its scientific companion, the available reproduction resources and the scope of the verified recalculations.

## 1. Software and scientific reproducibility resources

### 1.1. Software distribution

The MiSCAN-mt software distribution provides:

- Analytical scripts and supporting functions.
- Variant-calling and analytical eligibility configurations.
- The locked Frozen v3 screening configuration.
- Mitochondrial reference resources and target definitions.
- Reference acquisition and preparation interfaces.
- Supported annotation snapshots.
- An Apptainer container definition.
- Prepared-input examples.
- User documentation.

These resources support the application of MiSCAN-mt to new datasets within its distributed analytical configuration.

The bundled Quick Start and Frozen v3 examples demonstrate selected execution interfaces. They are not substitutes for the scientific benchmarks.

### 1.2. Scientific reproducibility companion

The separate scientific reproducibility companion provides the available evidence associated with the methodological evaluations.

Its contents include, where applicable:

- Frozen synthetic truth sets.
- Analytical membership and projection tables.
- Archived mitochondrial and nuclear alignment evidence.
- Operational alignment reference assessments.
- Analytical decision comparisons.
- Ablation configurations and results.
- Aggregate external evaluation results.
- Historical source code and selected analytical functions.
- Verified recalculation interfaces.
- Historical command records.
- File manifests and checksums.

The companion preserves the analytical context of the original evaluations, including their historical sources, configurations and execution records.

### 1.3. Complementary roles

| Resource | Primary purpose |
|---|---|
| MiSCAN-mt software | Apply the distributed analytical methodology to new inputs. |
| Scientific reproducibility companion | Inspect the methodological evaluation evidence and reproduce selected results from archived analytical inputs. |
| Methodological article | Present the scientific rationale, experimental designs, principal results and interpretation. |

The software and companion have separate version and archival identities.

When reproducing a scientific result, identify the companion version and historical analytical configuration associated with that result rather than assuming that the latest software release reproduces every historical execution interface.

Repository locations and persistent archival identifiers are provided through the corresponding release and citation information. The companion is distributed through [GitHub](https://github.com/mouha-mbaye/MiSCAN-mt-reproducibility) and [Zenodo](https://doi.org/10.5281/zenodo.24683979). The corresponding [software archive](https://doi.org/10.5281/zenodo.24683977) has a separate version DOI.

## 2. Levels of reproducibility

The scientific reproducibility companion distinguishes three levels of access to the methodological evaluation evidence.

### 2.1. Level 1 — Inspection of archived evidence

This level supports examination of archived analytical inputs, results and provenance.

Depending on the evaluation, the available resources include synthetic truth sets, alignment evidence, projection tables, decision tables, aggregate results, configuration records and integrity manifests.

The extent of inspection varies between evaluations. Synthetic evaluations provide detailed analytical evidence, whereas the external chromatographic evaluations are represented by aggregate evidence.

Inspection alone does not imply that the original analytical commands have been executed again.

### 2.2. Level 2 — Verified recalculation from prepared inputs

This level supports reproduction of selected analytical results using the archived inputs and corresponding analytical sources.

The starting inputs include prepared truth sets, alignment files, projection tables, analytical membership and previously established predictions, depending on the evaluation.

Four distributed recalculation interfaces have been executed and verified:

- `ab`
- `c`
- `decision-impact`
- `ablation`

Together, these interfaces cover five methodological evaluations.

The recalculations reproduced the corresponding archived analytical results exactly within the compared scope. No modifications to the distributed companion were required.

Verification included comparisons of analytical keys, evaluation membership, decisions, counts, denominators, scientific table contents and predefined endpoints, according to the resources available for each evaluation.

Recalculation at this level does not repeat every upstream stage. In particular, it does not regenerate the original mitochondrial or nuclear alignments, reconstruct the independent operational alignment reference or repeat the external chromatogram experiments.

### 2.3. Level 3 — Full historical re-execution

Full historical re-execution refers to repeating an original analytical procedure from its required starting resources.

Depending on the evaluation, this may require:

- Original chromatograms or synthetic sequence inputs.
- Historical reference assemblies and alignment indices.
- Exact analytical scope and membership records.
- Frozen truth sets and evaluation definitions.
- Historical analytical sources and configurations.
- Original alignment-generation settings.
- Compatible execution environments.
- External data and private archived resources.

The companion documents the available historical execution information and remaining dependencies.

Complete historical re-execution is not available from the distributed companion alone for all evaluations and was not performed during verification of the distributed recalculation interfaces.

### 2.4. Interpreting the three levels

| Level | Available evidence or capability | Scope limitation |
|---|---|---|
| Level 1 | Inspection of archived evidence | Does not establish successful recalculation |
| Level 2 | Verified recalculation of selected analyses from prepared inputs | Does not reproduce every upstream analytical stage |
| Level 3 | Documented historical execution pathways and dependencies | May require external resources not included in the companion |

These levels describe the scope of reproducibility resources rather than rankings of scientific evidence quality or analytical performance.

## 3. Scientific evaluation index

The companion contains complementary evaluations addressing different components of the MiSCAN-mt methodology.

| Evaluation | Principal objective |
|---|---|
| Benchmark A | Recovery of reference-relative SNVs within the qualified synthetic truth set. |
| Benchmark B | Assessment of position-specific callability under controlled analytical conditions. |
| Benchmark C v2 | Comparison of Identity/NUMT classifications with an independently constructed operational alignment reference. |
| Decision impact assessment (F01) | Examination of analytical eligibility decisions in relation to the corresponding alignment evidence. |
| NUMT–callability ablation (F03) | Examination of the separate analytical effects of nuclear alignment evidence and callable denominator handling. |
| PHFinder evaluation | Assessment of chromatographic screening using published events and associated external trace evidence. |
| Castillo evaluation | Assessment of chromatographic screening in an external mitochondrial base-editing dataset. |
| Tracy comparison | Comparison of selected chromatographic screening outcomes within defined evaluation scopes. |

The companion's analysis index, `ANALYSES.tsv`, identifies the available resources, entry points and reproduction scope for each evaluation.

The evaluations use different analytical units, reference definitions and endpoints. Their results should not be combined into a single estimate of overall MiSCAN-mt accuracy.

## 4. Synthetic benchmarks

### 4.1. Benchmark A — SNV recovery

Benchmark A examines the recovery of known single-nucleotide variants within a controlled synthetic design.

The evaluation uses a project-generated synthetic truth set and its associated analytical membership, alignment and projection evidence.

The final benchmark accounts for the circular mitochondrial reference and distinguishes the qualified primary evaluation scope from observations outside that scope.

The companion includes the frozen truth and projection resources, archived results and corresponding analytical source information.

Recalculation using the sealed analytical inputs reproduced the archived primary SNV recovery results, locus-level results and evaluation strata, including the scenarios associated with the circular reference junction.

Read–position–REF/ALT keys and unit-level outcomes were additionally verified through the corresponding ablation outputs.

Observations outside the qualified primary evaluation scope remain distinguishable from false-positive calls within that scope.

Complete historical re-execution of the original circular alignment workflow requires additional resources from the pre-circular preparation workspace.

The benchmark results apply to the defined qualified synthetic evaluation set. They should not be generalized directly to raw AB1 processing, arbitrary mitochondrial variants, all insertion and deletion events or clinical diagnostic performance.

### 4.2. Benchmark B — Position-specific callability

Benchmark B examines whether the analytical procedure establishes callable and non-callable position states under controlled synthetic conditions.

Its evaluation resources include frozen analytical membership, synthetic position-level evidence and archived projections.

The companion preserves the primary evaluation scope and the separate historical diagnostic scope.

Recalculation reproduced the archived results for both scopes, including their confusion counts and evaluation strata.

The qualified position-level membership was additionally cross-checked against the corresponding ablation results.

The two evaluation scopes remain distinct because their membership and analytical definitions differ.

Complete historical re-execution of the circular workflow requires additional upstream resources from the original preparation workspace.

The benchmark addresses the definition and recovery of analytical position states under the evaluated conditions. It does not establish that every callable observation in a biological dataset is correct or free from systematic bias.

### 4.3. Benchmark C v2 — Identity/NUMT evidence

Benchmark C v2 examines mitochondrial and nuclear alignment classifications using 51 selected synthetic reads.

An independently constructed operational alignment reference provides the comparison framework.

This operational reference describes the alignment evidence established under its defined analytical rules. It does not constitute independent experimental determination of the physical origin of individual DNA molecules.

The companion includes:

- Synthetic read-level evidence.
- Operational reference assessments.
- Native analytical classifications.
- Frozen evaluation membership.
- Archived fixture results.
- Analytical source and configuration information.

Execution of the portable C analysis reproduced the archived 51-read table, classification matrix and 12-block comparison table byte for byte.

Scientific fields in the corresponding workbooks were also reproduced, including the information associated with discordant classifications and partially resolved operational references.

The portable recalculation uses the archived operational reference and native predictions. It does not repeat the independent reference search or regenerate the original alignment evidence.

The ten historical fixture results and associated resource measurements are retained from the archive. They are available for inspection but were not newly executed during recalculation verification.

Complete historical re-execution requires additional resources associated with the original reference-search setup and historical cloud execution environment.

The benchmark does not provide a general estimate of NUMT detection sensitivity across biological samples or human populations.

## 5. Analytical decision impact and ablation

### 5.1. Decision impact assessment

The decision impact assessment examines the relationship between alignment evidence and analytical eligibility decisions for synthetic subject–locus units.

It distinguishes read-level Identity/NUMT classification from subject–locus analytical eligibility.

The analysis uses the frozen evidence associated with Benchmark C v2 and the corresponding operational and native decision expressions.

Recalculation reproduced all 51 archived unit-level decision records, including their analytical statuses, reasons, admissible decision sets and binary outcomes.

The corresponding scientific worksheet contents were also reproduced.

Partially resolved operational references and indeterminate binary decisions were preserved rather than converted into definitive outcomes.

The decision impact assessment is a derived analysis of existing alignment evidence and does not require the generation of new alignments.

Detailed eligibility statuses and binary inclusion decisions represent different endpoints. Agreement at the binary inclusion level does not necessarily imply agreement in the underlying analytical status or reason.

### 5.2. NUMT–callability ablation

The ablation examines the analytical roles of nuclear alignment evidence and position-specific callable denominators.

Nuclear alignment evidence contributes to the interpretation of sequence origin, analytical eligibility and individual read evidence.

Position-specific callability determines which subject-level observations contribute to the denominator for variant frequency estimation.

The companion retains the frozen ablation contract, projection resources, sealed PAF sets, archived outcomes, analytical guards and figure source counts.

Recalculation reproduced all five predefined analytical endpoints. Thirteen canonical analytical tables and the figure-source TSV matched their archived counterparts byte for byte.

The verification included:

- Subject–locus eligibility decisions.
- Individual read contribution decisions.
- Qualified SNV recovery.
- Position-specific callability.
- Variant counts and analytical denominators.
- Callable frequency estimates and corresponding contrasts.
- Expected analytical protection behavior.

The associated scientific worksheet contents were also reproduced.

Generated figures were assessed through their underlying source tables rather than by requiring byte-identical image files.

The complete historical cloud execution remains outside the distributed reproduction scope.

### 5.3. Reproduction of the analytical guard

The ablation includes a scenario in which the native eligibility procedure identifies subject–locus units without corresponding qualifying mitochondrial read contributors.

During recalculation, the native Benchmark C arm reproduced the expected `eligible_without_mt_contributor` guard.

Ten subject–locus units were eligible, including two without a qualifying contributor. Eight reads satisfied the contribution requirement.

The ablation harness recorded the expected guard outcome and did not produce subject–position variant calls for the affected C arm.

The successful completion of the ablation harness therefore includes reproduction of this expected analytical stop.

A successful harness exit status should not be interpreted as successful variant calling in a scenario where the caller's evidence requirements prevented analysis.

### 5.4. Interpreting the ablation outcomes

The effects of nuclear evidence should be distinguished from the effects of denominator handling.

Changes in detailed analytical classifications or exclusion reasons do not necessarily imply changes in binary eligibility.

Changes in callable frequencies can arise from differences in the denominator without changes in the number of reported variant carriers.

An expected computational stop should not be converted into a completed variant analysis or interpreted as an observed reduction in false-positive variants.

The ablation results should be interpreted according to their predefined endpoints and analytical constraints.

## 6. External chromatographic screening evaluations

### 6.1. Historical evaluation context

Frozen v3 has been examined using external chromatogram datasets and comparative screening analyses.

These evaluations use the locked screening methodology within their documented historical preparation and analytical scope definitions.

The public AB1 interface uses its configured human D-loop and MT-CYB targets.

Although the frozen screening engine is shared, the public interface and historical evaluation preparations do not necessarily use identical analytical windows, regional metrics or event membership.

Reproduction of an external evaluation therefore requires preservation of its original scope and analytical definitions.

### 6.2. PHFinder evaluation

The PHFinder evaluation examines Frozen v3 screening in relation to published chromatographic events and associated trace evidence.

The companion provides authorized aggregate results supporting inspection of the reported screening outcomes and corresponding evaluation context.

The original trace-level analytical events, locked membership and truth information, alignment resources and individual reviewer data are not included in their entirety.

The distributed aggregate tables are therefore insufficient for independent event-level recalculation of the complete evaluation.

Historical re-execution requires the appropriate external inputs together with the exact historical split, event definitions, truth resources, alignment information and corresponding analytical sources.

The evaluation does not establish exhaustive molecular truth across every screened chromatographic position.

Additional signals outside the published event set should not automatically be classified as molecular false positives.

### 6.3. Castillo mitochondrial base-editing evaluation

The Castillo evaluation examines Frozen v3 screening in an external mitochondrial base-editing dataset.

The evaluation uses documented experimental conditions, trace preparation and condition-level screening endpoints.

The companion provides aggregate results from the final corrected analysis.

These resources support inspection of the reported results but do not include all original per-trace projections and locked event-level data required for independent recalculation.

Historical re-execution additionally requires the pinned external repository and associated historical preparation resources.

The evaluation endpoints describe screening outcomes under the corresponding experimental and analytical conditions. They should not be interpreted as independently measured molecular editing efficiencies or universal heteroplasmy detection performance.

### 6.4. Tracy comparison

The comparative screening evaluation examines selected Frozen v3 and Tracy outcomes within explicitly defined analytical conditions.

The companion provides authorized aggregate results, the final evaluation protocol and execution-attempt information.

Historical command templates are available where included in the companion.

Recalculation of the complete comparison requires the original trace-level outcomes and associated analytical membership.

Historical re-execution additionally depends on the original locked scope, projection and coordinate-walk resources, external chromatograms and compatible software environments.

The comparison does not establish that either method is universally superior across all chromatogram types and biological applications.

### 6.5. Interpretation of external evidence

The external chromatographic evaluations address distinct questions, including published-event recovery, screening output characteristics, morphology-based assessment and condition-level signal recovery.

These endpoints do not provide equivalent forms of molecular truth.

In particular:

- Published-event recovery should be interpreted within the corresponding evaluable event set.
- Additional unlisted signals are not automatically confirmed false positives.
- Morphology-based agreement does not independently establish molecular heteroplasmy.
- Condition-level recovery differs from individual-event detection.
- Screening comparisons depend on the analytical scope and denominators used.

The external evaluations complement the synthetic benchmarks but do not replace independent biological or clinical validation.

PHFinder, Castillo and Tracy were not re-executed during verification of the distributed companion's recalculation interfaces. Their reproduction scope remains limited to the available aggregate evidence and documented historical dependencies.

## 7. Reproduction scope by evaluation

The following table summarizes the reproduction resources and verification status of each evaluation.

| Evaluation | Level 1: Inspection | Level 2: Recalculation | Level 3: Historical re-execution |
|---|---|---|---|
| Benchmark A | Synthetic truth, membership and projections | Executed; exact analytical concordance | Requires additional pre-circular workspace resources |
| Benchmark B | Synthetic membership and position projections | Executed; exact analytical concordance | Requires additional pre-circular workspace resources |
| Benchmark C v2 | Synthetic reads, operational reference evidence, native results and archived fixtures | Executed; exact analytical concordance; fixtures retained from archive | Requires additional reference-search and historical execution resources |
| Decision impact | Archived synthetic decision comparisons | Executed; exact unit-level and scientific table concordance | Derived historical analysis; no new alignments required |
| NUMT–callability ablation | Archived endpoints, contract, guards and figure source data | Executed; exact concordance of all five endpoints, including the expected guard | Original harness and frozen inputs available; complete historical cloud execution remains external |
| PHFinder | Aggregate inspection | Not available from the distributed resources alone | Requires external chromatograms and exact historical analytical resources |
| Castillo | Aggregate inspection of the final corrected analysis | Not available from the distributed resources alone | Requires pinned external data and historical trace-level preparation |
| Tracy | Aggregate inspection, protocol and execution-attempt information | Not available from the distributed resources alone | Requires original trace-level outcomes, scope and external execution resources |

Exact analytical concordance refers to the outputs and comparison granularity established for each evaluation.

It does not imply that every generated file is byte-identical or that every historical upstream stage has been reproduced.

## 8. Running the verified recalculation interfaces

### 8.1. Available commands

The scientific companion provides a common recalculation entry point:

` scripts/recalculate.py `

The four supported commands cover the five verified evaluations.

From the root of the scientific reproducibility companion, use:

```bash
python scripts/recalculate.py ab --output /path/to/results/ab
```

```bash
python scripts/recalculate.py c --output /path/to/results/identity
```

```bash
python scripts/recalculate.py decision-impact --output /path/to/results/decision
```

```bash
python scripts/recalculate.py ablation --output /path/to/results/ablation
```

Replace the illustrative output paths with writable destinations appropriate to your execution environment.

Use fresh output directories outside the companion, with existing parent directories. Preserve the archived reference results.

The `ab` interface recalculates both Benchmark A and Benchmark B.

The `c` interface recalculates the portable Benchmark C analysis using archived reference and prediction evidence. It does not execute the original historical fixtures.

The `decision-impact` and `ablation` interfaces reproduce the corresponding derived analytical evaluations.

Consult the companion's `docs/reproduce.md` and `ANALYSES.tsv` for the complete command requirements, dependencies and associated evidence.

### 8.2. Verified recalculation environment

The four commands were executed under Ubuntu 22.04.5 LTS, Linux x86_64, using a WSL2 environment.

The following runtime and package versions were recorded.

| Component | Verified recalculation version |
|---|---|
| Python | 3.11.16 |
| R | 4.5.1 |
| openpyxl | 3.1.5 |
| PyYAML | 6.0.3 |
| NumPy | 2.4.6 |
| Matplotlib | 3.11.1 |
| dplyr | 1.1.4 |

These versions describe the environment in which the recalculation interfaces were successfully verified. They are not established minimum supported versions.

The verification used local Python and R environments rather than the MiSCAN-mt Apptainer image.

The recalculation environment should therefore be distinguished from the distributed software container and the original historical scientific execution environments.

### 8.3. Isolation from historical repositories

Recalculation was performed using Bubblewrap to isolate a read-only copy of the scientific companion from the original project repositories.

The companion was mounted at `/companion`, with separate writable output destinations under `/out`.

The original historical project, software and companion directories were inaccessible during execution.

The required runtime dependencies were provided through the selected local environments, with an additional mount for PyYAML.

No missing scientific resources were retrieved from the historical repositories, and no external data acquisition was triggered.

An independent network namespace could not be established in the verification environment. The commands inherited the restrictions of the enclosing sandbox.

The verification therefore establishes autonomy from the original project repositories within the tested execution environment rather than complete independent network isolation.

### 8.4. Execution outcomes

All four distributed interfaces completed successfully on their first analytical execution, without requiring changes to the companion.

| Interface | Evaluations | Exit status | Observed duration |
|---|---|---:|---:|
| `ab` | Benchmarks A and B | 0 | 3.09 s |
| `c` | Benchmark C v2 | 0 | 5.34 s |
| `decision-impact` | F01 | 0 | 2.69 s |
| `ablation` | F03 | 0 | 19.91 s |

The four commands generated 37 output files. No expected outputs were missing, and no stderr messages were recorded for these executions.

The observed durations describe the execution of the prepared-input recalculation interfaces on the verification host.

They exclude initial environment preparation and the subsequent comparison and integrity checks. They should not be interpreted as timings for the complete historical experiments or as general performance guarantees.

### 8.5. Comparison with archived results

Comparison criteria were established before executing the recalculation interfaces.

The comparisons examined:

- Table schemas and analytical keys.
- Evaluation membership.
- Individual analytical decisions.
- Counts and predefined endpoints.
- Variant frequency numerators and denominators.
- Scientific worksheet contents.
- Expected analytical protection behavior.
- Byte-level identity of canonical files where applicable.

An absolute numerical tolerance of \(10^{-12}\), with zero relative tolerance, was predefined for floating-point comparisons.

No numerical tolerance was required to establish concordance.

The verification identified no scientific discrepancies within the compared scope.

Differences in generated workbooks were limited to non-scientific traceability information, including execution paths, provenance labels, checksums associated with public extracts and references to archived fixture evidence.

These differences were retained in the verification record rather than treated as changes in scientific results.

### 8.6. Companion portability

The distributed scientific companion required no portability corrections.

Two environment-specific adjustments were made to the isolation launcher during its preparation: selection of the intended Python executable and exposure of the system alternatives directory required for command resolution under R.

These adjustments did not modify the companion, analytical source code, scientific configurations or archived inputs.

The verified recalculation results therefore correspond to the original scientific companion snapshot.

## 9. Software verification and scientific evaluation

### 9.1. Distinct verification objectives

Scientific evaluation, companion recalculation and software verification address different questions.

Scientific evaluation examines methodological behavior under defined experimental and analytical conditions.

Companion recalculation examines whether archived scientific results can be reproduced from the distributed prepared resources.

Software verification examines whether the public analytical interfaces, configurations and runtime environment produce the expected behavior for selected inputs.

A successful software example does not reproduce the complete scientific evaluation. Similarly, successful companion recalculation does not independently verify every upstream public AB1 interface.

### 9.2. Prepared-input variant-calling example

The bundled Quick Start uses one prepared synthetic MT-CYB read and its corresponding archived mitochondrial and nuclear alignment evidence.

The verified execution produced:

| Output | Verified result |
|---|---:|
| Eligible subject–locus units | 1 |
| Definitive SNV | m.15664C>T |
| Subject–position rows | 1,141 |
| Reference states | 587 |
| Variant states | 1 |
| Non-callable states | 553 |

The example supports verification of the prepared-input variant-calling interface and its callable position outputs.

It does not repeat the complete synthetic benchmarks or their upstream sequence preparation and alignment procedures.

See the [prepared MT-CYB example](../examples/prealigned/README.md) and the [installation guide](install.md).

### 9.3. Frozen v3 prepared-metrics example

The bundled advanced metrics example contains two synthetic chromatographic events.

Both events satisfy the evaluability, candidate and high-confidence decisions under the locked configuration.

The example demonstrates the application of the frozen screening engine to prepared event metrics.

It does not exercise AB1 decoding, fluorescence signal extraction or mitochondrial coordinate projection.

### 9.4. Public AB1 diagnostic example

An external chromatogram from the Castillo mitochondrial base-editing dataset was used to verify the public Frozen v3 AB1 preparation interface.

The chromatogram originates from a mitochondrial region outside the configured public D-loop and MT-CYB targets.

The diagnostic execution demonstrated AB1 decoding, signal metric extraction, forward mitochondrial alignment, reference projection and recognition of an out-of-locus trace.

Zero in-scope events were the expected result.

The example demonstrates technical processing and analytical scope handling rather than positive screening within a supported target locus.

Instructions for retrieving the pinned external chromatogram and verifying its checksum are provided in the [Frozen v3 screening guide](frozen-v3.md).

### 9.5. Internal in-scope AB1 verification

The public Frozen v3 AB1 interface was additionally verified using four human mitochondrial chromatograms from existing internal research data.

The selected chromatograms covered both supported target loci and both sequencing orientations. The two D-loop chromatograms crossed the canonical mitochondrial reference origin.

The verification examined the correspondence between public AB1 processing and the associated historical preparation, including trimming, projection, event scope, chromatographic metrics and screening decisions.

Concordance was established within the matched analytical scope and compared fields.

The original chromatograms and individual analytical outputs are not included in the public software or scientific companion.

This verification provides targeted evidence of the technical functionality of the public AB1 interface. It does not constitute independent biological validation.

### 9.6. Execution environment

The distributed software interfaces were verified in a Linux x86_64 Apptainer environment.

The verified software container includes R 4.5.1, Python 3.12.3, minimap2 2.31-r1302, Bioconductor 3.21, sangerseqR 1.44.0 and Biostrings 2.76.0.

Complete dependency information is provided in the [installation guide](install.md).

These software runtime versions are distinct from the local environments used to verify the scientific companion's recalculation interfaces.

Historical scientific evaluations also retain their own execution records and source snapshots.

## 10. Correspondence between historical and distributed source code

### 10.1. Historical analytical sources

The methodological evaluations were conducted using analytical sources and configurations associated with their respective historical execution records.

The public software organizes reusable analytical functionality into documented interfaces suitable for external users.

The scientific companion preserves the available historical source information required to interpret and recalculate the reported results within its documented scope.

### 10.2. Source correspondence

The companion includes a source correspondence table documenting relationships between historical analytical files and the distributed software.

These relationships distinguish:

- Shared scientific files with matching content.
- Analytical functions extracted from historical scripts.
- Interface adaptations supporting public execution.
- Historical evaluation-specific scripts.
- Resources required for a particular evaluation or execution context.

The correspondence table supports identification of the relevant analytical implementation.

A documented relationship between historical and distributed code does not necessarily imply that entire scripts, command-line interfaces or execution environments are byte-identical.

### 10.3. Selecting the appropriate implementation

When reproducing a reported scientific result, use the historical analytical sources and configurations identified by the companion.

When analyzing new data, follow the public software guides and document the distributed software version used.

The verified companion recalculations establish concordance of the compared historical results from the distributed prepared resources. They do not establish universal equivalence between every historical execution pathway and every public software interface.

## 11. Integrity and provenance

### 11.1. File manifests

The scientific companion includes file manifests and checksum records identifying the distributed analytical resources.

These records support integrity verification and identification of the exact files associated with the archived scientific evidence.

Use the manifest accompanying the specific companion release rather than a manifest associated with another version.

### 11.2. Integrity before and after recalculation

The companion used for recalculation verification matched the original scientific companion snapshot.

The archived scientific inputs, configurations, source files and historical results were checked before and after execution.

Their recorded SHA-256 digests remained unchanged.

The original companion and its isolated execution copy passed the corresponding integrity checks.

Newly generated recalculation outputs were written to separate destinations without overwriting the archived reference results.

The verification also confirmed that no modifications to the MiSCAN-mt software files were required.

### 11.3. Scope of checksum verification

Matching SHA-256 digests establish that the examined files match the bytes identified by the corresponding checksum records.

Checksum agreement does not independently establish biological correctness, statistical validity or completeness of external data resources.

In MiSCAN-mt, integrity checks are complemented by execution-based comparison of the recalculated analytical outputs with their corresponding historical results.

### 11.4. Historical execution records

The companion preserves available execution information, analytical configurations, source correspondence and historical command records.

Some original cloud executions are documented through execution receipts, member-level checksum ledgers and transferred scientific outputs.

These records describe the archived evidence and its provenance. They do not constitute distribution of the complete original cloud archive.

The companion's recalculation interfaces use the distributed prepared analytical resources rather than requiring the complete original cloud execution environment.

### 11.5. Analytical configuration

Reproduction requires identification of the configuration associated with the reported result.

Depending on the evaluation, relevant information includes:

- Mitochondrial reference identity and checksum.
- Nuclear reference identity and index provenance.
- Trimming configuration.
- Analytical eligibility rules.
- Variant-calling and validation configurations.
- Frozen V2_154 screening configuration and digest.
- Analytical scope and evaluation membership.
- Historical or recalculation execution environment.

Changing these components may alter the interpretation or comparability of the resulting observations.

A recalculation performed with modified analytical settings should not be presented as an exact reproduction of the corresponding frozen result.

### 11.6. Verification records

The recalculation verification documented the executed commands, runtime environment, comparison criteria, command outcomes, generated outputs, integrity checks and analytical comparison results.

The verification records distinguish scientific results from execution-specific traceability information.

They also identify the limitations of the reproduced analyses, including archived fixture evidence, upstream alignment dependencies and the absence of complete historical re-execution.

The original scientific results and the newly generated recalculation outputs remain separately identifiable.

## 12. Data availability and access restrictions

### 12.1. Distributed synthetic resources

The companion includes project-generated synthetic evaluation resources within its documented reproduction scope.

These resources support inspection and verified recalculation without requiring individual patient chromatograms.

Synthetic inputs and their corresponding truth definitions should remain distinguishable from observations obtained from biological specimens.

### 12.2. External datasets

External chromatogram datasets remain associated with their original providers and applicable access and redistribution conditions.

The companion includes authorized aggregate evidence and available source references for the corresponding evaluations.

Distribution of aggregate results does not imply that all original chromatograms, trace-level events or derived records are redistributed.

Researchers seeking complete historical re-execution must obtain the relevant external resources and establish their correspondence with the documented versions and evaluation membership.

### 12.3. Internal research data

Individual chromatograms from internal human research datasets are not included in the public software or scientific companion.

This restriction also applies to private subject-level metadata, individual analytical results and other restricted research records.

The available technical verification information documents the scope and outcomes of the corresponding checks without exposing the underlying individual data.

Access to restricted resources remains subject to applicable ethical approvals, data governance requirements and authorization.

The methodological software distribution does not constitute publication of the underlying clinical cohort dataset.

### 12.4. Large reference resources

The complete nuclear reference assembly and its minimap2 index are not included in the software distribution.

Reference acquisition and index preparation are documented separately.

The prepared scientific companion recalculations do not require regeneration of the original nuclear alignments.

Archived alignment evidence is available for selected synthetic analyses and prepared-input examples within their documented reproduction scope.

See the [installation and reference preparation guide](install.md).

### 12.5. Resource-specific licenses

The MIT license associated with MiSCAN-mt applies to the software content covered by that license.

External datasets, reference sequences, annotation snapshots, third-party software and scientific companion resources remain subject to their corresponding license and redistribution conditions.

Consult the resource notices and licensing information associated with each distribution.

The software license should not automatically be assumed to apply to every external or scientific resource.

## 13. Recommended reproduction workflow

### 13.1. Identify the scientific result

Begin by identifying the evaluation and endpoint associated with the result you intend to examine.

Record the corresponding analytical unit, evaluation scope and reference definition.

Synthetic SNV recovery, position-specific callability, Identity/NUMT classification agreement and chromatographic event recovery represent distinct analytical questions.

### 13.2. Obtain and verify the resources

Obtain the versioned scientific companion associated with the methodological evaluation.

Inspect its file manifests and checksum records to establish that the available files correspond to the intended archive version.

When needed, also obtain the corresponding software distribution and compatible execution environment.

Use the companion's analysis index and source correspondence table to identify the appropriate resources.

### 13.3. Determine the available reproduction scope

Consult the analysis index to determine whether the evaluation supports inspection, verified recalculation from prepared inputs or historical re-execution with additional resources.

The availability of an archived result does not necessarily imply that all original analytical inputs are distributed.

For external evaluations available only at aggregate level, preserve that limitation in the interpretation.

### 13.4. Execute the appropriate recalculation interface

For evaluations with verified recalculation interfaces, follow the corresponding instructions in the companion.

Use the documented prepared inputs and frozen analytical configuration.

Establish the required runtime dependencies and write new outputs to a separate destination.

Preserve the archived reference results.

Record the actual execution environment, command, exit status and generated outputs.

### 13.5. Compare analytical results

When comparing recalculated and archived results, establish that the corresponding quantities use the same:

- Evaluation membership.
- Truth or operational reference definition.
- Analytical scope.
- Configuration.
- Endpoint.
- Numerator and denominator definitions.

Compare individual analytical keys and decisions where the required evidence is available, rather than relying exclusively on aggregate results.

Distinguish scientific differences from execution-specific differences in paths, provenance records or file formatting.

Document discrepancies and their available evidence rather than modifying the frozen analytical rules to obtain agreement.

### 13.6. Report the achieved reproduction scope

A reproduction report should identify the resources used and the level of reproduction actually achieved.

Distinguish inspection of archived results, recalculation from prepared inputs, re-execution of individual analytical stages and complete historical re-execution.

Record any unavailable resources, execution failures or departures from the original analytical configuration.

## 14. Citation and version identification

When using MiSCAN-mt for new analyses, cite the software version associated with the execution.

Software citation information is provided in [CITATION.cff](../CITATION.cff).

When inspecting or reproducing the scientific evaluations, additionally cite the corresponding scientific reproducibility companion.

The software and companion have separate archival identities because they serve different purposes and contain different resources.

Where applicable, cite the methodological article and the original sources of external evaluation datasets and comparator software.

A reproducible report should identify the following resources.

| Resource | Recommended identification |
|---|---|
| MiSCAN-mt software | Version, release identifier and persistent archival identifier |
| Scientific companion | Archive version and persistent archival identifier |
| Execution environment | Runtime versions and container digest, where applicable |
| Analytical source | Corresponding historical source or distributed software revision |
| Reference resources | Accessions, versions and checksums |
| Analytical configuration | Configuration identifiers and digests |
| External data | Original source, version and applicable acquisition information |

Use the citation and release records accompanying the specific resources used in the analysis.

## 15. Reproducibility scope and limitations

The MiSCAN-mt scientific reproducibility companion supports inspection of the available methodological evaluation evidence and verified recalculation of five synthetic and derived analytical evaluations.

All four distributed recalculation interfaces reproduced their corresponding archived analytical results exactly within the verified scope, without modifying the companion or its scientific resources.

The following boundaries remain relevant:

- Recalculation uses archived projections, alignments, predictions and other prepared analytical inputs.
- Original alignment generation and independent reference searches were not repeated.
- The ten Benchmark C fixtures and associated resource measurements remain archived rather than newly executed.
- The native Benchmark C ablation arm preserves its expected analytical guard and does not produce subject–position variant calls.
- External PHFinder, Castillo and Tracy evaluations remain available for aggregate inspection rather than complete event-level recalculation from the companion alone.
- Some historical preparation workspaces and cloud execution resources remain external.
- Recalculated figures were verified through their source tables.
- Isolation from the original project repositories was established, but independent network isolation was not available.
- Restricted individual research data are not redistributed.
- Scientific companion recalculation and public software verification remain distinct forms of evidence.

The verified recalculations strengthen the reproducibility of the distributed methodological evidence. They do not constitute complete historical re-execution of every evaluation or independent biological validation of the analytical methodology.

## Further reading

- [Software overview](../README.md)
- [Scientific methodology](methodology.md)
- [Installation and reference preparation](install.md)
- [Analyze your AB1 files](analyze.md)
- [Frozen v3 chromatographic screening](frozen-v3.md)
- [Outputs and troubleshooting](outputs.md)
- [Third-party resources and notices](../THIRD_PARTY.md)