# Frozen v3 chromatographic screening

Frozen v3 is the chromatographic screening module of MiSCAN-mt. It identifies secondary fluorescence signals that satisfy predefined chromatographic quality and signal criteria.

The public interface processes Sanger AB1 chromatograms directly, generates trace-derived metrics and applies the locked V2_154 screening configuration.

An advanced interface is also available for researchers working with previously prepared chromatographic metrics.

Frozen v3 complements the NUMT-aware sequence variant analysis workflow, but addresses a distinct analytical question. Its outputs describe chromatographic screening evidence rather than confirmed molecular variants.

## 1. Overview

### 1.1. Why screen chromatographic signals?

Sanger sequencing generates fluorescence intensity profiles from which nucleotide sequences are assigned by the sequencing instrument.

Although the called sequence provides the primary information used for reference-based variant analysis, the underlying chromatogram may contain additional fluorescence signals at individual base-call locations.

Such secondary signals may arise from mixed nucleotide populations, local sequence context, background fluorescence, sequencing artifacts or other biological and technical factors.

In mitochondrial DNA studies, some of these signals may warrant investigation as potential evidence of heteroplasmy.

However, the presence of a secondary peak alone is insufficient to establish that multiple mitochondrial alleles are present.

Frozen v3 provides a standardized, rule-based screening approach that considers signal intensity together with sequence quality, background fluorescence, boundary proximity and repeat context.

### 1.2. Relationship to sequence variant analysis

MiSCAN-mt provides two complementary analytical routes.

| Property | Sequence variant analysis | Frozen v3 screening |
|---|---|---|
| Primary objective | Identify reference-relative sequence variants and callable positions | Identify chromatographic signals of potential interest |
| Main input information | Called sequences, quality values and alignment evidence | Fluorescence intensities, base-call locations, quality values and mitochondrial projection |
| Mitochondrial alignment | Required | Required for direct AB1 processing |
| Nuclear alignment | Required | Not required |
| Subject–locus eligibility | Applied | Not applied automatically |
| Individual read contribution | Applied | Not applied automatically |
| Main analytical unit | Subject-position observation | Chromatographic event |
| Main outputs | Variant calls and position-specific callability | Screening evaluability, candidate and high-confidence signals |

A chromatogram can be screened with Frozen v3 independently of its eligibility for sequence variant analysis.

Consequently, a Frozen v3 signal is not automatically established as mitochondrial rather than nuclear in origin.

When both analytical routes are used, their outputs should be interpreted together while preserving the distinct meanings of their decisions.

See the [scientific methodology guide](methodology.md) for the underlying analytical principles.

## 2. Understanding chromatographic signals

### 2.1. Fluorescence intensity channels

Sanger chromatograms contain fluorescence intensity information associated with the four nucleotide channels: A, C, G and T.

The instrument assigns base calls at selected locations along the chromatographic trace.

At a given trace location, more than one nucleotide channel may exhibit a measurable fluorescence intensity.

Frozen v3 examines these intensities at the instrument-called base location.

The major signal is the highest of the four nucleotide channel intensities at that location.

The minor signal is the second-highest channel intensity at the same location.

These terms describe the relative intensities of the observed signals. They do not independently establish the major and minor molecular alleles of the sample.

### 2.2. Peak locations and the PLOC field

The ABIF PLOC field records the trace locations associated with instrument-assigned base calls.

These locations connect the called nucleotide sequence with the corresponding fluorescence intensity measurements.

Frozen v3 distinguishes three types of coordinates.

| Coordinate | Meaning |
|---|---|
| Original base-call index | One-based index in the original instrument-called sequence before trimming. |
| `abif_ploc0` | Zero-based trace location recorded in the ABIF PLOC field. |
| `peak_location` | Corresponding one-based row in the extracted trace intensity matrix. |

These trace coordinates are distinct from the canonical mitochondrial reference position obtained during alignment and projection.

Maintaining the relationship between these coordinate systems is necessary to associate chromatographic measurements with the correct reference position.

### 2.3. Exact-PLOC minor-peak fraction

Frozen v3 calculates the minor-peak fraction using the two highest nucleotide channel intensities at the exact instrument-called base location.

Let \(H_{\mathrm{major}}\) and \(H_{\mathrm{minor}}\) denote the highest and second-highest intensities, respectively.

The minor-peak fraction is:

\[
f_{\mathrm{minor}}
=
\frac{H_{\mathrm{minor}}}
{H_{\mathrm{major}}+H_{\mathrm{minor}}}
\]

Both intensities are measured at the same PLOC.

The calculation does not independently search for the maximum intensity of each channel at different trace locations.

For example, consider the following fictitious intensity measurements at a single PLOC.

| Channel | Fluorescence intensity |
|---|---:|
| A | 800 |
| C | 200 |
| G | 35 |
| T | 20 |

The two highest intensities are 800 and 200.

The corresponding minor-peak fraction is:

\[
f_{\mathrm{minor}}
=
\frac{200}{800+200}
=
0.20
\]

The secondary signal therefore accounts for 20% of the combined intensities of the two largest channels at that trace location.

This value is not a direct estimate of the percentage of mitochondrial DNA molecules carrying the corresponding nucleotide.

It also does not independently establish that the event satisfies the candidate or high-confidence screening criteria.

### 2.4. Background fluorescence

Secondary fluorescence signals must be interpreted in the context of the surrounding chromatogram.

A minor signal that is large relative to the local background provides different chromatographic evidence from a signal of similar intensity in a noisy region.

Frozen v3 therefore incorporates a background-to-minor ratio.

The background measurement is derived from nearby trace intensity values in the non-major nucleotide channels, excluding a central interval surrounding the exact PLOC.

The resulting background estimate is divided by the exact-location minor intensity.

This metric complements the minor-peak fraction by describing the relationship between the secondary signal and its surrounding background.

![Four synthetic channels, shared exact PLOC, and local background window](figures/chromatographic-screening.svg)


## 3. Screening methodology

### 3.1. AB1 decoding and trace preparation

The public Frozen v3 AB1 interface extracts the instrument-called sequence, base quality values, base-call locations and nucleotide channel intensities from the chromatogram.

The extracted fluorescence channels are ordered according to their nucleotide labels using the sangerseqR trace representation.

The workflow applies modified Mott trimming at the configured cutoff of 0.02.

The retained sequence is subsequently aligned to the mitochondrial reference.

Original base-call indices and trace coordinates are preserved to maintain the correspondence between sequence observations and chromatographic measurements.

### 3.2. Mitochondrial alignment and coordinate projection

The public screening interface uses the revised Cambridge Reference Sequence (rCRS), NCBI accession NC_012920.1.

MiSCAN-mt supports forward and reverse sequencing orientations.

For D-loop reads, the native mitochondrial aligner uses a rotated reference representation and projects the resulting coordinates back to the canonical rCRS coordinate system.

Compatible fragments of the same native rotated primary alignment can therefore represent a sequence crossing the mitochondrial reference origin.

Multiple incompatible primary alignments and ambiguous duplicate trace-to-reference mappings are not assigned definitive projected positions.

For reverse-oriented reads, canonical nucleotide labels are complemented when interpreting the projected observations.

The original fluorescence intensities and raw channel labels remain in trace orientation.

Consequently, raw chromatographic channel labels and reference-oriented nucleotide labels must not be interpreted as interchangeable fields.

See the [scientific methodology guide](methodology.md) for the circular alignment and coordinate projection principles.

### 3.3. Configured analytical scope

The public Frozen v3 AB1 profile supports the following target regions.

| Locus | Metadata label | Canonical rCRS intervals |
|---|---|---|
| D-loop | `DLOOP` | 16024–16569 and 1–576 |
| MT-CYB | `MTCYB` | 14747–15887 |

Coordinates are one-based and inclusive.

The retained and projected amplicon may extend beyond the configured target intervals.

The regional quality mean and analysis-edge distances are calculated using the unique projected bases of the retained amplicon.

Screening is restricted to the subset of projected events located within the configured target locus.

Projected events outside the configured locus can retain their available metrics but are identified as outside the analytical scope.

The public profile therefore distinguishes the following concepts:

- The original instrument-called sequence.
- The retained sequence after trimming.
- The uniquely projected retained amplicon.
- The subset of projected events within the configured screening locus.

These sets are not necessarily identical.

The public profile does not use the historical PHFinder or Castillo analytical windows or their study-specific inclusion rules.

### 3.4. Chromatographic metrics

Frozen v3 uses the following analytical metrics.

| Metric | Definition and purpose |
|---|---|
| `base_quality` | Phred quality assigned to the original base call. |
| `local_median_quality` | Median quality of the event base and up to five original base calls on either side. |
| `read_analysis_region_mean_quality` | Mean quality calculated over the unique projected base indices of the relevant analysis region. |
| `distance_from_analysis_edge` | Distance to the nearer analysis boundary under the applicable upstream scope convention. |
| `exact_PLOC_minor_peak_fraction` | Second-highest channel intensity divided by the sum of the two highest channel intensities at the exact PLOC. |
| `background_to_exact_minor_ratio` | Local background estimate divided by the exact-location minor intensity. |
| `is_repeat_region` | Logical indicator identifying sequence context that satisfies the repeat-region definition. |

The event identifier and explicit analytical scope accompany these metrics in the advanced input contract.

The base quality is retained as part of the metric contract. The role of each metric in the screening decisions is determined by the locked configuration and its associated implementation.

### 3.5. Local and regional quality

The local median quality describes the quality of the sequence surrounding a chromatographic event.

Its use allows the event to be interpreted in the context of neighboring base calls rather than considering its individual base quality alone.

The analysis-region mean quality describes the quality of the relevant projected read region.

For the public AB1 profile, the mean is calculated over the unique projected base indices of the retained amplicon.

The two metrics represent different spatial scales of sequence quality.

A favorable local quality does not necessarily imply favorable regional quality, and the reverse is also possible.

### 3.6. Analysis-edge distance

Chromatographic signals near the boundaries of usable sequence regions may require different interpretation from signals located within the central portion of an amplicon.

Frozen v3 incorporates a distance-from-analysis-edge metric.

The public AB1 profile calculates the distance using the nearer boundary of the unique projected base indices defining the relevant retained analysis region.

The calculation preserves the established upstream edge-distance conventions.

The analysis boundary should not automatically be interpreted as the beginning or end of the configured rCRS locus.

An amplicon can extend outside the configured screening target, and its projected analysis boundaries may differ from the target boundaries.

### 3.7. Local background ratio

The established trace preparation calculates local background using the non-major nucleotide channels within 20 trace points on either side of the exact PLOC, excluding the central interval of ±3 trace points.

The background estimate is based on the median of the corresponding non-major channel intensities.

The background-to-minor ratio is calculated as:

\[
R_{\mathrm{background}}
=
\frac{B_{\mathrm{local}}}
{H_{\mathrm{minor}}}
\]

where \(B_{\mathrm{local}}\) is the local background estimate and \(H_{\mathrm{minor}}\) is the exact-location minor intensity.

For a given minor intensity, a larger background ratio indicates a larger background contribution relative to that signal.

The required screening conditions are defined by the locked Frozen v3 rules.

### 3.8. Repeat-region context

Local repetitive sequence contexts can complicate chromatographic interpretation.

The established rCRS repeat-context procedure examines a circular reference window extending up to ten bases on either side of the projected position.

It considers repeated motifs of up to four bases and at least three motif units.

The resulting `is_repeat_region` field records whether the event satisfies the repeat-region definition.

This metric describes the local reference sequence context.

An event that cannot be reliably projected onto the reference may lack an interpretable repeat-context value.

## 4. Locked Frozen v3 operating point

### 4.1. Configuration identifier

The distributed screening module uses the locked operating point:

`V2_154`

This configuration defines the rules used to evaluate chromatographic events and assign the candidate and high-confidence screening decisions.

The public AB1 and advanced metrics interfaces apply the same frozen detection engine.

The configuration identifier and SHA-256 digest support the traceability of screening decisions.

### 4.2. Why use a locked configuration?

Changing analytical rules after examining a dataset can alter the interpretation and comparability of screening results.

The locked configuration preserves an established operating point across executions of the corresponding screening interface.

The public workflow does not automatically optimize thresholds for the chromatograms supplied by the user.

A modified configuration should not be presented as equivalent to the distributed V2_154 operating point.

The advanced interface checks the expected configuration digest before applying the frozen screening rules.

### 4.3. Scope and operating point are distinct

The screening configuration defines the rules applied to prepared chromatographic events.

The analytical scope determines which events are submitted for evaluation and how scope-dependent metrics are prepared.

Historical applications of Frozen v3 used analytical windows and preparation procedures associated with their respective evaluation datasets.

The public AB1 interface uses the configured human D-loop and MT-CYB loci and its documented regional metric conventions.

A shared frozen operating point does not imply that different analytical scopes produce identical event sets or identical regional metrics.

## 5. Screening decisions

### 5.1. Screening evaluability

A chromatographic event must satisfy the applicable scope and metric requirements before its signal can be evaluated under the screening rules.

Frozen v3 distinguishes evaluable events from events for which the necessary analytical information is unavailable or insufficient.

The screening output uses the field `callable` to represent this chromatographic evaluability.

This field does not have the same meaning as position-specific variant callability in the NUMT-aware sequence variant analysis workflow.

An event with unavailable signal metrics should not be interpreted as an observed secondary signal that failed the screening rule.

Similarly, an out-of-scope event should not be counted as an evaluated negative result.

### 5.2. Candidate tier

The candidate tier identifies evaluable chromatographic events satisfying the frozen candidate screening criteria.

A candidate event provides evidence of a secondary chromatographic signal of potential interest under the applicable rules.

Candidate status does not establish that the signal originates from a mixed mitochondrial nucleotide population.

Additional biological or experimental evidence may be necessary to determine the origin of the signal.

### 5.3. High-confidence tier

The high-confidence tier applies more restrictive chromatographic screening criteria.

High-confidence events are a subset of candidate events.

The term high-confidence refers to satisfaction of the corresponding frozen signal and quality rules.

It does not represent a calibrated probability of molecular heteroplasmy, a clinically validated result or an independently confirmed sequence variant.

### 5.4. Interpreting the decision hierarchy

| Analytical outcome | Interpretation |
|---|---|
| Outside analytical scope | The event is not included in the configured screening region. |
| Non-evaluable | The available information does not support evaluation under the screening rules. |
| Evaluable, non-candidate | The event was evaluated but did not satisfy the candidate rules. |
| Candidate, not high-confidence | The event satisfied the candidate rules but not the more restrictive tier. |
| High-confidence | The event satisfied both the candidate and high-confidence rules. |

These descriptions summarize the analytical interpretation of the decision fields. They are not intended to replace the exact status and reason codes emitted by the software.

When interpreting screening results, examine the scope, evaluability, candidate, high-confidence, status and reason fields together.

A negative screening decision does not independently establish the absence of molecular heteroplasmy.

## 6. Run Frozen v3 directly from AB1 chromatograms

### 6.1. Prerequisites

The direct AB1 interface requires:

- MiSCAN-mt source files.
- A compatible Apptainer execution environment.
- The MiSCAN-mt SIF image.
- Sanger AB1 chromatograms.
- A tab-separated trace metadata file.
- Access to the bundled mitochondrial reference and target configuration.

The required analytical runtime includes minimap2 2.31-r1302, Python 3 and sangerseqR.

The verified MiSCAN-mt execution environment provides these dependencies.

A nuclear reference, nuclear alignment index, nuclear PAF and analytical eligibility table are not required.

Refer to the [installation guide](install.md) for environment preparation.

### 6.2. Prepare the input directory

The following example illustrates a possible organization of the user data.

```text
my_study/
├── study_metadata.tsv
└── reads/
    ├── subject01_DLOOP_F.ab1
    ├── subject01_DLOOP_R.ab1
    ├── subject01_MTCYB_F.ab1
    └── subject01_MTCYB_R.ab1
```

The chromatograms must be accessible within the Apptainer execution environment.

Keep the original files and derived results under the applicable data access restrictions.

### 6.3. Prepare the metadata table

The direct Frozen v3 AB1 interface requires the following five columns.

| Column | Description |
|---|---|
| `source_file` | Relative or absolute path to the AB1 chromatogram. |
| `filename` | Unique trace identifier ending in lowercase `.ab1`. |
| `candidate_subject_id` | Stable identifier of the subject associated with the chromatogram. |
| `group` | Analytical group assigned to the subject. |
| `locus` | Configured locus: `DLOOP` or `MTCYB`. |

Relative source paths are resolved against the directory containing the metadata file.

The `filename` field can be a unique technical alias.

However, when the same metadata file will also be used for the sequence variant analysis workflow, use a filename matching the actual source basename to satisfy the inventory interface requirements.

Each subject must have one consistent group assignment across its associated rows.

The following fictitious example illustrates a metadata file compatible with both analytical routes.

| source_file | filename | candidate_subject_id | group | locus |
|---|---|---|---|---|
| reads/subject01_DLOOP_F.ab1 | subject01_DLOOP_F.ab1 | subject01 | group_A | DLOOP |
| reads/subject01_DLOOP_R.ab1 | subject01_DLOOP_R.ab1 | subject01 | group_A | DLOOP |
| reads/subject01_MTCYB_F.ab1 | subject01_MTCYB_F.ab1 | subject01 | group_A | MTCYB |
| reads/subject01_MTCYB_R.ab1 | subject01_MTCYB_R.ab1 | subject01 | group_A | MTCYB |

Save the actual input as a tab-separated file.

These filenames describe an illustrative input organization. They do not correspond to distributed chromatograms.

### 6.4. Initialize the execution paths

Navigate to the MiSCAN-mt source directory:

```bash
cd /path/to/MiSCAN-mt
```

Define the absolute paths to your container image and study directory:

```bash
IMAGE="/absolute/path/to/miscan-mt-1.0.0.sif"

DATA="/absolute/path/to/my_study"
```

Replace these example paths with the actual locations of your resources.

Ensure that the metadata file and the AB1 files it references are accessible inside the container.

If input chromatograms are stored outside the study directory, configure the required additional bind mounts.

### 6.5. Execute the public AB1 screening interface

Choose a fresh output directory whose parent directory already exists.

Run:

```bash
apptainer exec --cleanenv \
  --bind "$PWD:$PWD:ro,$DATA:$DATA" \
  --pwd "$PWD" "$IMAGE" \
  Rscript --vanilla bin/screen_frozen_v3_ab1.R \
  "$DATA/study_metadata.tsv" \
  "$DATA/screen-v3"
```

The command decodes the AB1 chromatograms, prepares the trace and alignment evidence, calculates the screening metrics and applies the frozen V2_154 rules.

The software source directory is mounted read-only, while the study directory is writable.

The output directory must not be reused for an independent run.

### 6.6. Optional reference path

The interface accepts an optional `--reference` argument.

An explicitly supplied reference must match the SHA-256 checksum of the bundled NC_012920.1 reference.

This argument permits use of an equivalent reference file stored at another location.

It does not provide support for arbitrary mitochondrial reference sequences.

### 6.7. Check command completion

Inspect the command exit status immediately after execution:

```bash
echo "$?"
```

A batch containing a trace-level technical error can preserve the results available from other traces while returning exit code 1.

Review the trace summary, diagnostic issues and completed provenance record before interpreting such a batch.

An interrupted execution should not be treated as equivalent to a completed batch containing documented trace-level failures.

A successful execution does not imply that every chromatogram produces in-scope, evaluable or candidate events.

## 7. Output files and interpretation

### 7.1. Principal outputs

The direct AB1 screening interface generates five principal output tables and retains native mitochondrial alignment evidence.

```text
screen-v3/
├── event_metrics.tsv
├── screening_results.tsv
├── trace_summary.tsv
├── issues.tsv
├── provenance.tsv
└── alignment/
```

The individual outputs address different aspects of the analysis.

| File or directory | Purpose |
|---|---|
| `event_metrics.tsv` | Trace-derived metrics, raw indices and reference projection information. |
| `screening_results.tsv` | Event metrics together with screening gates and decisions. |
| `trace_summary.tsv` | Per-trace processing status and event counts. |
| `issues.tsv` | Technical, scope-related and evaluability issues. |
| `provenance.tsv` | Configuration, input, runtime and output provenance. |
| `alignment/` | Native mitochondrial alignment evidence used for projection. |

### 7.2. Event metrics

The `event_metrics.tsv` table contains one row per instrument-called base successfully decoded by the AB1 preparation interface.

Its information includes the available:

- Original base-call indices.
- Raw ABIF PLOC and corresponding trace matrix locations.
- Trace-oriented nucleotide channel labels and intensities.
- Canonical reference coordinates and nucleotide labels.
- Base and local sequence quality metrics.
- Regional quality and boundary-related metrics.
- Minor-peak fraction.
- Local background ratio.
- Repeat-region status.
- Analytical scope information.

Bases removed during trimming and bases that cannot be reliably projected remain represented in the event table.

Metrics that cannot be established for these events are recorded as unavailable.

A missing reference coordinate should not be interpreted as a reference position with no secondary signal.

### 7.3. Screening results

The `screening_results.tsv` table retains the events and adds the Frozen v3 screening decisions.

Important decision fields include:

| Field | Interpretation |
|---|---|
| `analysis_scope` | Whether the event belongs to the intended screening scope. |
| `callable` | Whether the event is evaluable under the frozen screening requirements. |
| `candidate` | Whether the event satisfies the candidate screening rules. |
| `high_confidence` | Whether the event satisfies the high-confidence screening rules. |
| `trace_quality` | Trace-quality gate information. |
| `base_gate` | Base-related gate information. |
| `edge` | Analysis-edge gate information. |

The additional status and reason fields provide information about the corresponding decision.

The exact field meanings should be interpreted in conjunction with the applicable configuration and event metrics.

False candidate and high-confidence values do not, by themselves, distinguish a non-evaluable event from an evaluated event that did not satisfy the signal rules.

The evaluability and status information must also be examined.

In particular, `MISSING_TRACE_SIGNAL_METRIC` distinguishes unavailable signal evidence from an observed signal that failed a screening rule.

### 7.4. Trace summary

The `trace_summary.tsv` table provides a trace-level overview of the screening process.

It includes counts describing decoded bases, in-scope events, evaluable events and the candidate and high-confidence screening tiers.

The summary also retains trace-level processing information and input hashes.

A successfully processed trace can produce zero in-scope events when its projected sequence does not overlap the configured locus.

An unavailable or malformed AB1 file is associated with a technical error and missing counts rather than valid zero-event counts.

This distinction is important when summarizing a batch of chromatograms.

### 7.5. Diagnostic issues

The `issues.tsv` table provides additional information about events and traces requiring diagnostic interpretation.

It can include information associated with:

- Events outside the configured locus.
- Bases without reliable projection.
- Non-evaluable events.
- Missing trace-derived information.
- Trace-level technical failures.

Review these issues before interpreting unexpectedly low evaluability or absent screening signals.

### 7.6. Provenance and alignment evidence

The screening workflow records its configuration and execution provenance.

The provenance information includes the applicable configuration identifier and digest, reference and input information, runtime versions and output table hashes.

Trace input hashes are retained in the trace summary.

The native mitochondrial PAF files are preserved in the alignment directory.

Together, these resources support interpretation of the relationship between the original trace, its projection, the prepared metrics and the screening decisions.

## 8. Interpreting screening summaries

### 8.1. Event-level denominators

Frozen v3 distinguishes multiple levels of event counts.

These include decoded base calls, events in the configured analytical scope, evaluable events, candidate signals and high-confidence signals.

The relationships between these counts should be preserved when preparing screening summaries.

Consider the following fictitious example.

| Event category | Count |
|---|---:|
| Decoded base calls | 750 |
| In-scope events | 600 |
| Evaluable events | 500 |
| Candidate events | 20 |
| High-confidence events | 5 |

The proportion of in-scope events that are evaluable is:

\[
\frac{500}{600}
\approx83.3\%
\]

The candidate screening proportion among evaluable events is:

\[
\frac{20}{500}=4\%
\]

The high-confidence screening proportion among evaluable events is:

\[
\frac{5}{500}=1\%
\]

The high-confidence subset represents:

\[
\frac{5}{20}=25\%
\]

of the candidate events.

These quantities answer different analytical questions.

The high-confidence events are included within the candidate count. Adding the two counts would therefore count the high-confidence events twice.

This example is illustrative and does not describe expected screening results from a real chromatogram.

![Nested Frozen v3 event sets and the four screening proportions](figures/screening-hierarchy.svg)


### 8.2. Event counts are not subject counts

The screening module evaluates individual chromatographic events.

Multiple chromatograms may originate from the same subject and locus. A reference position may therefore be represented by multiple screening events.

The number of candidate events is not necessarily equal to the number of unique reference positions or the number of subjects carrying a corresponding signal.

Similarly, an event-level screening proportion is not a subject-level prevalence estimate.

Any subsequent aggregation must define its analytical unit and account for repeated observations.

### 8.3. Zero candidates and zero evaluable events

A trace with evaluable events but no candidate signals has undergone screening without satisfying the candidate criteria.

A trace with zero evaluable events does not provide the same evidence.

When no candidate signals are reported, first examine:

- Whether the chromatogram was processed successfully.
- Whether it produced projected events within the configured locus.
- Whether those events were evaluable.
- Whether the signal and quality requirements were satisfied.

A zero-event result should always be interpreted in the context of its corresponding denominator and processing status.

## 9. Advanced interface from prepared metrics

### 9.1. Purpose

Researchers who already have appropriately prepared chromatographic metrics can use the advanced Frozen v3 metrics interface.

This interface applies the frozen detection engine without performing AB1 decoding, trace signal extraction or mitochondrial alignment.

It calls `frozen_v3_detection_scoped()` using the locked V2_154 configuration.

The upstream preparation of the event metrics and analytical scope remains the responsibility of the user.

A valid metrics table must therefore preserve the definitions and coordinate conventions required by the screening rules.

### 9.2. Required input contract

Provide a tab-separated table containing one row per chromatographic event and the following nine exact column names.

| Field | Expected information |
|---|---|
| `event_id` | Unique, nonempty event identifier. |
| `analysis_scope` | Explicit logical indicator specifying whether the event belongs to the intended analytical scope. |
| `base_quality` | Quality value associated with the event base. |
| `local_median_quality` | Local median sequence quality. |
| `read_analysis_region_mean_quality` | Mean quality of the declared analysis region. |
| `distance_from_analysis_edge` | Distance from the event to the applicable analysis boundary. |
| `exact_PLOC_minor_peak_fraction` | Minor-peak fraction measured at the exact instrument-called base location. |
| `background_to_exact_minor_ratio` | Local background divided by the exact-location minor intensity. |
| `is_repeat_region` | Explicit logical indicator of the repeat-region context. |

The fields `analysis_scope` and `is_repeat_region` require explicit logical values.

Numeric fields must contain valid decimal numbers or `NA` where applicable.

The frozen rules handle missing numeric metrics according to their evaluability and detection requirements.

Invalid numeric values, ambiguous logical encodings, duplicate event identifiers and a modified frozen configuration trigger errors.

Optional fields, such as `reference_position`, can be carried through to the output.

### 9.3. Run the bundled synthetic metrics example

The software includes a small prepared metrics example:

```text
examples/frozen-v3/metrics.tsv
```

The example contains two synthetic events from the original cross-locus portability unit test.

Both events are explicitly in scope and are expected to satisfy the evaluability, candidate and high-confidence decisions.

From the MiSCAN-mt source directory, ensure that `IMAGE` points to the verified Apptainer image.

Create a fresh output directory:

```bash
run=$(mktemp -d)
```

Run the advanced interface:

```bash
apptainer exec --cleanenv \
  --bind "$PWD:$PWD,$run:$run" \
  --pwd "$PWD" "$IMAGE" \
  Rscript --vanilla bin/screen_frozen_v3_metrics.R \
  examples/frozen-v3/metrics.tsv \
  "$run/frozen-v3.tsv"
```

The resulting table is:

```text
$run/frozen-v3.tsv
```

The two synthetic events exercise the frozen screening decisions under explicit scope information.

Their expected positive decisions demonstrate the behavior of the prepared-metrics interface.

This example does not constitute an evaluation of biological detection performance or a direct AB1 processing test.

### 9.4. Replay metrics from the AB1 interface

The metrics generated by the direct AB1 workflow can also be used for an advanced replay of the in-scope screening events.

The `event_metrics.tsv` file contains both projected and unprojected events, including events for which repeat-region information may be unavailable.

For replay through the advanced interface, retain the original header and the rows with `analysis_scope=TRUE`.

These rows have a defined repeat-context flag under the public preparation profile.

Preserve the original event identifiers and metric values.

Do not recompute regional metrics using only the filtered subset of in-scope rows, as this may change the original analysis-region definitions.

A replay using unchanged metrics and the same locked configuration addresses the consistency of the screening decisions. It does not independently verify the accuracy of the upstream chromatogram preparation.

### 9.5. Advanced interface outputs

The output retains the input fields and adds the screening decisions and gate information.

These include:

- `callable`
- `candidate`
- `high_confidence`
- `trace_quality`
- `base_gate`
- `edge`
- Frozen configuration identifier
- Configuration SHA-256 digest

The `callable` field continues to represent chromatographic evaluability rather than sequence variant callability.

## 10. Examples and technical verification

### 10.1. Public AB1 diagnostic example

A non-patient external chromatogram from the Castillo et al. mitochondrial base-editing dataset was used to verify the direct AB1 preparation interface within the MiSCAN-mt container.

The trace originates from the ATP8/ATP6 region and is outside the two configured public screening loci.

It therefore provides a diagnostic example of:

- Real AB1 decoding.
- Trace metric extraction.
- Native forward mitochondrial alignment.
- Reference projection.
- Recognition of an out-of-locus chromatogram.

The original chromatogram can be retrieved from its pinned upstream source.

Reference: [Castillo et al.](https://doi.org/10.1089/hum.2024.073).

From the MiSCAN-mt source directory, ensure that `IMAGE` points to the Apptainer image.

Create a temporary data directory:

```bash
DATA=$(mktemp -d)
```

Retrieve the chromatogram:

```bash
curl -fL \
  https://raw.githubusercontent.com/srcastillo/DdCBEs/382b2d34ab9f078575cb6c560546207e0b45e26b/a1-1-F.ab1 \
  -o "$DATA/castillo.ab1"
```

Verify the expected file checksum:

```bash
printf '%s  %s\n' \
  723c2f839df60759e30e2509dc0f7bfb6852266ac52d5ad26f798872f4be2ed4 \
  "$DATA/castillo.ab1" \
  | sha256sum -c -
```

Proceed only if the checksum verification succeeds.

Prepare the metadata table:

```bash
printf 'source_file\tfilename\tcandidate_subject_id\tgroup\tlocus\ncastillo.ab1\ttrace_atp8.ab1\tcontrol01\tcheck\tMTCYB\n' \
  > "$DATA/study_metadata.tsv"
```

The `MTCYB` value intentionally selects a supported screening locus that does not correspond to the biological target of this external chromatogram.

This is an out-of-locus diagnostic exercise rather than an example of correctly targeted MT-CYB screening.

Run the direct AB1 interface:

```bash
apptainer exec --cleanenv \
  --bind "$PWD:$PWD:ro,$DATA:$DATA" \
  --pwd "$PWD" "$IMAGE" \
  Rscript --vanilla bin/screen_frozen_v3_ab1.R \
  "$DATA/study_metadata.tsv" \
  "$DATA/screen-v3"
```

### 10.2. Expected diagnostic results

The verified execution produced the following results.

| Property | Expected result |
|---|---|
| Decoded base rows | 292 |
| Unique projected positions | 259 |
| Alignment orientation | Forward |
| Events within the configured MT-CYB scope | 0 |
| Trace status | `OUTSIDE_CONFIGURED_LOCUS` |

Zero in-scope events are the expected analytical outcome for this example.

They do not indicate an AB1 decoding or mitochondrial alignment failure.

The same trace was additionally compared with its archived Castillo projection and analytical scope, with concordant metrics and screening decisions within that matched historical comparison.

The diagnostic example complements the prepared synthetic metrics example but does not demonstrate positive in-scope screening using the public AB1 profile.

### 10.3. Internal end-to-end AB1 verification

The public Frozen v3 AB1 interface was additionally verified using four human mitochondrial chromatograms from existing internal research data.

The selected traces covered both configured loci and both sequencing orientations.

Both D-loop chromatograms crossed the canonical mitochondrial reference origin.

The verification examined direct AB1 decoding, trace preparation, trimming, native mitochondrial alignment, reference projection, in-scope events, chromatographic metrics, screening decisions and output generation.

All four chromatograms reached chromatographic evaluation.

Comparison with the corresponding historical preparations established concordance within the matched analytical scope and compared fields.

The original chromatograms and individual analytical outputs are not distributed with the public software.

This verification supports the technical functionality of the public AB1 interface within the evaluated inputs.

It does not constitute independent biological validation of the public screening profile.

### 10.4. Historical external evaluations

The Frozen v3 methodology has also been examined using external chromatogram datasets and comparative screening analyses.

These include evaluations involving PHFinder, the Castillo et al. mitochondrial base-editing dataset and Tracy.

The corresponding historical preparations used their own documented analytical scopes, evaluation definitions and input resources.

Their results should be interpreted within those specific conditions.

They should not automatically be transferred to arbitrary chromatograms or to every event evaluated by the public AB1 profile.

The separate scientific reproducibility package documents the available evaluation results, analytical evidence and reproduction scope.

See the [scientific reproducibility guide](reproducibility.md).

## 11. Troubleshooting

| Symptom | Interpretation and suggested action |
|---|---|
| Metadata file cannot be opened | Check the input path and its visibility inside Apptainer. |
| AB1 file cannot be decoded | Inspect the trace-level technical error and confirm that the file is a supported, intact chromatogram. |
| Duplicate event or trace identifier | Verify the uniqueness of the relevant identifiers in the supplied inputs. |
| Reference checksum mismatch | Use the bundled NC_012920.1 reference or an identical verified copy. |
| Output directory already exists | Select a fresh output directory. |
| Missing projected positions | Inspect the native mitochondrial alignment and projection issues. |
| `OUTSIDE_CONFIGURED_LOCUS` | Confirm whether the projected sequence overlaps the locus declared in the metadata. |
| `MISSING_TRACE_SIGNAL_METRIC` | Inspect the availability of the required fluorescence measurements and associated trace information. |
| Zero evaluable events | Examine analytical scope, projection, metric availability and the frozen evaluability requirements. |
| Zero candidate events | Confirm that events were evaluable before interpreting the absence of candidate signals. |
| Candidate events but no high-confidence events | Examine the applicable screening metrics and more restrictive tier requirements. |
| Exit code 1 with available output tables | Review trace-level failures, issues and completed provenance before interpreting the available results. |
| Invalid prepared metrics | Check the exact column names, numeric values, logical fields and event identifiers. |
| Frozen configuration digest mismatch | Verify that the distributed V2_154 configuration has not been modified. |

Unexpectedly low screening counts should not be addressed by changing the locked thresholds merely to obtain more positive events.

First establish the corresponding analytical scope, input quality, metric definitions and processing status.

## 12. Scope and limitations

Frozen v3 is a research-oriented chromatographic screening module.

Its outputs must be interpreted in the context of the information available from Sanger chromatograms and the applicable preparation and screening rules.

The following distinctions are essential.

| Frozen v3 output | Supported interpretation | Unsupported interpretation |
|---|---|---|
| Minor-peak fraction | Relative intensity of the two largest channels at the exact PLOC | Direct molecular allele fraction |
| Background-to-minor ratio | Relationship between local background and secondary signal intensity | Independent evidence of molecular variation |
| Screening evaluability | Availability of information required for screening | Sequence variant callability |
| Candidate signal | Satisfaction of candidate screening rules | Confirmed heteroplasmy |
| High-confidence signal | Satisfaction of more restrictive chromatographic criteria | Molecular confirmation or calibrated biological probability |
| Zero candidate signals | No candidate event reported within the evaluated screening conditions | Definitive absence of heteroplasmy |

The public AB1 profile is configured for human D-loop and MT-CYB chromatograms.

It does not automatically apply nuclear alignment assessment, subject–locus eligibility or individual read contribution requirements.

Chromatographic screening signals must therefore be interpreted together with relevant sequence identity evidence when molecular origin is an important part of the biological question.

The available evaluations do not establish universal screening sensitivity, specificity or clinical diagnostic validity.

Independent biological and experimental evidence is necessary when establishing molecular heteroplasmy or drawing clinical conclusions.

## Further reading

- [Software overview](../README.md)
- [Installation and reference preparation](install.md)
- [Scientific methodology](methodology.md)
- [Analyze your AB1 files](analyze.md)
- [Outputs and troubleshooting](outputs.md)
- [Scientific reproducibility companion](reproducibility.md)