# Scientific methodology

## 1. Analytical framework

Mitochondrial DNA analysis from Sanger sequencing data involves several related but distinct questions:

- Does a chromatogram contain sequence information of sufficient quality for analysis?
- Does the alignment evidence support a mitochondrial rather than a nuclear origin?
- Should the corresponding subject–locus unit be included in the analytical dataset?
- Which individual reads can contribute to sequence variant calling?
- At which reference positions can a reliable sequence state be established?
- Does the chromatogram contain secondary signals that warrant further investigation?

MiSCAN-mt addresses these questions through two complementary analytical routes: NUMT-aware sequence variant analysis and chromatographic screening.

The sequence variant analysis route integrates mitochondrial and nuclear alignment evidence, subject–locus eligibility, read-level contribution rules and position-specific callability.

The chromatographic screening route, implemented through Frozen v3, evaluates signal morphology and trace-derived metrics using a locked screening configuration.

Both routes accept Sanger AB1 chromatograms and associated metadata. However, they differ in their analytical objectives, eligibility requirements and output interpretation. A chromatographic screening event is not equivalent to a sequence variant call.

![MiSCAN-mt workflow showing the NUMT-aware variant analysis and the separate Frozen v3 screening route](figures/workflow.svg)


## 2. Chromatogram processing and sequence quality

### 2.1. Information contained in an AB1 file

An AB1 chromatogram contains information generated during Sanger sequencing, including the nucleotide sequence assigned by the instrument, base quality values, fluorescence intensity measurements and the locations of individual base calls within the trace.

MiSCAN-mt uses different components of this information according to the analytical route.

Sequence variant analysis primarily relies on the called sequence, its quality values and the resulting alignment evidence. Frozen v3 additionally uses the fluorescence intensity channels and base-call locations to evaluate chromatographic signals.

Maintaining the relationship between the original base calls, their quality values and their trace coordinates is essential when connecting sequence alignment with chromatographic measurements.

### 2.2. Quality assessment

Initial quality assessment describes the characteristics of individual chromatograms and identifies technical problems that may affect subsequent processing.

Quality metrics provide information about the reliability of the called sequence. However, a high-quality chromatogram does not necessarily establish mitochondrial sequence origin, and a read containing high-quality bases does not automatically provide callable observations at every target position.

Quality assessment is therefore distinct from mitochondrial identity assessment, analytical eligibility and position-specific callability.

### 2.3. Modified Mott trimming

MiSCAN-mt uses modified Mott trimming to identify a retained sequence interval based on base quality.

Phred quality scores express the estimated probability of an incorrect base call:

\[
Q=-10\log_{10}(p_{\mathrm{error}})
\]

For example, a Phred score of 20 corresponds to an estimated base-call error probability of 1%.

The trimming procedure uses quality-derived error probabilities to determine which sequence interval should be retained for subsequent analysis.

The distributed primary variant analysis configuration and the public Frozen v3 AB1 workflow use a Mott cutoff of 0.02. The standalone trimming interface has a different default cutoff of 0.05; the cutoff must therefore be supplied explicitly when preparing inputs for the primary analytical configuration.

The Mott cutoff is a parameter of the trimming procedure and should not be interpreted as a minimum Phred score that every retained base must satisfy.

Retained sequences may contain internal bases of insufficient quality. Additional quality and evidence requirements are applied during downstream analysis.

## 3. Reference alignment and mitochondrial coordinates

### 3.1. Reference sequences

MiSCAN-mt uses the revised Cambridge Reference Sequence (rCRS), identified by NCBI accession NC_012920.1, as its mitochondrial reference.

The distributed analytical configuration covers two target regions.

| Locus | Configuration label | rCRS coordinates |
|---|---|---|
| D-loop | `DLOOP` | 16024–16569 and 1–576 |
| MT-CYB | `MTCYB` | 14747–15887 |

Coordinates in this table are one-based and inclusive.

These intervals define the supported analytical targets. They do not imply that every chromatogram covers the entire corresponding region.

The nuclear alignment route uses the nuclear Primary Assembly of GRCh38.p14, identified by RefSeq accession GCF_000001405.40, with the mitochondrial chromosome excluded.

The reference sequences and associated checksums establish the coordinate system and reference context used during analysis.

### 3.2. Mitochondrial and nuclear alignment evidence

Nuclear mitochondrial DNA segments (NUMTs) are sequences of mitochondrial origin that have become integrated into the nuclear genome.

Because NUMTs may share substantial sequence similarity with mitochondrial DNA, a read that aligns to the mitochondrial reference is not necessarily derived from a mitochondrial DNA molecule.

MiSCAN-mt therefore compares alignments against mitochondrial and nuclear references in its sequence variant analysis route.

The comparison considers observed alignment properties, including alignment identity, query coverage, aligned bases, alignment scores and alignment structure, according to the relevant analytical rules.

These properties provide operational evidence for interpreting the reported alignments. They do not independently establish the biological origin of a sequenced molecule.

The chromatographic screening route uses mitochondrial alignment for coordinate projection but does not require nuclear alignment.

### 3.3. Circular mitochondrial genome handling

The human mitochondrial genome is circular, whereas its reference sequence is represented as a linear sequence of 16,569 bases.

The D-loop target region crosses the junction between reference positions 16569 and 1. An amplicon spanning this junction may consequently appear as two separated alignment fragments when represented against the conventional linear reference.

MiSCAN-mt addresses this problem using a rotated mitochondrial reference for D-loop alignment, followed by projection of the resulting coordinates back to the canonical rCRS coordinate system.

This allows an origin-spanning sequence to be aligned within a continuous reference interval while preserving conventional mitochondrial variant nomenclature in the outputs.

The projected alignment fragments remain associated with their original alignment evidence. A valid circular alignment split should not automatically be interpreted as evidence of a complex biological alignment.

The MT-CYB target does not cross the reference origin and uses the corresponding linear mitochondrial alignment route.

![Origin-spanning D-loop read, continuous rotated alignment and canonical rCRS projection](figures/circular-alignment.svg)


### 3.4. Sequencing orientation and coordinate conventions

MiSCAN-mt processes forward and reverse sequencing orientations.

Sequence observations are represented in the canonical mitochondrial reference orientation when projected onto rCRS. For reverse-oriented chromatograms, the appropriate nucleotide complementation is applied during coordinate interpretation.

The alignment files use the zero-based, half-open coordinate convention of the Pairwise mApping Format (PAF). Position-level analytical outputs use one-based rCRS coordinates.

Chromatogram-derived measurements additionally retain trace-oriented indices. These indices should not be confused with mitochondrial reference coordinates.

In particular, Frozen v3 distinguishes the original instrument-called base index, the zero-based ABIF PLOC value and its corresponding one-based trace matrix location.

## 4. Identity/NUMT assessment

### 4.1. Purpose

The Identity/NUMT assessment describes the alignment evidence available for individual reads.

Its purpose is to characterize the relationships between mitochondrial and nuclear alignments, including cases in which one source is preferred, both sources provide competing evidence or the available information is insufficient for a clear interpretation.

The resulting classification provides a diagnostic description of observed alignment evidence.

### 4.2. Read-level evidence classes

MiSCAN-mt distinguishes nine Identity/NUMT classes.

| Class | Interpretation |
|---|---|
| `mt_only_detected` | Mitochondrial alignment evidence is reported without corresponding detected nuclear alignment evidence under the applicable classification rules. |
| `nuclear_only_detected` | Nuclear alignment evidence is reported without corresponding detected mitochondrial alignment evidence under the applicable classification rules. |
| `mitochondrial_preferred` | Comparison of the observed alignments favors mitochondrial alignment evidence. |
| `nuclear_preferred` | Comparison of the observed alignments favors nuclear alignment evidence. |
| `competitive_mt_nuclear` | Mitochondrial and nuclear alignments provide competing evidence without a sufficiently clear preference under the classification rules. |
| `complex_alignment` | The alignment structure requires a complex interpretation under the applicable rules. |
| `unmapped_both` | Neither reference provides a reported mapping under the applicable analytical conditions. |
| `too_short_to_interpret` | The read length is insufficient for the intended alignment interpretation. |
| `uncertain` | Available alignment evidence does not support a resolved classification. |

These classes are conditional on the references, alignment method and classification rules used.

For example, `mt_only_detected` does not establish that no similar nuclear sequence exists. It indicates that the nuclear alignment evidence required for another classification was not detected under the corresponding analysis conditions.

Similarly, `nuclear_preferred` indicates a preference in the observed alignment evidence rather than definitive proof that the sequenced molecule originated from the nuclear genome.

### 4.3. Relationship to analytical eligibility

Identity/NUMT classification and analytical eligibility are distinct analytical procedures.

Both use mitochondrial and nuclear alignment evidence, but they address different questions and apply their own decision rules.

Identity/NUMT classification describes individual reads. Analytical eligibility determines whether a subject–locus unit satisfies the requirements for inclusion in the sequence variant analysis.

The nine Identity/NUMT classes are therefore not directly converted into the six analytical eligibility statuses.

## 5. Subject–locus analytical eligibility

### 5.1. Unit of analysis

A subject may have multiple chromatograms generated from the same mitochondrial target region, including reads obtained in different sequencing orientations.

MiSCAN-mt defines analytical eligibility at the subject–locus level, allowing multiple reads associated with the same subject and target region to be considered together.

For example, a subject with both D-loop and MT-CYB data has two distinct subject–locus units. The eligibility decision for one locus does not automatically determine the decision for the other.

### 5.2. Eligibility assessment

Analytical eligibility evaluates the available alignment evidence, the adequacy of mitochondrial support and the consistency of the information associated with each subject–locus unit.

The distributed eligibility configuration defines the requirements and decision rules applied during this assessment.

The primary workflow distinguishes six analytical statuses.

| Status | Interpretation |
|---|---|
| `eligible_mtDNA` | The subject–locus unit satisfies the analytical eligibility requirements for mitochondrial variant analysis. |
| `excluded_nuclear_signal` | The unit is excluded because the applicable rules identify nuclear alignment evidence that is incompatible with analytical inclusion. |
| `excluded_complex_alignment` | The unit is excluded because the applicable rules identify an incompatible complex alignment structure. |
| `excluded_conflicting_reads` | The unit is excluded because the available read-level evidence satisfies the configured conflict exclusion rule. |
| `excluded_low_mt_support` | Mitochondrial alignment support does not satisfy the required analytical criteria. |
| `insufficient_information` | The available information is insufficient to establish eligibility under the applicable rules. |

The associated analytical reason provides additional information about the decision.

Eligibility is an operational inclusion decision. It does not independently establish biological sample identity, mitochondrial purity or the reliability of every nucleotide observation.

An excluded or insufficiently informative subject–locus unit must not be interpreted as carrying the mitochondrial reference sequence at the corresponding locus.

## 6. Individual read contribution

### 6.1. Why eligibility alone is insufficient

Multiple reads associated with an eligible subject–locus unit may differ in sequence quality, alignment evidence and analytical usefulness.

A subject–locus unit may satisfy the eligibility rules even when some of its individual reads do not provide sufficient mitochondrial evidence for variant calling.

MiSCAN-mt therefore applies a separate read-level contribution requirement during sequence variant analysis.

### 6.2. Contribution requirements

A read can contribute to variant calling when both of the following conditions are satisfied:

1. Its subject–locus unit is analytically eligible.
2. Its individual evidence satisfies the mitochondrial contribution requirement, represented by the `mt` read-evidence state.

The caller reconstructs individual read evidence from the corresponding mitochondrial and nuclear alignment inputs.

The contribution decision is not derived directly from the Identity/NUMT class label.

Consider the following illustrative example.

| Subject | Locus | Subject–locus eligibility | Read | Individual evidence | Contribution |
|---|---|---|---|---|---|
| Subject 01 | D-loop | Eligible | Forward | `mt` | Yes |
| Subject 01 | D-loop | Eligible | Reverse | `uncertain` | No |
| Subject 02 | D-loop | Excluded | Forward | `mt` | No |

The first subject is eligible for analysis, but only its forward read satisfies the individual contribution requirement.

The second subject is excluded at the subject–locus level. An individual read with mitochondrial evidence does not override that exclusion.

This separation prevents analytical eligibility from automatically authorizing every associated read.

### 6.3. Inconsistent eligibility and contribution evidence

An eligible subject–locus unit is expected to have at least one contributing read.

When the caller reconstructs the evidence and identifies an eligible unit without a qualifying contributor, it stops the batch and reports the inconsistency.

This behavior preserves the distinction between analytical inclusion and the availability of usable read-level evidence.

Such a condition should be investigated by examining the eligibility decisions, trimmed sequence metrics and corresponding alignment files rather than bypassing the contribution requirement.

## 7. Sequence variant analysis

### 7.1. Projection of read observations

Contributing reads are projected onto the canonical mitochondrial reference coordinate system using their alignment evidence.

The projection associates observations from the retained sequence with corresponding rCRS positions and preserves the information needed to interpret alignment structure, nucleotide identity and quality.

Sequence differences are evaluated relative to the rCRS.

Alignment gaps, inserted sequences and positions without usable nucleotide observations require interpretation distinct from ordinary single-nucleotide substitutions.

### 7.2. Reconciliation of observations

When several contributing reads cover the same reference position for a subject–locus unit, their observations must be reconciled.

MiSCAN-mt uses the available read-level evidence and the configured quality and reconciliation rules to establish subject-level position states.

The objective is not simply to identify all sequence differences reported by the aligner. It is to distinguish definitive observations from ambiguous, conflicting or insufficiently supported observations.

A position may consequently be assigned a definitive reference or variant state, a definitive deletion state, or a non-callable state reflecting the absence of adequate evidence under the applicable rules.

The analytical output retains position-level states rather than reporting variant observations alone.

### 7.3. Reference-relative interpretation

A reported sequence variant describes a difference relative to the selected mitochondrial reference.

It should not automatically be interpreted as a somatic mutation, a disease-associated alteration or a pathogenic variant.

The presence of a reference-relative difference may reflect inherited mitochondrial variation, population history or other biological and technical factors.

The absence of a reported variant is also insufficient to establish a reference state unless the position satisfies the callability requirements.

## 8. Position-specific callability

### 8.1. Definition

Callability describes whether the available evidence permits a definitive analytical state to be established at a reference position.

A subject–locus unit can be eligible for analysis while remaining non-callable at some positions.

This may occur because of incomplete coverage, insufficient sequence quality, ambiguous nucleotide observations, conflicting read evidence or other limitations identified by the applicable analytical rules.

The distributed caller distinguishes definitive reference, variant and deletion states from non-callable observations.

A non-callable position must not be counted as a reference observation.

### 8.2. Eligible and callable denominators

MiSCAN-mt distinguishes two denominators when summarizing position-level observations:

- The eligible denominator, representing the number of subject–locus units included in the analytical dataset.
- The callable denominator, representing the number of those units with a definitive analytical state at a specific reference position.

For a reference position \(p\) and a defined analytical group \(g\), let:

\[
N_{\mathrm{eligible},g}
\]

represent the number of eligible subject–locus units,

\[
N_{\mathrm{callable},g,p}
\]

represent the number of callable units at position \(p\), and

\[
K_{g,p,a}
\]

represent the number of units carrying a specified variant allele \(a\) at that position.

The relationship between the denominators is:

\[
N_{\mathrm{callable},g,p}
\leq N_{\mathrm{eligible},g}
\]

The observed variant frequency among callable units is:

\[
f_{g,p,a}
=
\frac{K_{g,p,a}}{N_{\mathrm{callable},g,p}}
\]

provided that the callable denominator is greater than zero.

The variant count, callable denominator and eligible denominator should be interpreted together.

### 8.3. Illustrative example

Consider a hypothetical group of 100 eligible subjects at a mitochondrial locus.

At a given reference position, 15 subjects carry a specified variant, 45 have a definitive reference observation and 40 are non-callable.

| Position state | Number of subjects |
|---|---:|
| Specified variant | 15 |
| Reference | 45 |
| Non-callable | 40 |
| Total eligible | 100 |
| Total callable | 60 |

Using all eligible subjects as the denominator would give:

\[
\frac{15}{100}=15\%
\]

Using the number of subjects with callable observations gives:

\[
\frac{15}{60}=25\%
\]

The number of observed variant carriers remains unchanged. The difference arises because the callable denominator excludes observations for which a definitive state cannot be established.

Treating the 40 non-callable subjects as reference observations would introduce unsupported information into the frequency calculation.

![The same 15 variant observations over 100 eligible and 60 callable subjects](figures/callability.svg)


### 8.4. Comparisons between analytical groups

Callability can vary across reference positions, loci and analytical groups.

Two groups with the same number of eligible subjects may have different numbers of callable observations at a given position.

Consequently, comparisons based only on the total number of eligible subjects can obscure differences in usable sequence coverage.

MiSCAN-mt retains position-specific denominators to make these differences explicit.

However, callable denominators do not eliminate every potential source of bias. If the probability of obtaining a callable observation differs systematically between biological groups or sequence states, the frequency among callable subjects may not provide an unbiased estimate of the underlying population frequency.

Coverage, missingness, sample selection and study design should therefore be considered during downstream statistical analysis.

## 9. Variant validation and annotation

### 9.1. Quality-based validation

The validation stage examines sequence variant observations using the configured validation and quality-related criteria.

It provides information about the sensitivity of variant observations to analytical quality requirements and supports the interpretation of the resulting calls.

In this context, validation refers to computational assessment of the available sequence evidence.

It does not constitute independent experimental confirmation of a variant.

### 9.2. Reference-based annotation

MiSCAN-mt uses the mitochondrial reference feature table and supported external annotation resources to provide additional information about sequence variants.

The distributed resources include reference-derived mitochondrial features and compact dbSNP and ClinVar snapshots.

The annotation workflow supports structural annotation and exact reference-relative variant lookups against the available resources.

MITOMAP annotation requires a compatible user-supplied snapshot. The distributed MITOMAP schema does not contain an imported annotation dataset.

A gnomAD mitochondrial snapshot is not included in the current distribution.

### 9.3. Interpretation of annotation results

An identifier or annotation retrieved from an external database provides information recorded in that resource at the corresponding snapshot date.

Database presence does not establish pathogenicity, and database absence does not establish novelty or clinical significance.

Annotation results should be interpreted with reference to the database version, matching criteria and available evidence.

The associated resource manifest records the provenance and availability of external annotation datasets.

See the [installation and reference guide](install.md) and [third-party resource notices](../THIRD_PARTY.md) for further information.

## 10. Frozen v3 chromatographic screening

### 10.1. Analytical objective

Sanger chromatograms may contain secondary fluorescence signals at nucleotide positions.

These signals can arise from mixed nucleotide populations, sequencing artifacts, background fluorescence, local sequence context and other technical or biological factors.

Frozen v3 provides a rule-based approach for screening such chromatographic signals.

Its objective is to identify events that satisfy predefined signal and quality criteria and may warrant further investigation.

The module does not independently establish molecular heteroplasmy.

### 10.2. Trace-to-reference projection

The public AB1 interface decodes the chromatogram, extracts base quality and fluorescence intensity information, applies modified Mott trimming and aligns the retained sequence to the mitochondrial reference.

Projected events are associated with canonical rCRS coordinates while retaining their original trace indices.

The analytical scope is restricted to the configured target locus.

The public screening profile uses the unique projected bases of the retained amplicon to calculate regional quality and boundary-related metrics. Screening is then applied to events within the configured target interval.

This distinction is important because the retained projected amplicon may extend beyond the target interval used for screening.

### 10.3. Chromatographic signal metrics

Frozen v3 evaluates chromatographic events using complementary information about local sequence quality, regional quality, signal intensity, background fluorescence, boundary proximity and repeat context.

| Metric | Analytical purpose |
|---|---|
| Base quality | Records the quality assigned to the original base call. |
| Local median quality | Describes sequence quality around the event. |
| Analysis-region mean quality | Describes the quality of the relevant projected read region. |
| Distance from the analysis edge | Describes proximity to the boundary of the analysis region. |
| Exact-PLOC minor-peak fraction | Measures the secondary signal relative to the two largest fluorescence intensities at the instrument-called base location. |
| Background-to-minor ratio | Relates local background fluorescence to the secondary signal intensity. |
| Repeat-region status | Identifies local sequence contexts satisfying the configured repeat definition. |

The two highest fluorescence intensities at the exact instrument-called peak location are used to calculate the minor-peak fraction:

\[
f_{\mathrm{minor}}
=
\frac{H_{\mathrm{minor}}}
{H_{\mathrm{major}}+H_{\mathrm{minor}}}
\]

where \(H_{\mathrm{major}}\) and \(H_{\mathrm{minor}}\) represent the highest and second-highest channel intensities at the same trace location.

This quantity describes the relative intensity of the observed chromatographic signals. It should not be interpreted as a direct estimate of the proportion of mitochondrial DNA molecules carrying a particular allele.

Detailed metric definitions and input requirements are provided in the [Frozen v3 screening guide](frozen-v3.md).

### 10.4. Screening evaluability

Before a chromatographic event can be interpreted, the necessary scope and metric information must be available and satisfy the applicable evaluability requirements.

An event that cannot be evaluated should not be treated as an evaluated negative observation.

Frozen v3 records the information needed to distinguish non-evaluable events, events that do not satisfy the signal rules and events that satisfy the candidate or high-confidence criteria.

The screening output uses the field `callable` to represent chromatographic evaluability.

This field has a different analytical meaning from the position-specific callability used by the sequence variant caller.

### 10.5. Candidate and high-confidence tiers

Frozen v3 uses two nested screening tiers.

**Candidate tier**

An event satisfies the candidate screening rules and represents a chromatographic signal of potential interest.

**High-confidence tier**

An event satisfies the candidate requirements together with the additional criteria defining the more restrictive screening tier.

High-confidence events are therefore a subset of candidate events.

Neither tier represents a calibrated probability that a molecular variant is present. The term high-confidence refers to satisfaction of the more restrictive chromatographic screening rules.

### 10.6. Locked operating point

The distributed Frozen v3 workflow uses the locked V2_154 configuration.

The configuration defines the operating rules used to evaluate and classify chromatographic events. Its identifier and checksum support the traceability of screening decisions.

The public interface does not optimize these rules for individual input datasets.

The analytical scope of the public AB1 profile differs from the study-specific windows used during the historical external evaluations. Results from those evaluations should not automatically be transferred to every new analytical scope or input dataset.

### 10.7. Independence from NUMT-aware variant analysis

Frozen v3 does not require a nuclear alignment, a subject–locus eligibility table or the position-specific callability outputs of the variant caller.

A chromatogram may therefore be evaluated by Frozen v3 independently of its eligibility for sequence variant analysis.

This independence enables direct chromatographic investigation but also imposes an important interpretative limitation: a candidate or high-confidence signal is not automatically established as mitochondrial rather than nuclear in origin.

When both analytical routes are used, their outputs should be interpreted jointly while preserving the distinct meanings of their decisions.

## 11. Scientific evaluation and technical verification

MiSCAN-mt has been evaluated using complementary experimental designs addressing different components of the methodology.

| Evaluation | Principal objective |
|---|---|
| Synthetic SNV benchmark | Assess recovery of variants within the defined qualified synthetic truth set. |
| Synthetic callability benchmark | Assess position-specific callability under controlled sequence and alignment conditions. |
| Identity/NUMT benchmark | Examine alignment classifications against an independently constructed operational reference. |
| Decision impact assessment | Examine how differences in alignment evidence affect analytical decisions and read contribution. |
| NUMT–callability ablation | Separate the effects of nuclear alignment evidence and callable denominator handling. |
| PHFinder evaluation | Examine chromatographic screening against published events and associated trace evidence. |
| Castillo et al. evaluation | Examine screening in an external mitochondrial base-editing dataset. |
| Tracy comparison | Compare selected chromatographic screening outcomes within defined evaluation scopes. |
| Software verification | Examine deployment, interface behavior and concordance with historical processing. |

These evaluations address different forms of evidence and should not be treated as interchangeable estimates of overall software accuracy.

The synthetic benchmarks provide controlled analytical conditions. The Identity/NUMT reference describes operational alignment evidence rather than independently established molecular origin. External chromatogram evaluations provide complementary information about screening behavior but do not establish exhaustive molecular truth at every evaluated position.

The public Frozen v3 AB1 interface has additionally undergone targeted end-to-end technical verification using four internal human mitochondrial chromatograms covering both supported loci and both sequencing orientations, including two origin-spanning D-loop traces.

This verification established concordance with the corresponding historical processing within the compared events and fields. It did not constitute an independent biological validation study.

The scientific reproducibility companion documents the evaluation datasets, archived evidence, available results and scope of reproduction.

See the [scientific reproducibility guide](reproducibility.md).

## 12. Scope of interpretation

MiSCAN-mt is designed as research software for mitochondrial DNA analysis from Sanger sequencing data within its supported analytical configuration.

Its methodology distinguishes several levels of evidence:

| Analytical concept | What it establishes | What it does not establish |
|---|---|---|
| Sequence quality | Information about the reliability of called bases | Biological sequence origin |
| Identity/NUMT class | A description of observed alignment evidence | Definitive molecular origin |
| Analytical eligibility | Whether a subject–locus unit satisfies the configured inclusion rules | Reliability of every associated read or position |
| Read contribution | Whether an individual read can contribute to variant calling | Callability of every covered position |
| Position callability | Whether a definitive analytical state can be established | Absence of all biological or sampling biases |
| Variant call | A supported reference-relative sequence difference | Pathogenicity, somatic origin or clinical significance |
| Candidate signal | Satisfaction of candidate chromatographic screening rules | Confirmed molecular heteroplasmy |
| High-confidence signal | Satisfaction of more restrictive chromatographic criteria | Molecular confirmation or a calibrated probability of heteroplasmy |

These distinctions are fundamental to the interpretation of MiSCAN-mt outputs.

The current distribution supports the configured human mitochondrial D-loop and MT-CYB regions. Its evaluations do not establish whole-mitochondrial-genome performance, universal NUMT detection sensitivity or clinical diagnostic validity.

Independent experimental and biological evidence remains necessary when drawing molecular or clinical conclusions from the reported observations.

## Further reading

- [Software overview](../README.md)
- [Installation and reference preparation](install.md)
- [Analyze your AB1 files](analyze.md)
- [Frozen v3 chromatographic screening](frozen-v3.md)
- [Outputs and troubleshooting](outputs.md)
- [Scientific reproducibility companion](reproducibility.md)