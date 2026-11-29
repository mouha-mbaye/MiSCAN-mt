# Prepared MT-CYB example

This example provides a minimal, reproducible demonstration of the MiSCAN-mt variant-calling interface using prepared synthetic mitochondrial sequencing inputs.

It illustrates subject–locus eligibility, individual read contribution, reference-relative SNV calling and position-specific callability.

No patient chromatograms or individual clinical data are used.

## 1. What this example demonstrates

The example begins from prepared analytical inputs.

It does not require AB1 decoding, sequence trimming, new mitochondrial or nuclear alignment generation, or preparation of a nuclear reference index.

Instead, it uses archived alignment evidence and an established subject–locus eligibility decision to demonstrate the downstream variant-calling interface.

## 2. Input provenance

The example is derived from the project-generated synthetic read `READ_C03_001_01` from the archived circular A/B experiment.

The retained sequence and associated quality values originate from the corresponding sealed trimming table.

The mitochondrial and nuclear PAF records originate from the archived alignments of the same synthetic read.

The subject–locus eligibility decision originates from the native-control arm of the final NUMT–callability ablation.

The distributed example uses generic subject and read identifiers while retaining the relevant alignment fields and tags.

These resources are prepared synthetic analytical inputs rather than newly generated biological observations.

## 3. Example files

| File | Purpose |
|---|---|
| `metrics.tsv` | Prepared trimmed sequence and quality information |
| `mt.paf` | Archived mitochondrial alignment evidence |
| `nuclear.paf` | Archived nuclear alignment evidence |
| `eligibility.tsv` | Established subject–locus analytical eligibility |
| `run.sh` | Example execution and expected-output checks |

The example uses the mitochondrial reference, target definitions and analytical configurations distributed with MiSCAN-mt.

## 4. Run the example

Follow the [installation guide](../../docs/install.md) to prepare a compatible Apptainer environment.

From the MiSCAN-mt repository root, define the absolute path to the verified container image.

```bash
IMAGE="/absolute/path/to/miscan-mt-1.0.0.sif"
```

Replace the illustrative path with the actual image location.

Create a fresh execution directory:

```bash
run=$(mktemp -d)
```

Execute the example:

```bash
apptainer exec --cleanenv --no-mount home \
  --bind "$PWD:$PWD,$run:$run" \
  --pwd "$PWD" "$IMAGE" \
  bash examples/prealigned/run.sh "$run/variant-calling"
```

The script checks the supplied PAF structure, executes the variant caller and verifies the expected SNV and full MT-CYB position domain.

Use a fresh output destination for each independent execution.

## 5. Expected results

The verified execution produced one eligible subject–locus unit and one definitive single-nucleotide variant:

`m.15664C>T`

The caller reports all 1,141 reference positions of the configured MT-CYB locus.

| Position state | Expected count |
|---|---:|
| `reference` | 587 |
| `variant` | 1 |
| `not_callable` | 553 |
| Total | 1,141 |

The definitive reference and variant states account for 588 callable positions.

The remaining 553 positions are non-callable under the applicable analytical requirements.

They are retained in the position-level output and should not be interpreted as reference observations.

## 6. Inspect the results

The output directory is:

```text
$run/variant-calling/
```

The principal files for this demonstration are:

| File | What to inspect |
|---|---|
| `subject_variants.tsv` | The reported reference-relative SNV |
| `subject_position_calls.tsv` | Reference, variant and non-callable position states |
| `position_callability_summary.tsv` | Position-specific eligible and callable denominators |
| `position_variant_summary.tsv` | Variant counts and corresponding callable frequencies |
| `read_position_observations.tsv` | Read-level evidence underlying subject-position states |

See the [output interpretation guide](../../docs/outputs.md) for additional information.

## 7. Execution warning

The verified execution emitted a warning from `dplyr::summarise()` associated with a `min()` operation on an empty observation group.

The expected SNV and position-state counts were established from the generated TSV outputs.

The warning did not prevent the required outputs or expected-result checks from being established for this example.

Inspect the actual execution messages and output files when running the example in a new environment.

Unexpected warnings, failures or differences in output counts should be investigated rather than automatically disregarded.

## 8. Scope of the demonstration

This prepared-input example verifies a selected downstream analytical pathway.

It does not exercise:

- Raw AB1 chromatogram decoding.
- Sequence trimming.
- New mitochondrial or nuclear alignment generation.
- Independent derivation of subject–locus eligibility.
- The complete variant validation and annotation workflow.
- Frozen v3 chromatographic screening.
- The optional Nextflow wrapper.
- Full historical benchmark re-execution.

For raw chromatogram analysis, see the [AB1 analysis guide](../../docs/analyze.md).

For chromatographic screening, see the [Frozen v3 guide](../../docs/frozen-v3.md).

For methodological evaluations and verified scientific recalculations, see the [scientific reproducibility guide](../../docs/reproducibility.md).