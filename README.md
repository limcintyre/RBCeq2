<table>
  <tr>
    <td>
      <h1>RBCeq2: blood group allele inference</h1>
    </td>
    <td align="right">
      <img src="images/Lifeblood-R_Primary_Keyline_RGB.jpg" alt="Lifeblood Logo" width="150">
    </td>
  </tr>
</table>

> [!WARNING]
> NOT FOR CLINICAL USE

## Version v2.4.5

RBCeq2 infers blood-group genotypes and phenotypes from supplied variant calls using
the curated ISBT allele definitions distributed with the package. Deterministic
rules select and exclude candidate alleles and pairs; `--debug` records the evidence
and named exclusions behind the result.

## Install and run

Python 3.12 or newer is required.

```bash
python -m pip install rbceq2==2.4.5
rbceq2 --version
rbceq2 --vcf sample.vcf.gz --out result --reference_genome GRCh38 --debug
```

Supply `GRCh37` or `GRCh38` to match the input coordinates. A single-sample VCF,
multi-sample VCF, or directory of separate `.vcf`/`.vcf.gz` files can be supplied.
Both ordinary gzip and uncompressed VCF input are read. For a directory:

```bash
rbceq2 --vcf samples/ --out cohort --reference_genome GRCh38 --processes 4 --debug
```

Use `rbceq2 --help` for all current options. Useful switches include:

| Option | Purpose |
|---|---|
| `--phased` | Use genotype phasing and phase-set information where available. |
| `--RH` | Include RHD/RHCE for the supported inputs described below. |
| `--HPAs` | Include human platelet antigen results. |
| `--no_filter` | Disable FILTER-based allele exclusion; inference checks still apply. |
| `--strict` | Refuse unsupported reference fallback at explicitly missing defining genotypes in VCF or gVCF. |
| `--validate` | Run additional VCF format checks. Basic input checks always run. |
| `--PDFs` | Generate per-sample PDF reports. |
| `--unused_variants` | Also write `result_unused_variants.tsv`, described under Outputs. Off by default. |
| `--min_size` | Smallest indel or structural row, in bp, read for matching by position and length; default 10. |
| `--processes` | Worker processes; default 1. Large input loading also uses memory. |

## Input contract

Provide genotyped VCF or gVCF calls from an upstream caller, with its calling and
coverage QC completed. From v2.4.5 the tool handles unspecified ALT placeholders
such as `<NON_REF>`/`<*>` and projects reference/no-call blocks onto database loci.
This does not establish coverage outside the supplied records or make different
callers' outputs equivalent. See the strict-mode limitations below. Releases before
v2.4.5 do not include this native gVCF handling; use the caller's final genotyped
VCF with those.

GT must be the first FORMAT key when the row is used for inference. Called indices
must refer to REF (`0`) or an ALT declared by that row. Missing alleles use `.`.
Supported GT spellings use `/` or `|` between canonical integer indices; initial
phasing separators and leading-zero indices are explicitly unsupported.

Small-variant multiallelic records are processed into per-ALT calls internally.
Some reference-containing multiallelic configurations can remain partially
unresolved. Inspect `Undetermined` results and normalize such sites upstream where
appropriate. Mixed symbolic structural/small-variant records need caller-specific
assessment and are not a general supported input route.


### Chromosome copies and gene copies

These are different statements and lead to different output shapes:

- A valid called haploid GT outside PAR on X/Y supplies per-sample evidence for one
  chromosome in that region.
- Gene copy number can be read from GT ploidy only when the upstream caller
  explicitly uses that convention.

Called structural deletions are evaluated against the curated database and can
constrain which chromosome carries an overlapping allele. The deletion's presence
and the gene-copy interpretation inferred from GT are kept distinct.

### RHD and RHCE

Use `--RH` for long-read VCFs with structural-variant information, or for callers
that explicitly encode RH gene copy number as GT ploidy. Ordinary short-read
variant calls without either source of information are unsupported for RH
inference because of the similarity between RHD and RHCE.

The structural rows of any file are matched as described under
Structural-variant selection: deletion and duplication rows, breakend rows, and
the losses and gains a file states from depth alone. A short-read file run with
`--RH` therefore reports the RHD and RHCE events its structural rows state. That
does not make it a supported input for RH. The small variants called inside the
two genes from short reads remain unreliable, and so does a result built on them.

Compatibility depends on the caller's stated encoding convention. Synthetic
examples establish the software's behavior; they do not establish compatibility
with every caller.

### Structural-variant selection

Structural rows are matched to allele definitions for the selected
`--reference_genome` by kind, position and length. A duplication and an insertion
are one kind. A definition under 30 bp is matched only by a row at the same position
and of the same length. A larger definition is matched by a row whose start is within
twice the definition's size, and never more than 300 bp, and whose length is within
0.2 x its size; or by a row written in a recorded form of that definition
(`resources/sv_forms.tsv`). A row matched to several definitions is kept for the
closest.

The database gives most large events as a position and a size, set at the resolution
of exons. A definition written that way, as a deletion or a duplication, that has no
recorded form has not been observed, and is also matched by a best guess: a deletion
or duplication row that holds exactly the coding exons the definition holds
(`resources/coding_exons.tsv`) and whose length is within 0.2 x its size. The debug
record marks such a match `best_guess_exons`. A definition with a recorded form is
matched from its position and its forms alone.

A row that states a loss or a gain from depth alone cannot state bases, so it is
matched in the same way to a deletion of 30 bp or more that the database spells out
base for base and that has no recorded form. Some of those definitions hold the same
coding exons at nearly the same size. The row is then kept for the nearest in length,
and the debug record names the others after `also_fits=`: the row supports that group
of alleles and not one of them over the rest.

An exchange between RHD and RHCE, where a stretch of one gene is replaced by the
facing stretch of the other, is written by a file as breakend rows and not as a row
of its own. The junctions those rows state between the two genes are assembled into
exchanges of two junctions each: one where the receiving gene stops and one where it
resumes. Junctions that fit a recorded exchange (two `BND` lines of
`resources/sv_forms.tsv`, one for each token) are paired first, then junctions that
share an `EVENT` id, then junctions that have one possible partner each. Junctions
are never paired by distance, and a junction with a choice of partners is paired
with none. An exchange is matched to the pair of definitions that states it: through
the recorded lines where the pair has them, otherwise by a best guess, the coding
exons replaced and the coding exons given, with no test of length. Both tokens of
the pair are then entered with one genotype, or neither is. Rows that call different
alleles are refused; the phase is kept only where every row of the exchange is
phased alike in one phase set; and the FILTER is `PASS` only when every row is. The
stretch an exchange replaces is not treated as deleted, although one of its two
tokens is written as a deletion: a variant inside the stretch keeps the copies its
own row states, and no phase is inferred for the exchange from the variants inside
it. With `--debug`, every exchange built and every junction left unpaired is
recorded, matched or not.

A row may say what it was called from (`SVCLAIM`): where sequence is joined, how
depth changes, or both. A row that claims depth alone states a loss or a gain of
copies and has no breakpoints; its edges are where the depth changes. Whatever type
it is given, it is never compared with a definition's position. It is matched
through a depth shape recorded for the definition (a `LOSS` or `GAIN` line of
`resources/sv_forms.tsv`), where its start, its end and its length are each within
300 bp of the line's ranges; or, for a definition with no recorded form, by the
best guess above, a loss to a deletion and a gain to a duplication. A row that
claims a junction, alone or with depth, is read as the deletion or duplication its
ALT names and is matched like any other such row. A gain from depth alone that
leaves an allele uncalled (`./1`) and states exactly one copy more than its
genotype has alleles has that copy on one chromosome, and its uncalled allele is
read as the reference.

A loss written as several rows is read as one loss. Two or more loss rows from
depth alone that follow one another, none overlapping the one before, are matched
together to a recorded loss shape where the first start and the last end are each
within 300 bp of the line's ranges and the rows cover at least 0.8 of its length. A
gain row between two of them does not end the run. The run is read with the fewest
copies lost on any of its rows and carries every FILTER value its rows carry. Rows
that together fit no recorded shape are each read on their own. Where one row of a
run is also matched alone, by the best guess above, and has fewer copies lost than
the two readings ask of it, the run is entered and the guess is not.

A stretch of one gene replaced by a stretch of another is also read from depth, as
a loss in one gene with a gain in the other. A loss and a gain are matched to the
pair of definitions that states the replacement when the loss holds exactly the
coding exons the pair's deletion holds, and the gain holds at least the coding
exons its insertion or duplication holds and none of another gene. No position or
length is compared. The replacement is present as many times as the smaller of the
copies lost and the extra copies gained. Its genotype is phased only where both
rows are phased in one phase set and call their alternate alleles at the same
places, and its FILTER is `PASS` only when both rows are. A row that is in two such
matches enters neither, and half of a pair is never entered from one depth row.
Where the junctions and the depth rows of one file name the same pair, it is
entered once, from the junctions; the sample is refused if the two give different
genotypes. A loss row that fits a recorded loss shape of a single definition and,
with a gain, a pair of definitions gives its lost copies to the pair first, since a
deletion writes no gain. The copies it has lost beyond those are read as the single
definition, unphased; where none is left, the row alone enters nothing. A loss row
that fits a recorded loss shape alone and is one of a run of loss rows that fits a
longer shape gives its lost copies to the run first, since a deletion that ends at
the row writes no loss beside it. The copies left are read as the row alone, and
are added to the run's where both are shapes of one definition. A row of the run
that alone fits, by its coding exons, a definition never observed is entered for it
with the copies the run leaves, and not at all where none is left. A run of loss rows
whose rows are all rows of a longer run that fits another shape is read the same
way, the longer run first. Two runs that overlap, neither inside the other, are
both left out where a row they share has lost too few copies for both. A run of
loss rows takes its copies before a pair of definitions whose loss is one of its
rows: the pair is entered with the copies the run leaves that row, and is not
entered where none is left.

A whole-gene RHD deletion on one chromosome beside a stretch of RHD given to RHCE
on the other writes no gain in depth: the deletion takes the copy the exchange
adds. The loss rows at RHD leave the stretch out, and RHCE has a loss over the
stretch replaced. Loss rows at RHD that begin at the start of a recorded shape of
the deletion, or end at its end, are read as the deletion where a loss at RHCE
holds the coding exon of the same number for every RHD coding exon they leave out;
RHD exon 10 need be held by neither. The deletion has the fewest copies lost on any
of its RHD rows, a row whose exons a loss at RHCE holds being counted first with
the copies lost there, up to the most on any other row. It carries the FILTER
values of the RHCE loss only where it is read through that loss. The RHCE loss and
the stretch of RHD left out, or with fewer copies lost, are then matched to a pair
of definitions as a loss and a gain are; where no pair is defined nothing is
entered for the exchange.

Where a typed row and a depth row are matched to one definition and the sample
calls an alternate allele on both, the typed row is the evidence, since it has the
breakpoints. The depth row must give the same genotype, an allele it leaves
uncalled agreeing with either call; the sample is refused where it does not.

With `--debug`, every row entered is recorded with how it was matched
(`matched_by`). What is read and enters nothing is recorded too: a loss and a gain
that match no pair, a run of loss rows left out, a row whose lost copies a pair
or a run takes, and every other row on which the sample calls an alternate allele
that holds a coding exon and is matched to no definition.

### FILTER and missing data

By default, `PASS` and absent filtering (`.` or empty) do not exclude an allele.
Other FILTER values are classified: recognized values unrelated to call correctness
can be retained; call-correctness failures and unrecognized values can exclude.
Unrecognized values are named in warnings. `--no_filter` bypasses this FILTER-based
exclusion, while genotype validity and inference rules remain active.

A gVCF reference block is read for its genotype and its FILTER value only. Its
depth and genotype quality decide nothing: a `0/0` block is a reference call
however little is behind it, so a position the caller could not call must be
written as a missing genotype. If a reference block carries a FILTER value that
would exclude a variant call, it does not establish reference at the database loci
it covers and is read there as a no-call; `PASS`, absent filtering and values
unrelated to call correctness leave it a reference call. `--no_filter` bypasses
this too.

A no-call such as `.`, `./.`, or a partial missing GT becomes `NO_DATA` and alleles
requiring that uncalled variant are excluded by name. All nonmissing indices must
still be valid for the row. The no-call summary lists the affected loci and the
number of samples with a no-call at each. Read the genotype table for each
sample’s reported result.

**A reference output does not establish sequencing coverage.** Missing records can
lead to reference defaults, and a no-call can still reach a reference fallback when
no candidate remains. Inspect the debug evidence and exclusions; a fallback is not
a measured homozygous-reference call.

The `--strict` option is new in v2.4.5. It applies to ordinary VCF and gVCF
input. Its defensible meaning
is **"reference is not established by this input"**; it does not establish that an
assay failed or that there were no reads.

Explicit missing genotypes remain `NO_DATA` in both modes and do not generate
`_ref` tokens. With `--strict`, a reference slot that depends on an explicitly
missing genotype at a required defining site becomes `Undetermined`;
independently supported slots are retained. This rule remains active with
`--no_filter`.

**Strict mode warns where the evidence it accepted is thin or incomplete.** Two
warnings are logged, each once per sample and blood group with a count of database
loci; the loci themselves are in the debug log. Neither changes a result.

- Reference taken from a gVCF reference block with depth under 5 or genotype
  quality under 5. The block is still read as a measured reference call.
- Database loci that the input leaves uncalled and that led to no refusal. Strict
  mode refuses a reference slot only where the reference allele itself depends on
  an uncalled locus. At another uncalled locus, the input cannot establish
  whether the sample carries an allele defined there. The reported genotype
  uses the remaining evidence.

**Missing genotypes have different possible origins.** A cohort merge can insert
`./.` when a sample's input file has no record at a site. Such an entry does not
prove that the site was assayed and the assay failed. A native gVCF can also report
`./.` despite nonzero depth. Strict mode does not distinguish these origins; it
uses the missing genotype in the supplied input. A missing genotype is not a
measured homozygous-reference call (`0/0`). Check the input's calling and merging
history before interpreting strict refusals.

**Absent-row reference synthesis is unchanged, including in strict mode.** An
omitted site in a variant-only single-sample VCF can still generate `_ref` tokens
under the existing rules. A covering gVCF block supplies evidence even without a
row starting at the exact locus; a no-call block is therefore explicit missing
evidence. Strict mode does not infer coverage gaps from absent records and is not
a guarantee that every reported reference allele was measured.

## Outputs and interpretation

With `--out result`, the main outputs are:

- `result_geno.tsv`
- `result_pheno_numeric.tsv`
- `result_pheno_alphanumeric.tsv`
- `result_<run UUID>_log.txt`

The first TSV column identifies the sample; its heading contains the run UUID.
Cohort input uses the VCF sample names. Single-file and directory input uses the
filename with its final suffix removed, so `sample.vcf.gz` is named `sample.vcf`.

| Slot value | Meaning |
|---|---|
| A named allele | The selected database allele. |
| `-` | No second chromosome slot in the inferred single-copy region. |
| An absent-gene subtype, e.g. `RHAG*01N` | The database's designation for a missing gene copy without naming a specific breakpoint-defined allele. |
| `Novel_gene_deletion` | A missing gene copy for which no applicable database absence subtype is available. GT-based use depends on the caller convention above. |
| `Undetermined` | An allele slot that could not be named. Both slots can be undetermined when the blood group cannot be interpreted. |

`allele/Undetermined` retains one resolved slot. `Undetermined/Undetermined` can
represent a whole-group refusal; it does not establish the physical copy count.
Neither is a database allele.

Genotype alternatives are comma-separated. Phenotype alternatives are listed
independently and can be deduplicated, so entries must not be joined by position
between files. A slash can be part of a phenotype name.

### Unused variants table

`--unused_variants` adds `result_unused_variants.tsv`, with the rows and columns of
the genotype table. A cell lists the variants the sample was called with at that
blood group's database positions that the result did not use, comma-separated, in
the order of the `Vars_unused` section of the `--debug` log:

`1:42830901_C_T : c.219C>T : Heterozygous : PASS`

The fields are the variant (a long allele is shown as type and length), its coding
annotation, its zygosity and its FILTER value. `(None)` means the database has no
coding annotation for that exact change. A comma inside a FILTER value is written
`%2C`. Positions the caller left uncalled are not listed; see the no-call summary,
the strict warnings and the debug log for those. Reference tokens (`_ref`), which
the debug log lists in that section, are not listed either: they state the
reference at a position, not a variant. An empty cell means no called variant went
unused, not that every position was called. The table does not need `--debug` and
does not change the other three tables.

Malformed retained GTs fail the affected sample and are reported with a named error;
the other samples in a cohort or directory can continue. Shared header/FORMAT
problems can prevent loading an input file. A nonzero process exit and the log must
be reviewed even when some result files were written.

### PDF reports

`--PDFs` writes reports to `<output prefix>_PDFs/`. Each report preserves the exact
sample identity used in the TSVs, including suffixes and letter case. 

## Database v2.5.2

The packaged [db.tsv](https://github.com/limcintyre/RBCeq2/blob/v2.4.5/src/rbceq2/resources/db.tsv) is the source of allele definitions
used by inference. It is curated against ISBT definitions and includes explicit
modelling and nomenclature choices. Package and database versions are reported
separately by `--version`.

## Documentation and reporting issues

This README describes the v2.4.5 input and output contract. Longer PDF worked
examples attached to earlier releases are historical and may describe earlier
behavior; use the version-matched contract here when interpreting current output.

When reporting an issue, include the package/database versions, genome build,
command, and the complete affected sample/blood-group debug block where shareable.
State the caller and its genotype/copy-number convention. Expected answers can
require biological adjudication; a successful run or agreement with stored gold
does not establish clinical validity.
