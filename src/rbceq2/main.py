#!/usr/bin/env python3

import argparse
import sys
from collections import defaultdict
from dataclasses import dataclass
from functools import partial
from multiprocessing import Pool
from pathlib import Path
from traceback import format_exc
from typing import Callable
import pandas as pd
from icecream import ic
from loguru import logger
from typing import Mapping

import rbceq2.core_logic.co_existing as co
import rbceq2.core_logic.data_procesing as dp
import rbceq2.filters.geno as filt
import rbceq2.filters.phased as filt_phase
import rbceq2.filters.knops as filt_co
import rbceq2.phenotype.choose_pheno as ph
from rbceq2.core_logic.constants import (
    PhenoType,
    DB_VERSION,
    UNDETERMINED_PHENOTYPE,
    UNDETERMINED_SLOT,
    VERSION,
)
from rbceq2.core_logic.utils import (
    BeyondLogicError,
    Zygosity,
    compose,
    get_allele_relationships,
)
from rbceq2.db.db import (
    Db,
    prepare_db,
    DbDataConsistencyChecker,
    build_antigen_map_for_checks,
)
from rbceq2.IO.PDF_reports import generate_all_reports
from rbceq2.IO.record_data import (
    check_VCF,
    configure_logging,
    log_validation,
    record_filtered_data,
    report_no_call_summary,
    save_df,
    stamps,
    unused_variants_row,
)
from rbceq2.IO.vcf import (
    VCF,
    PloidyScan,
    filter_VCF_to_BG_variants,
    read_vcf,
    check_if_multi_sample_vcf,
    split_vcf_to_dfs,
    build_intervals,
)

from rbceq2.core_logic.large_variants import (
    ExchangeMatch,
    LossAndGainMatch,
    LossBesideDeletionMatch,
    SvReader,
    claim_of,
    copies_lost,
    deletions_beside_exchanges,
    describe_depth_row,
    describe_exons,
    describe_join,
    describe_row,
    describe_run,
    exchanges_of_file,
    filter_of_rows,
    genotype_of_gain,
    guesses_given_up_for_runs,
    load_coding_exons,
    load_db_defs,
    load_forms,
    losses_and_gains_of_file,
    pair_defs,
    pairs_beside_runs,
    read_windows,
    rows_alone_beside_pairs,
    rows_alone_inside_runs,
    rows_matched_to_nothing,
    runs_beside_pairs,
    runs_short_of_copies,
    SvMatcher,
    select_best_per_vcf,
)


def parse_args(args: list[str]) -> argparse.Namespace:
    """Parse command-line options for blood-group allele inference.

    Args:
        args (list[str]): Command-line arguments excluding the program name.

    Returns:
        argparse.Namespace: Parsed inference and output options.
    """
    parser = argparse.ArgumentParser(
        description="Calls ISBT defined alleles from VCF/s. NOT FOR CLINICAL USE",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        usage="rbceq2 --vcf input.vcf.gz --out result --reference_genome GRCh38 [options]",
    )
    version_str = f"%(prog)s {VERSION} (DB: {DB_VERSION})"

    parser.add_argument(
        "-v",
        "--version",
        action="version",
        version=version_str,
        help="Show program's version number and exit.",
    )
    parser.add_argument(
        "--vcf",
        type=lambda p: Path(p).absolute(),
        help=(
            "Path to VCF file/s. Give a folder if you want to pass multiple "
            "separate files (file names must end in .vcf or .vcf.gz), or "
            "alternatively give a file if using a multi-sample VCF."
        ),
    )
    parser.add_argument(
        "--out", type=lambda p: Path(p).absolute(), help="Prefix for output files"
    )
    parser.add_argument(
        "--no_filter",
        action="store_true",
        help="Disable FILTER-based allele exclusion; other inference checks still apply",
        default=False,
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        default=False,
        help=(
            "Refuse reference fallback at explicitly missing defining genotypes "
            "in VCF or gVCF; absent-row reference defaults remain unchanged"
        ),
    )
    parser.add_argument(
        "--processes",
        type=int,
        help=(
            "Number of processes. I.e., how many CPUs are available? ~1GB RAM required "
            "per process"
        ),
        default=1,
    )
    parser.add_argument(
        "--reference_genome",
        type=str,
        help=("GRCh37/8"),
        choices=["GRCh37", "GRCh38"],
        required=True,
    )
    parser.add_argument(
        "--phased",
        action="store_true",
        help="Use phase information",
        default=False,
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Enable debug logging. If not set, logging will be at info level.",
        default=False,
    )
    parser.add_argument(
        "--validate",
        action="store_true",
        help="Run extra VCF format checks; basic input checks always run",
        default=False,
    )
    parser.add_argument(
        "--PDFs",
        action="store_true",
        help="Generate a per sample PDF report",
        default=False,
    )
    parser.add_argument(
        "--HPAs",
        action="store_true",
        help="Generate results for HPA",
        default=False,
    )
    parser.add_argument(
        "--min_size",
        type=int,
        help=(
            "Smallest indel or structural row, in bp, read for matching by "
            "position and length; default 10."
        ),
        default=10,
    )
    parser.add_argument(
        "--RH",
        action="store_true",
        help=(
            "Generate RHD and RHCE results for long-read VCFs with structural "
            "variant information, or callers explicitly encoding RH gene copy number "
            "as GT ploidy. Ordinary short-read variant calls without either source "
            "of information are unsupported for RH inference. The structural rows "
            "of any file are matched, losses and gains stated from depth alone "
            "included; small-variant calls from short reads remain unsupported "
            "for RH."
        ),
        default=False,
    )
    parser.add_argument(
        "--unused_variants",
        action="store_true",
        help=(
            "Write a fourth table, <out>_unused_variants.tsv: per sample and blood "
            "group, the called variants at database positions that were not used"
        ),
        default=False,
    )

    return parser.parse_args(args)


def main():
    ic("Running RBCeq2...")
    ic('NOT FOR CLINICAL USE')
    start = pd.Timestamp.now()
    args = parse_args(sys.argv[1:])
    exclude = []
    if not args.RH:
        exclude += ["RHD", "RHCE"]
    if not args.HPAs:
        exclude += [f"HPA{i}" for i in range(50)]
    UUID = configure_logging(args)

    logger.debug("Logger configured for debug mode.")
    logger.info("Application started.")

    logger.info("Preparing database DataFrame...")
    db_df = prepare_db()
    logger.info("Database DataFrame prepared.")

    DbDataConsistencyChecker.run_all_checks(df=db_df)

    logger.info("Consistency checks passed. Initializing Db object...")
    db = Db(ref=args.reference_genome, df=db_df)
    logger.info("Db object initialized.")

    # A forms file or a coding exons file that cannot be read exactly stops the
    # run here, before any sample, and not once per sample.
    load_forms(
        load_db_defs(db.df, svtoken_col=args.reference_genome), args.reference_genome
    )
    load_coding_exons(args.reference_genome)

    # Only a cohort read in main can be scanned here; the per file path scans its own
    # file inside find_hits, where it is already reading it.
    haploid_by_sample: dict[str, frozenset[str]] = {}
    if args.vcf.is_dir():
        patterns = ["*.vcf", "*.vcf.gz"]
        vcfs = [file for pattern in patterns for file in args.vcf.glob(pattern)]
        logger.info(f"{len(vcfs)} single sample VCF/s passed")
        if args.validate:
            with Pool(processes=int(args.processes)) as pool:
                for result_valid, file_name in pool.imap_unordered(
                    check_VCF, list(vcfs)
                ):
                    log_validation(result_valid, file_name)
    else:
        if args.validate:
            result_valid, file_name = check_VCF(args.vcf)
            log_validation(result_valid, file_name)
        actually_multi_vcf = check_if_multi_sample_vcf(args.vcf)
        if actually_multi_vcf:
            intervals = build_intervals(db_df, args.reference_genome)
            # Read once, and take the constitutional ploidy evidence on the way past -
            # the read filter is about to discard the rows carrying it. See PloidyScan.
            ploidy_scan = PloidyScan(args.reference_genome)
            near_definitions = read_windows(
                load_db_defs(db.df, svtoken_col=args.reference_genome),
                args.min_size,
            )
            multi_vcf = read_vcf(
                str(args.vcf), intervals, db.unique_variants, ploidy_scan,
                args.min_size, near_definitions,
            )
            haploid_by_sample = {
                sample: frozenset(chroms)
                for sample, chroms in ploidy_scan.haploid_chroms.items()
            }
            logger.info("Multi sample VCF passed")
            filtered_multi_vcf = filter_VCF_to_BG_variants(
                multi_vcf, db.unique_variants, near_definitions
            )
            vcfs = split_vcf_to_dfs(filtered_multi_vcf)
            time_str = stamps(start)
            logger.info(f"VCFs loaded in {time_str}")
            print(f"VCFs loaded in {time_str}")
        else:
            logger.info("1 single sample VCF passed")
            vcfs = [args.vcf]
    mapping = build_antigen_map_for_checks(db_df)

    all_alleles = defaultdict(list)
    for a in db.make_alleles():
        all_alleles[a.blood_group].append(a)
    allele_relationships = get_allele_relationships(all_alleles, int(args.processes))
    dfs_geno = {}
    dfs_pheno_numeric = {}
    dfs_pheno_alphanumeric = {}
    # Filled only with --unused_variants; the three tables above never read it.
    dfs_unused = {}
    # (blood group, variant) -> samples where the caller made no call there
    no_calls: dict[tuple[str, str], set[str]] = defaultdict(set)
    failures: list[SampleFailure] = []
    with Pool(processes=int(args.processes)) as pool:
        find_hits_db = partial(
            find_hits_or_failure,
            db,
            args=args,
            allele_relationships=allele_relationships,
            excluded=exclude,
            ant_mapping=mapping,
            haploid_by_sample=haploid_by_sample,
        )
        for results in pool.imap_unordered(find_hits_db, list(vcfs)):
            if isinstance(results, SampleFailure):
                failures.append(results)
                logger.error(
                    f"Sample {results.sample} failed and was skipped: {results.error}"
                )
                # Keep each failed sample's traceback at ERROR, including bare assertions.
                logger.error(f"{results.sample} traceback:\n{results.traceback}")
                continue
            if results is not None:
                sample, genos, numeric_phenos, alphanumeric_phenos, bgs, _ = results
                dfs_geno[sample] = genos
                dfs_pheno_numeric[sample] = numeric_phenos
                dfs_pheno_alphanumeric[sample] = alphanumeric_phenos
                if args.unused_variants:
                    dfs_unused[sample] = unused_variants_row(
                        bgs, args.reference_genome
                    )
                for bg_name, bg in bgs.items():
                    for variant, zygosity in bg.variant_pool.items():
                        if zygosity == Zygosity.NO_DATA:
                            no_calls[(bg_name, variant)].add(sample)
                record_filtered_data(results, args.reference_genome)
                sep = "##############"
                logger.debug(f"\n {sep} End log for sample: {sample} {sep}\n")

    if not dfs_geno:
        # An empty TSV must not disguise a run in which every sample failed.
        for failure in failures:
            logger.error(f"{failure.sample}: {failure.error}")
        message = f"All {len(failures)} sample/s failed. No results written."
        logger.error(message)
        print(f"\n{message} See the log for the reason against each sample.")
        sys.exit(1)

    # Sort after unordered workers finish to preserve throughput while making output
    # independent of worker completion and input-file order.
    df_geno = pd.DataFrame.from_dict(dfs_geno, orient="index").sort_index()
    df_geno = df_geno.replace("", f"{UNDETERMINED_SLOT}/{UNDETERMINED_SLOT}")
    save_df(df_geno, f"{args.out}_geno.tsv", UUID)
    df_pheno_numeric = pd.DataFrame.from_dict(
        dfs_pheno_numeric, orient="index"
    ).sort_index()
    save_df(df_pheno_numeric, f"{args.out}_pheno_numeric.tsv", UUID)
    df_pheno_alpha = pd.DataFrame.from_dict(
        dfs_pheno_alphanumeric, orient="index"
    ).sort_index()
    save_df(df_pheno_alpha, f"{args.out}_pheno_alphanumeric.tsv", UUID)
    if args.unused_variants:
        # Same samples, same sort and same writer as the three tables above, so
        # the four files line up row for row and column for column.
        df_unused = pd.DataFrame.from_dict(dfs_unused, orient="index").sort_index()
        save_df(df_unused, f"{args.out}_unused_variants.tsv", UUID)
    if args.PDFs:
        generate_all_reports(df_geno, df_pheno_alpha, df_pheno_numeric, args.out, UUID)

    # Report the complete no-call rate after the per-sample debug output.
    report_no_call_summary(no_calls, len(dfs_geno))

    report_failures(failures)

    time_str = stamps(start)
    logger.info(f"{len(dfs_geno)} VCFs processed in {time_str}")
    if sys.stdout.encoding and sys.stdout.encoding.lower().startswith('utf'):
        print(f"\n✅ Complete! {len(dfs_geno)} VCFs processed in {time_str}. \n💾 Results saved successfully.")
    else:  # windows can't handle emojis
        print(f"\nComplete! {len(dfs_geno)} VCFs processed in {time_str}. \nResults saved successfully.")

    if failures:
        # Signal partial failure after writing the successful samples.
        sys.exit(1)


def report_failures(failures: list["SampleFailure"]) -> None:
    """Name every skipped sample once more, at the end.

    Deliberately repeated rather than left to the per sample errors already logged. With
    --debug those are buried under the filter trace of every sample that worked, and the
    thing a user needs is a short list of what they have to look at - which they should not
    have to reconstruct by grepping. Same reasoning as report_no_call_summary, which sits
    beside this.

    Args:
        failures (list[SampleFailure]): Samples that raised, in completion order.
    """
    if not failures:
        return
    logger.warning(
        f"{len(failures)} sample/s failed and were skipped. The results that were written "
        f"do not include them:"
    )
    for failure in sorted(failures, key=lambda f: f.sample):
        logger.warning(f"  {failure.sample}: {failure.error}")
    print(
        f"\n⚠ {len(failures)} sample/s failed and were skipped - see the log. "
        f"The other results were written normally."
        if sys.stdout.encoding and sys.stdout.encoding.lower().startswith("utf")
        else f"\n{len(failures)} sample/s failed and were skipped - see the log. "
        f"The other results were written normally."
    )


@dataclass(frozen=True, slots=True)
class SampleFailure:
    """One sample that could not be processed, carried back instead of raised.

    Attributes:
        sample (str): The sample the failure belongs to.
        error (str): The exception, rendered where it happened.
        traceback (str): The full traceback, for the log.
    """

    sample: str
    error: str
    traceback: str


def sample_name_of(vcf: tuple[pd.DataFrame, str] | Path) -> str:
    """The sample a work item belongs to, without needing it to have been read yet.

    find_hits derives the same name from the same two shapes, but only after the read has
    succeeded. A failure has to be attributable even when it happened before that, which is
    the common case - a malformed file fails while being parsed.
    """
    return vcf.stem if isinstance(vcf, Path) else str(vcf[-1])


def find_hits_or_failure(
    db: Db,
    vcf: tuple[pd.DataFrame, str] | Path,
    **kwargs,
) -> object:
    """Run find_hits, returning a SampleFailure rather than raising.

    One bad file used to take the whole batch with it: an exception in a worker propagates
    out of imap_unordered, and by the time it surfaces the pool is being torn down, so the
    samples still queued are lost too. For a lab handing over 500 VCFs that is 500 lost
    results for one bad input, and the failure is more reachable now that a multi-sample
    export is a target - one sample with a mixed ploidy coding is enough.

    Caught here, per task, rather than around the loop in main. A try/except there would see
    the first failure and still lose everything after it, because the pool does not survive
    the exception.

    Deliberately catches Exception and not BaseException: KeyboardInterrupt and SystemExit
    must still stop the run.

    The exception is *not* swallowed. It comes back to the parent, is logged against its
    sample with the full traceback, counted in the run summary, and makes the process exit
    non zero. What changes is that the other samples still get results.
    """
    try:
        return find_hits(db, vcf, **kwargs)
    except Exception as error:  # noqa: BLE001 - deliberately broad, see docstring
        return SampleFailure(
            sample=sample_name_of(vcf),
            error=f"{type(error).__name__}: {error}",
            traceback=format_exc(),
        )


def format_called_phenotypes(
    bg, ant_type: PhenoType, own_genotypes: list[str]
) -> str:
    """Join a blood group's phenotype alternatives for the output tables.

    Phenotypes exist only for fully named pairs. A reported genotype candidate
    with an unnamed slot is one more alternative and has no phenotype, so
    UNDETERMINED_PHENOTYPE is written for it, last. A group with no genotype at
    all is reported 'Undetermined/Undetermined' and is treated the same way.

    This is written in both notations, including for a group the database gives
    no phenotype in that notation. An empty cell is then left with one meaning:
    the genotype is fully named and has no phenotype in that notation.

    Args:
        bg (BloodGroup): The blood group after the phenotype stages.
        ant_type (PhenoType): Numeric or alphanumeric.
        own_genotypes (list[str]): The group's reported genotype strings, taken
            before another group's are copied in beside them for reporting.
            Those make no statement about this group.

    Returns:
        str: Alternatives separated by ' | ', sorted, with the undetermined
        alternative last where it applies.

    Example:
        genotypes -> ['KN*01.-05+KN*01.10+KN*01.12+KN*01W/KN*01.-08',
                      'KN*01.-08/Undetermined']
        numeric   -> 'KN:1,-2,3,4,5,-6,-7,8,9,10,11,12,13 | Undetermined'

        genotypes -> ['KN*01.-05/Undetermined']
        numeric   -> 'Undetermined'
    """
    phenotypes = sorted(set(bg.phenotypes[ant_type].values()))
    if not own_genotypes or any(
        UNDETERMINED_SLOT in genotype.split("/") for genotype in own_genotypes
    ):
        # An empty entry is a named pair without a phenotype in this notation.
        # Beside the undetermined alternative it would only add a separator.
        phenotypes = [pheno for pheno in phenotypes if pheno]
        phenotypes.append(UNDETERMINED_PHENOTYPE)
    return " | ".join(phenotypes)


def enter_exchange(
    match: ExchangeMatch | LossAndGainMatch | LossBesideDeletionMatch,
    variants: dict[str, dict[str, str]],
    selected_sv_filters: dict[str, str],
    var_map: dict[str, str],
) -> None:
    """Enter both tokens of a matched exchange as the sample's variants.

    The exchange is one assembled from junctions or one read from a loss and
    a gain measured from depth. Both tokens get its one genotype, phase set
    and FILTER. Each gets as its source the two junction positions of its own
    stretch (``ExchangeMatch.variants``), its own row
    (``LossAndGainMatch.variants``), or the loss row and the stretch that
    stands as the gain (``LossBesideDeletionMatch.variants``). Either both are
    entered or neither.

    A token of the pair may already hold a single row that was matched to it.
    Where that row calls the same alleles and carries the same FILTER values
    as the exchange, the exchange takes the token. Where it does not, the file
    states two different things for one token and the sample is refused.

    Args:
        match (ExchangeMatch | LossAndGainMatch | LossBesideDeletionMatch):
            The matched exchange.
        variants (dict[str, dict[str, str]]): The sample's variants by token,
            each with its sample fields. Changed in place.
        selected_sv_filters (dict[str, str]): FILTER of the selected
            structural evidence by token. Changed in place.
        var_map (dict[str, str]): Source of the selected structural evidence
            by token. Changed in place.

    Raises:
        BeyondLogicError: A single row selected for a token of the pair
            states other alleles or FILTER values than the exchange.
    """

    def alleles(genotype: str) -> list[str]:
        return sorted(genotype.replace("|", "/").split("/"))

    for token in match.pair.tokens:
        if token not in var_map:
            continue
        row_genotype = variants[token].get("GT", ".")
        row_filter = selected_sv_filters.get(token, ".")
        if alleles(row_genotype) != alleles(match.genotype) or set(
            row_filter.split(";")
        ) != set(match.filter_value.split(";")):
            raise BeyondLogicError(
                f"A row and an exchange are both matched to {token} and state "
                f"different evidence: row {var_map[token]} GT={row_genotype} "
                f"FILTER={row_filter}; exchange {match.source} "
                f"GT={match.genotype} FILTER={match.filter_value}",
                raised_by="enter_exchange/row_and_exchange_for_one_token",
            )
    for token, source in zip(match.pair.tokens, match.variants):
        variants[token] = {"GT": match.genotype, "PS": match.phase_set}
        selected_sv_filters[token] = match.filter_value
        var_map[token] = source


def find_hits(
    db: Db,
    vcf: tuple[pd.DataFrame, str] | Path,
    args: argparse.Namespace,
    allele_relationships: dict[str, dict[str, bool]],
    excluded: list[str],
    ant_mapping: Mapping[str, Mapping[str, str]],
    haploid_by_sample: dict[str, frozenset[str]] | None = None,
) -> pd.DataFrame | None:
    intervals = build_intervals(db.df, args.reference_genome)
    db_defs = load_db_defs(db.df, svtoken_col=args.reference_genome)
    if isinstance(vcf, Path):
        # One file, so the scan has one entry and read_vcf has named its column 'SAMPLE'.
        ploidy_scan = PloidyScan(args.reference_genome)
        # An ordinary row starting near a structural definition is kept for the
        # matcher below; a cohort file had the same done once in main.
        near_definitions = read_windows(db_defs, args.min_size)
        vcf_filtered_by_500kb_padded_bed = read_vcf(
            str(vcf), intervals, db.unique_variants, ploidy_scan, args.min_size,
            near_definitions,
        )
        vcf = VCF(
            vcf_filtered_by_500kb_padded_bed,
            db.lane_variants,
            db.unique_variants,
            vcf.stem,
            args.reference_genome,
            ploidy_scan.for_sample("SAMPLE"),
            no_filter=args.no_filter,
            read_windows=near_definitions,
        )
    else:
        # Split out of a cohort, so the scan was done once in main over the whole file.
        vcf = VCF(
            vcf,
            db.lane_variants,
            db.unique_variants,
            vcf[-1],
            args.reference_genome,
            (haploid_by_sample or {}).get(vcf[-1]),
            no_filter=args.no_filter,
        )
    reader = SvReader(df=vcf.df, min_size=args.min_size)
    events = list(reader.events())

    matcher = SvMatcher(
        forms=load_forms(db_defs, args.reference_genome),
        exons=load_coding_exons(args.reference_genome),
    )
    matches = matcher.match(db_defs, events)
    best = select_best_per_vcf(matches)
    # A stretch of one gene replaced by a stretch of another, read from depth:
    # a loss and a gain with no junction. Entered further down; worked out
    # here because a loss row can also be one of a run of loss rows.
    depth_pairs = losses_and_gains_of_file(
        pair_defs(db_defs, matcher.exons), events, matcher.exons
    )
    # A whole-gene deletion beside an exchange into the facing gene: the
    # deletion is read through the loss in the facing gene where its own rows
    # leave the stretch given out, and the exchange from that loss.
    beside_a_deletion = deletions_beside_exchanges(
        matcher, db_defs, events, best, depth_pairs
    )
    best = list(beside_a_deletion.matches)
    # A run of loss rows entered with copies added by a row of it that fits a
    # shape of its definition alone, that row being also the loss of a pair
    # of definitions: the pair takes its copies before the row alone, so the
    # run is entered without them.
    to_pairs = runs_beside_pairs(best, depth_pairs.matches)
    alone_gave_pairs = {id(found.left): found.to_pair for found in to_pairs}
    best = [
        next((found.left for found in to_pairs if found.match is match), match)
        for match in best
    ]
    # Who takes the copies a loss row has lost, in turn. A run of loss rows
    # that fits a recorded shape takes its copies from each of its rows
    # first, a longer run before a shorter one inside it. A loss and a gain
    # matched to a pair of definitions take theirs next, of the copies the
    # runs leave the loss row. A loss row matched alone is entered with the
    # copies left after both. A run left out further down takes nothing and
    # asks nothing of its rows, so all of it is worked out again without it.
    given_rows = best
    runs_out: list = []
    while True:
        beside_runs = pairs_beside_runs(given_rows, depth_pairs.matches, runs_out)
        pairs_entered = []
        for pair in depth_pairs.matches:
            found = next((f for f in beside_runs if f.pair is pair), None)
            if found is None:
                pairs_entered.append(pair)
            elif found.left is not None:
                pairs_entered.append(found.left)
        beside_pairs = rows_alone_beside_pairs(given_rows, pairs_entered)
        # Each match as it was given and as it stands beside the pairs.
        before_runs = []
        for match in given_rows:
            found = next((f for f in beside_pairs if f.match is match), None)
            if found is None:
                before_runs.append((match, match))
            elif found.left is not None:
                before_runs.append((match, found.left))
        inside_runs = rows_alone_inside_runs(
            [beside for _, beside in before_runs], runs_out
        )
        # Each match as it was given and as it is to be entered.
        entered = []
        for given, beside in before_runs:
            found = next((f for f in inside_runs if f.match is beside), None)
            if found is None:
                entered.append((given, beside))
            elif found.left is not None:
                entered.append((given, found.left))
        best = [as_entered for _, as_entered in entered]
        # A loss row asked for by a run that fits a recorded shape and, alone,
        # by a definition matched only by its exons: the guess gives way to
        # the run.
        given_up = guesses_given_up_for_runs(best, pairs_entered)
        best = [
            match
            for match in best
            if not any(match is guess for guess in given_up)
        ]
        # A run of loss rows takes copies from each of its rows. Where its
        # rows have fewer copies lost than every reading asks of them, it is
        # left out.
        asking = [
            as_entered
            for given, as_entered in entered
            if any(as_entered is match for match in best)
            and not any(given is out for out in runs_out)
        ]
        short_now = runs_short_of_copies(asking, pairs_entered)
        newly_out = [
            given
            for given, as_entered in entered
            if any(as_entered is short for short in short_now)
        ]
        if not newly_out:
            break
        runs_out.extend(newly_out)
    short_of_copies = [
        match for match in given_rows if any(match is out for out in runs_out)
    ]
    # The copies a row alone gave a pair and not its run, by the run entered.
    alone_to_pairs = {
        id(as_entered): alone_gave_pairs[id(given)]
        for given, as_entered in entered
        if id(given) in alone_gave_pairs
    }
    for found in beside_pairs:
        if found.left is None:
            logger.debug(
                f"SV row matched alone not entered, a loss and a gain matched "
                f"to a pair of definitions take every copy it has lost: "
                f"sample={vcf.sample} "
                f"database={found.match.vcf.chrom}:{found.match.db.raw} "
                f"{describe_depth_row(found.match.vcf)} "
                f"matched_by={found.match.matched_by} "
                f"pair={'+'.join(found.pair.pair.tokens)}"
            )
    for found in inside_runs:
        if found.left is None and found.match.vcf.pieces:
            logger.debug(
                f"SV run of loss rows not entered, a longer run of loss rows "
                f"that fits a recorded shape takes every copy it has lost: "
                f"sample={vcf.sample} "
                f"database={found.match.vcf.chrom}:{found.match.db.raw} "
                f"rows={describe_run(found.match.vcf)} "
                f"matched_by={found.match.matched_by} "
                f"run="
                + ",".join(
                    f"{run.vcf.chrom}:{run.db.raw}[{run.matched_by}]"
                    for run in found.runs
                )
            )
        elif found.left is None:
            logger.debug(
                f"SV row matched alone not entered, a run of loss rows that "
                f"fits a recorded shape takes every copy it has lost: "
                f"sample={vcf.sample} "
                f"database={found.match.vcf.chrom}:{found.match.db.raw} "
                f"{describe_depth_row(found.match.vcf)} "
                f"matched_by={found.match.matched_by} "
                f"run="
                + ",".join(
                    f"{run.vcf.chrom}:{run.db.raw}[{run.matched_by}]"
                    for run in found.runs
                )
            )
    for match in given_up:
        logger.debug(
            f"SV row matched by exons not entered, it is one of a run of loss "
            f"rows that fits a recorded shape: sample={vcf.sample} "
            f"database={match.vcf.chrom}:{match.db.raw} "
            f"{describe_depth_row(match.vcf)} matched_by={match.matched_by}"
        )
    for match in short_of_copies:
        logger.debug(
            f"SV run of loss rows not entered, a row has fewer copies lost "
            f"than is asked of it: sample={vcf.sample} "
            f"database={match.vcf.chrom}:{match.db.raw} "
            f"rows={describe_run(match.vcf)} matched_by={match.matched_by}"
        )
    best = [
        match
        for match in best
        if not any(match is short for short in short_of_copies)
    ]
    var_map = {}
    selected_sv_filters: dict[str, str] = {}
    # Tokens entered through an exchange. The stretch an exchange replaces is not
    # deleted, so the deletion steps pass these by.
    exchange_tokens: set[str] = set()
    # The exchanges entered from junctions, by the two tokens of their pair.
    from_junctions: dict[tuple[str, str], ExchangeMatch] = {}

    if best:
        for match in best:
            db_token = f"{match.vcf.chrom}:{match.db.raw}"
            metrics = dict(
                zip(match.vcf.sample_fmt.split(":"), match.vcf.sample_value.split(":"))
            )
            # Missing PS belongs to the selected row too. Do not borrow linkage
            # from a different event at the same position.
            metrics.setdefault("PS", ".")
            # A gain written from depth with one extra copy leaves its other
            # allele uncalled; one extra copy is on one chromosome.
            genotype_written = metrics.get("GT", ".")
            gain_genotype = genotype_of_gain(match.vcf)
            gain_read = ""
            if gain_genotype is not None:
                metrics["GT"] = gain_genotype
                gain_read = (
                    f" GT_written={genotype_written} CN={metrics.get('CN', '.')}"
                )
            vcf.variants[db_token] = metrics
            selected_sv_filters[db_token] = match.vcf.filter_value
            var_map[db_token] = match.variant
            # A row that writes a claim (depth, a junction or both) says so.
            claim = claim_of(match.vcf.info)
            claim_written = f" claim={claim}" if claim else ""
            # A loss written in pieces names the rows it was read from.
            rows_written = (
                f" rows={describe_run(match.vcf)}" if match.vcf.pieces else ""
            )
            # A deletion read through a loss in the facing gene names it.
            if match.beside:
                rows_written += " beside=" + "+".join(
                    describe_depth_row(row) for row in match.beside
                )
            # A row its exons fit to several definitions names the others.
            also_fits = (
                f" also_fits={','.join(match.alike)}" if match.alike else ""
            )
            # A row that gave some of its lost copies to a pair of
            # definitions or to a run says what it wrote and what they took.
            # A run entered for rows of it that fit a shape of the same
            # definition alone, or as a shorter run, names them, and the
            # copies they added.
            to_a_pair = ""
            as_written = {}
            if match.written is not None:
                as_written = dict(
                    zip(
                        match.written.sample_fmt.split(":"),
                        match.written.sample_value.split(":"),
                    )
                )
            if match.alone:
                to_a_pair = " also_alone=" + "+".join(
                    (
                        f"run({describe_run(row.vcf)})"
                        if row.vcf.pieces
                        else describe_depth_row(row.vcf)
                    )
                    + f"[{row.matched_by}]"
                    for row in match.alone
                )
                if match.written is not None:
                    to_a_pair += (
                        f" GT_of_run={as_written.get('GT', '.')} "
                        f"copies_added="
                        f"{copies_lost(match.vcf) - copies_lost(match.written)}"
                    )
                if id(match) in alone_to_pairs:
                    to_a_pair += f" copies_to_pair={alone_to_pairs[id(match)]}"
            elif match.written is not None:
                gone = copies_lost(match.written) - copies_lost(match.vcf)
                to_a_pair = f" GT_written={as_written.get('GT', '.')}"
                if gone - match.to_runs:
                    to_a_pair += f" copies_to_pair={gone - match.to_runs}"
                if match.to_runs:
                    to_a_pair += f" copies_to_run={match.to_runs}"
            logger.debug(
                f"Selected SV evidence: sample={vcf.sample} database={db_token} "
                f"source={match.variant} POS={match.vcf.pos} END={match.vcf.end} "
                f"SVLEN={match.vcf.svlen} GT={metrics.get('GT', '.')} "
                f"PS={metrics['PS']} FILTER={match.vcf.filter_value} "
                f"matched_by={match.matched_by}{also_fits}"
                f"{claim_written}{gain_read}{to_a_pair}{rows_written}"
            )
            # A depth row matched to the same definition is not entered: the
            # typed row has the breakpoints. It gave the same genotype.
            for depth_row in match.agreeing:
                logger.debug(
                    f"SV depth row agrees with the row entered: "
                    f"sample={vcf.sample} database={db_token} "
                    f"{describe_depth_row(depth_row)} "
                    f"FILTER={depth_row.filter_value}"
                    + (f" rows={describe_run(depth_row)}" if depth_row.pieces else "")
                )

    # Exchanges between two facing genes, assembled from the file's junctions.
    # Every exchange built and every join left unpaired is written to the
    # debug record, matched or not.
    for found in exchanges_of_file(matcher, db_defs, reader.junctions()):
        for exchange in found.assembly.exchanges:
            exchange_match = found.match_of(exchange)
            if exchange_match is None:
                logger.debug(
                    f"SV exchange matched to no definition: sample={vcf.sample} "
                    f"receives={exchange.receives} "
                    f"replaced={exchange.chrom}:{exchange.replaced[0]}-"
                    f"{exchange.replaced[1]} gives={exchange.gives} "
                    f"given={exchange.chrom}:{exchange.given[0]}-"
                    f"{exchange.given[1]} exons="
                    f"{describe_exons(matcher.exons.touched(exchange.chrom, *exchange.replaced)) or 'none'}"
                    f"<{describe_exons(matcher.exons.touched(exchange.chrom, *exchange.given)) or 'none'} "
                    f"source=junctions {exchange.source} "
                    f"paired_by={exchange.paired_by}"
                )
                continue
            enter_exchange(exchange_match, vcf.variants, selected_sv_filters, var_map)
            exchange_tokens.update(exchange_match.pair.tokens)
            from_junctions[exchange_match.pair.tokens] = exchange_match
            logger.debug(
                f"Selected SV evidence: sample={vcf.sample} "
                f"database={'+'.join(exchange_match.pair.tokens)} "
                f"source=junctions {exchange_match.source} "
                f"paired_by={exchange.paired_by} GT={exchange_match.genotype} "
                f"PS={exchange_match.phase_set} "
                f"FILTER={exchange_match.filter_value} "
                f"matched_by={exchange_match.matched_by}"
            )
        for join, could in found.assembly.unpaired:
            logger.debug(
                f"SV junction paired with none: sample={vcf.sample} "
                f"junction={describe_join(join)} possible_partners="
                f"{';'.join(describe_join(other) for other in could) or 'none'}"
            )

    # The losses and gains matched to pairs of definitions (worked out above).
    # Depth rows and junctions are each read on their own; neither completes
    # the other. Every match, every match set aside and every loss and gain
    # that match nothing is written to the debug record.

    def alleles_called(genotype: str) -> list[str]:
        return sorted(genotype.replace("|", "/").split("/"))

    for depth_match in depth_pairs.matches:
        # A run of loss rows that holds the loss row takes its copies first.
        beside_run = next((f for f in beside_runs if f.pair is depth_match), None)
        to_runs = ""
        if beside_run is not None:
            if beside_run.left is None:
                logger.debug(
                    f"SV loss and gain not entered, a run of loss rows that "
                    f"fits a recorded shape takes every copy the loss row has "
                    f"lost: sample={vcf.sample} "
                    f"database={'+'.join(depth_match.pair.tokens)} "
                    f"source=depth {depth_match.source} "
                    f"matched_by={depth_match.matched_by} "
                    f"run="
                    + ",".join(
                        f"{run.vcf.chrom}:{run.db.raw}[{run.matched_by}]"
                        for run in beside_run.runs
                    )
                )
                continue
            to_runs = f"copies_to_run={beside_run.to_runs} "
            depth_match = beside_run.left
        tokens = depth_match.pair.tokens
        stated = (
            f"sample={vcf.sample} database={'+'.join(tokens)} "
            f"source=depth {depth_match.source} "
            f"copies_lost={depth_match.copies[0]} "
            f"copies_gained={depth_match.copies[1]} {to_runs}"
            f"GT={depth_match.genotype} "
            f"PS={depth_match.phase_set} FILTER={depth_match.filter_value} "
            f"matched_by={depth_match.matched_by}"
        )
        entered = from_junctions.get(tokens)
        if entered is not None:
            # The file names the pair both ways. It is entered once, from the
            # junctions, where the two state the same copies.
            if alleles_called(entered.genotype) != alleles_called(
                depth_match.genotype
            ):
                raise BeyondLogicError(
                    f"Junctions and a loss and gain are both matched to "
                    f"{'+'.join(tokens)} and state different genotypes: "
                    f"junctions {entered.source} GT={entered.genotype}; "
                    f"{depth_match.source} GT={depth_match.genotype}",
                    raised_by="find_hits/junctions_and_depth_for_one_pair",
                )
            logger.debug(
                f"SV loss and gain agree with the exchange entered from "
                f"junctions: {stated}"
            )
            continue
        enter_exchange(depth_match, vcf.variants, selected_sv_filters, var_map)
        exchange_tokens.update(tokens)
        logger.debug(f"Selected SV evidence: {stated}")
    # A loss in the facing gene beside a whole-gene deletion, matched to a
    # pair with the stretch the deletion's rows leave out. Entered only where
    # the deletion itself is.
    deletions_entered = [match.vcf for match in best]
    beside_exchanges = [
        found
        for found in beside_a_deletion.exchanges
        if any(found.deletion is entered for entered in deletions_entered)
    ]
    for beside_match in beside_exchanges:
        tokens = beside_match.pair.tokens
        stated = (
            f"sample={vcf.sample} database={'+'.join(tokens)} "
            f"source=depth {beside_match.source} "
            f"copies_lost={beside_match.copies[0]} "
            f"copies_kept={beside_match.copies[1]} GT={beside_match.genotype} "
            f"PS={beside_match.phase_set} FILTER={beside_match.filter_value} "
            f"matched_by={beside_match.matched_by}"
        )
        entered = from_junctions.get(tokens)
        if entered is not None:
            if alleles_called(entered.genotype) != alleles_called(
                beside_match.genotype
            ):
                raise BeyondLogicError(
                    f"Junctions and a loss beside a deletion are both matched "
                    f"to {'+'.join(tokens)} and state different genotypes: "
                    f"junctions {entered.source} GT={entered.genotype}; "
                    f"{beside_match.source} GT={beside_match.genotype}",
                    raised_by="find_hits/junctions_and_loss_beside_deletion_for_one_pair",
                )
            logger.debug(
                f"SV loss beside a deletion agrees with the exchange entered "
                f"from junctions: {stated}"
            )
            continue
        enter_exchange(beside_match, vcf.variants, selected_sv_filters, var_map)
        exchange_tokens.update(tokens)
        logger.debug(f"Selected SV evidence: {stated}")
    for beside_match in beside_a_deletion.set_aside:
        logger.debug(
            f"SV loss beside a deletion not entered, the row is in more than "
            f"one match: sample={vcf.sample} "
            f"database={'+'.join(beside_match.pair.tokens)} "
            f"source=depth {beside_match.source} "
            f"matched_by={beside_match.matched_by}"
        )
    for depth_match in depth_pairs.set_aside:
        logger.debug(
            f"SV loss and gain not entered, a row is in more than one match: "
            f"sample={vcf.sample} "
            f"database={'+'.join(depth_match.pair.tokens)} "
            f"source=depth {depth_match.source} "
            f"matched_by={depth_match.matched_by}"
        )
    for lost, gained in depth_pairs.unmatched:
        held = [
            matcher.exons.touched(row.chrom, row.pos + 1, row.end)
            for row in (lost, gained)
        ]
        logger.debug(
            f"SV loss and gain matched to no definition: sample={vcf.sample} "
            f"{describe_depth_row(lost, held[0])} "
            f"{describe_depth_row(gained, held[1])} "
            f"FILTER={filter_of_rows((lost, gained))}"
        )
    # Every other row that holds a coding exon and is matched to nothing gets
    # a line of its own, so that no called row over an exon goes unmentioned.
    # The rows entered, and the rows named by the lines above, are left out.
    rows_named = [
        row
        for match in (*best, *short_of_copies)
        for stated in (match.vcf, *match.agreeing)
        for row in (stated.pieces or (stated,))
    ]
    rows_named.extend(
        row
        for depth_match in (*depth_pairs.matches, *depth_pairs.set_aside)
        for row in (depth_match.loss, depth_match.gain)
    )
    rows_named.extend(row for rows in depth_pairs.unmatched for row in rows)
    rows_named.extend(
        found.loss for found in (*beside_exchanges, *beside_a_deletion.set_aside)
    )
    for row, held in rows_matched_to_nothing(matcher, db_defs, events, rows_named):
        claim = claim_of(row.info)
        logger.debug(
            f"SV row matched to no definition: sample={vcf.sample} "
            f"{describe_row(row, held)} SVLEN={row.svlen} "
            f"FILTER={row.filter_value}" + (f" claim={claim}" if claim else "")
        )
    no_data_loci = dp.explicit_no_data_loci(vcf)
    strict_reference_fallback = partial(
        dp.reference_fallback_blocked_by_no_data,
        reference_alleles=db.reference_alleles,
        no_data_loci=no_data_loci,
        strict=getattr(args, "strict", False),
        gene_absent_subtypes=db.gene_absent_subtypes,
    )
    res = dp.raw_results(db, vcf, excluded, var_map, matches)
    res = dp.make_blood_groups(res, vcf.sample, frozenset(exchange_tokens))
    # The unused-variant collector feeds the debug trace and the optional
    # unused-variants table. It writes only the unused pools, which no inference
    # stage reads, so switching it on cannot change a result.
    collect_unused = args.debug or getattr(args, "unused_variants", False)

    pipe: list[Callable] = [
        partial(
            dp.only_keep_alleles_if_FILTER_PASS, df=vcf.df, no_filter=args.no_filter,
            selected_sv_filters=selected_sv_filters,
        ),
        partial(
            dp.make_variant_pool,
            vcf=vcf,
            single_copy_types=db.single_copy_types,
            loci_by_type=db.loci_by_type,
            selected_sv_filters=selected_sv_filters,
        ),
        dp.remove_alleles_with_no_call_variants,  # has to be after make_variant_pool
        partial(dp.modify_variant_pool_if_large_indel),
        partial(dp.modify_allele_pool_if_large_indel),
        *(
            [
                partial(
                    dp.record_unused_variants,
                    vcf=vcf,
                    loci_by_type=db.loci_by_type,
                    df=vcf.df,
                    selected_sv_filters=selected_sv_filters,
                )
            ]
            if collect_unused
            else []
        ),
        partial(
            dp.add_phasing,
            phased=args.phased,
            variant_metrics=vcf.variants,
            phase_sets=vcf.phase_sets,
        ),
        partial(dp.modify_phase_of_large_indel, phased=args.phased),
        partial(dp.modify_variant_phase_pool_if_large_indel),
        partial(filt_phase.remove_unphased, phased=args.phased),
        partial(dp.process_genetic_data, reference_alleles=db.reference_alleles),
        partial(
            dp.cant_revert_to_ref_cuz_a_passing_call_denies_it,
            vcf=vcf,
            df=vcf.df,
            reference_alleles=db.reference_alleles,
            selected_sv_filters=selected_sv_filters,
        ),
        partial(
            dp.find_what_was_excluded_due_to_rank,
            reference_alleles=db.reference_alleles,
        ),
        filt.cant_not_include_null,
        partial(
            filt.filter_pairs_on_antithetical_zygosity, antitheticals=db.antitheticals
        ),
        partial(
            filt_phase.filter_pairs_by_phase,
            phased=args.phased,
            reference_alleles=db.reference_alleles,
        ),
        partial(
            filt.cant_name_second_slot_cuz_ref_impossible,
            no_data_loci=no_data_loci,
        ),
        partial(
            filt_phase.narrow_second_slot_candidates_by_phase,
            phased=args.phased,
        ),
        filt_phase.no_defining_variant,
        partial(
            filt_phase.ref_not_phased,
            phased=args.phased,
        ),
        partial(
            filt_phase.cant_be_hom_ref_due_to_HET_SNP,
            phased=args.phased,
        ),
        partial(
            filt_phase.cant_name_second_slot_cuz_hom_ref_impossible,
            phased=args.phased,
        ),
        partial(
            filt_phase.cant_name_second_slot_cuz_ref_not_phased,
            phased=args.phased,
        ),
        co.homs,
        co.max_rank,
        partial(co.prep_co_putative_combos, allele_relationships=allele_relationships),
        co.add_co_existing_alleles,
        partial(
            co.add_co_existing_allele_and_ref, reference_alleles=db.reference_alleles
        ),
        co.filter_redundant_pairs,
        co.mush,
        partial(
            co.list_excluded_co_existing_pairs, reference_alleles=db.reference_alleles
        ),
        partial(
            filt_co.filter_coexisting_pairs_on_antithetical_zygosity,
            antitheticals=db.antitheticals,
        ),
        partial(filt_co.remove_unphased_co, phased=args.phased),
        filt.cant_pair_with_ref_cuz_trumped,
        partial(
            filt.antithetical_modifying_SNP_is_HOM,
            antitheticals=db.antitheticals,
        ),
        filt.ensure_HET_SNP_used,
        filt.cant_pair_deletion_with_ref_cuz_HEM_SNP_defines_an_allele,
        filt.ABO_cant_pair_with_ref_cuz_261delG_HET,
        partial(
            filt.cant_name_second_slot_cuz_shared_variant_has_too_few_copies,
            no_data_loci=no_data_loci,
        ),
        filt.cant_pair_with_ref_cuz_shared_variant_has_too_few_copies,
        filt.cant_pair_with_ref_cuz_SNPs_must_be_on_other_side,
        filt.filter_HET_pairs_by_weight,
        filt.impossible_alleles,
        partial(filt_phase.impossible_alleles_phased, phased=args.phased),
        partial(
            filt_phase.filter_if_all_HET_vars_on_same_side_and_phased,
            phased=args.phased,
        ),
        partial(
            filt_phase.filter_on_in_relationship_if_HET_vars_on_dif_side_and_phased,
            phased=args.phased,
        ),
        partial(
            filt_phase.filter_on_in_relationship_if_all_HOM_and_phased,
            phased=args.phased,
        ),
        partial(
            filt_phase.filter_on_in_relationship_when_HOM_cant_be_on_one_side,
            phased=args.phased,
        ),
        partial(filt_phase.rm_ref_if_2x_HET_phased, phased=args.phased),
        partial(filt_phase.low_weight_hom, phased=args.phased),
        filt_co.ensure_co_existing_HET_SNP_used,
        filt_co.filter_co_existing_pairs,
        filt_co.filter_co_existing_in_other_allele,
        filt_co.filter_co_existing_with_normal,  # Must follow the normal filters.
        filt_co.filter_co_existing_subsets,
        filt.cant_have_2_non_ref_alleles_cuz_only_1_gene_copy,
        filt.cant_split_HEM_SNPs_across_alleles,
        filt.cant_pair_with_ref_cuz_a_deletion_names_the_missing_copy,
        partial(
            dp.get_genotypes,
            reference_alleles=db.reference_alleles,
            gene_absent_subtypes=db.gene_absent_subtypes,
        ),
    ]
    preprocessor = compose(*pipe)
    res = preprocessor(res)

    groups_before_refs = set(res)
    res = dp.add_refs(db, res, excluded, vcf)
    if collect_unused:
        # Late groups missed the pipeline's diagnostic evidence collector.
        # Show their raw no-call observations beside strict exclusions.
        late_groups = {
            name: bg for name, bg in res.items()
            if name not in groups_before_refs
        }
        res.update(dp.record_unused_variants(
            late_groups, vcf=vcf, loci_by_type=db.loci_by_type, df=vcf.df,
            selected_sv_filters=selected_sv_filters,
        ))
    res = strict_reference_fallback(res)
    if getattr(args, "strict", False):
        res = dp.warn_if_reference_rests_on_weak_blocks(
            res, weak_reference_loci=vcf.weak_reference_loci,
            loci_by_type=db.loci_by_type,
        )
        res = dp.warn_if_uncalled_loci_led_to_no_refusal(
            res, no_data_loci=no_data_loci, loci_by_type=db.loci_by_type,
            reference_alleles=db.reference_alleles,
        )

    # Taken before the FUT1/FUT2 exchange below, which copies each group's
    # genotypes into the other's for reporting.
    own_genotypes = {k: list(bg.genotypes) for k, bg in res.items()}
    fut2s = res["FUT2"].genotypes.copy()
    fut1s = res["FUT1"].genotypes.copy()
    for allele_pair in fut2s:
        res["FUT1"].genotypes.append(allele_pair)
    for allele_pair in fut1s:
        res["FUT2"].genotypes.append(allele_pair)

    formated_called_genos = {k: ",".join(bg.genotypes) for k, bg in res.items()}
    pipe2: list[Callable] = [
        partial(ph.add_ref_phenos, df=db.df),
        partial(ph.instantiate_antigens, ant_type=PhenoType.numeric),
        partial(ph.instantiate_antigens, ant_type=PhenoType.alphanumeric),
        partial(ph.get_phenotypes1, ant_type=PhenoType.numeric),
        partial(ph.get_phenotypes1, ant_type=PhenoType.alphanumeric),
        partial(ph.get_phenotypes2, ant_type=PhenoType.numeric),
        partial(ph.get_phenotypes2, ant_type=PhenoType.alphanumeric),
        partial(ph.internal_anithetical_consistency_HET, ant_type=PhenoType.numeric),
        partial(
            ph.internal_anithetical_consistency_HET, ant_type=PhenoType.alphanumeric
        ),
        partial(ph.internal_anithetical_consistency_HOM, ant_type=PhenoType.numeric),
        partial(
            ph.internal_anithetical_consistency_HOM, ant_type=PhenoType.alphanumeric
        ),
        partial(ph.include_first_antithetical_pair, ant_type=PhenoType.numeric),
        partial(ph.include_first_antithetical_pair, ant_type=PhenoType.alphanumeric),
        partial(ph.sort_antigens, ant_type=PhenoType.numeric),
        partial(ph.sort_antigens, ant_type=PhenoType.alphanumeric),
        partial(ph.phenos_to_str, ant_type=PhenoType.numeric),
        partial(ph.phenos_to_str, ant_type=PhenoType.alphanumeric),
        partial(ph.modify_FY, ant_type=PhenoType.numeric),
        partial(ph.compare_numeric_ants_to_alphanumeric, mapping=ant_mapping),
        ph.combine_anitheticals,
        partial(ph.modify_FY, ant_type=PhenoType.alphanumeric),
        partial(ph.modify_KEL, ant_type=PhenoType.alphanumeric),
        partial(ph.modify_CROM, ant_type=PhenoType.alphanumeric),
        partial(ph.re_order_KEL, ant_type=PhenoType.alphanumeric),
        partial(ph.modify_MNS, ant_type=PhenoType.alphanumeric),
        partial(ph.modify_FY2, ant_type=PhenoType.alphanumeric),
        partial(ph.modify_RHD, ant_type=PhenoType.numeric),
        partial(ph.modify_RHD, ant_type=PhenoType.alphanumeric),

    ]

    preprocessor2 = compose(*pipe2)
    res = preprocessor2(res)
    res = ph.FUT3(res)
    res = ph.FUT1(res)

    formated_called_numeric_phenos = {
        k: format_called_phenotypes(
            bg, PhenoType.numeric, own_genotypes[k]
        )
        for k, bg in res.items()
    }
    formated_called_alphanumeric_phenos = {
        k: format_called_phenotypes(
            bg, PhenoType.alphanumeric, own_genotypes[k]
        )
        for k, bg in res.items()
    }

    return (
        vcf.sample,
        formated_called_genos,
        formated_called_numeric_phenos,
        formated_called_alphanumeric_phenos,
        res,
        var_map,
    )


if __name__ == "__main__":
    main()
