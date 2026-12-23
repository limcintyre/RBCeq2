from __future__ import annotations


import importlib.resources
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from typing import Iterator, Mapping, Protocol, runtime_checkable

import pandas as pd
from rbceq2.core_logic.utils import BeyondLogicError
import re
from typing import Iterable


@dataclass(slots=True, frozen=True)
class SvDef:
    """A structural variant definition parsed from a database token.

    Supports mixed encodings commonly found in allele-definition tables:
      - ``"<pos>_del_<59kb>"``     → type=DEL, length from unitized number.
      - ``"<pos>_<REFseq>_<ALTseq>"`` → type inferred from ``len(ALT)-len(REF)``.
      - ``"<pos>_ins_<12kb>"``     → type=INS.
      - ``"<pos>_dup_<Xkb|Xbp>"``  → type=DUP.

    Attributes:
        chrom (str): Chromosome name (no ``chr`` prefix).
        pos (int): Left-most 1-based position from the DB entry (approximate).
        svtype (str): SV type (e.g., DEL, INS, DUP, INV, CNV, INDEL).
        length (int): Absolute length in bp (approximate for unitized inputs).
        raw (str): Raw token from the DB for traceability.
        id (str): Allele/db identifier if available.
    """

    chrom: str
    pos: int
    svtype: str
    length: int
    raw: str
    id: str = "-"

    @property
    def interval(self) -> tuple[int, int]:
        """Compute an approximate affected interval.

        For deletions/duplications/inversions, returns a span of ``length``.
        For insertions, returns a 1-bp span starting at ``pos``.

        Returns:
            tuple[int, int]: Inclusive 1-based start and end.
        """
        if self.svtype in {"DEL", "INV", "CNV", "DUP"}:
            return (self.pos, self.pos + max(self.length, 1))
        return (self.pos, self.pos + 1)


_UNIT = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*(bp|b|kb|mb)\s*$", re.I)


def _parse_length_unit(tok: str) -> int:
    """Parse a unitized length token into base pairs.

    Args:
        tok (str): Token like ``"59kb"``, ``"400bp"``, or a bare integer.

    Returns:
        int: Length in base pairs.

    Raises:
        ValueError: If the token cannot be interpreted.
    """
    m = _UNIT.match(tok)
    if not m:
        if tok.isdigit():
            return int(tok)
        raise ValueError(f"Unrecognized length unit: {tok}")
    val = float(m.group(1))
    unit = m.group(2).lower()
    if unit in {"bp", "b"}:
        return int(round(val))
    if unit == "kb":
        return int(round(val * 1_000))
    if unit == "mb":
        return int(round(val * 1_000_000))
    raise ValueError(f"Unhandled unit {unit}")


def parse_db_token(chrom: str, token: str, db_id: str = "-") -> SvDef | None:
    """Parse a single DB token into an :class:`SvDef`.

    Handles both sequence and word forms. Returns ``None`` if the token does
    not encode a structural event.

    Args:
        chrom (str): Chromosome (no ``chr`` prefix).
        token (str): DB token, e.g., ``"25272547_del_59kb"`` or
            ``"126690214_<REFseq>_<ALTseq>"``.
        db_id (str): Optional allele identifier for traceability.

    Returns:
        SvDef | None: Parsed definition or ``None`` when unsupported.
    """
    raw = token.strip()
    parts = raw.split("_")
    if not parts or not parts[0].isdigit():
        return None

    pos = int(parts[0])

    # Sequence form: <pos>_<REF>_<ALT>
    if len(parts) >= 3 and (set(parts[1]) <= set("ACGTNacgtn") or len(parts[1]) > 50):
        ref = parts[1]
        alt = parts[2]
        delta = len(alt) - len(ref)
        svtype = "DEL" if delta < 0 else ("INS" if delta > 0 else "INDEL")
        return SvDef(
            chrom=chrom, pos=pos, svtype=svtype, length=abs(delta), raw=raw, id=db_id
        )

    # Word form: <pos>_<type>_<len>
    if len(parts) >= 3 and parts[1].lower() in {"del", "dup", "ins", "inv", "cnv"}:
        svt = parts[1].upper()
        ln = _parse_length_unit(parts[2])
        return SvDef(chrom=chrom, pos=pos, svtype=svt, length=ln, raw=raw, id=db_id)

    return None


def written_as_a_size(token: str) -> bool:
    """Say whether a token gives its event as a position, a kind and a size.

    Such a token (``25272547_DEL_59419``, ``143914828_del_110kb``) was set at
    the resolution of exons. A token that spells out its sequences
    (``<pos>_<REF>_<ALT>``) states its event to the base and is not one.

    Args:
        token (str): Database token, as written.

    Returns:
        bool: True for a deletion, duplication or insertion written as a size.

    Example:
        >>> written_as_a_size("25272547_DEL_59419")
        True
        >>> written_as_a_size("143999961_dup_119kb")
        True
        >>> written_as_a_size("25301629_CGTGGTGACAGCCA_C")
        False
    """
    parts = token.strip().split("_")
    return (
        len(parts) >= 3
        and parts[0].isdigit()
        and parts[1].lower() in ("del", "dup", "ins")
    )


# The matching criteria for one row against one definition. Every figure is
# taken from the definition's own size, never from the row's.
EXACT_BELOW_BP = 30  # a definition shorter than this is matched exactly
START_SIZE_FACTOR = 2  # start within this many times the definition's size
START_LIMIT_BP = 300  # and never further than this, at any size
LENGTH_SIZE_DIVISOR = 5  # length within one fifth (0.2 x) of the size


def start_allowance(def_length: int) -> int:
    """Give how far a row's start may lie from a definition's, in bp.

    The one place the figure is worked out, so that the matcher and the read
    of the file cannot disagree about it. Under 30 bp the position is exact;
    from 30 bp it is twice the definition's size and never more than 300 bp.

    Args:
        def_length (int): Absolute length of the definition in bp.

    Returns:
        int: The largest difference in start that still meets the criteria.

    Example:
        >>> start_allowance(24), start_allowance(37), start_allowance(59419)
        (0, 74, 300)
    """
    if def_length < EXACT_BELOW_BP:
        return 0
    return min(START_SIZE_FACTOR * def_length, START_LIMIT_BP)


def meets_matching_criteria(
    def_start: int, def_length: int, row_start: int, row_length: int
) -> bool:
    """Decide whether a row's start and length fit a definition's.

    A fixed test, not a score. A definition under 30 bp is fitted only by a
    row at the same position and of the same length. A definition of 30 bp or
    more, at every size, is fitted by a row whose start is within twice the
    definition's size, and never more than 300 bp, and whose length is within
    0.2 x the definition's size. Positions are compared as written. Both
    limits are inclusive, and the length limit is tested in whole numbers so
    that no rounding takes part.

    The test says nothing about the kind of event; whether the row and the
    definition are the same kind is decided separately. It reads nothing but
    the four numbers: no depth, support or quality figure of the row.

    Args:
        def_start (int): Position of the definition, as the database writes it.
        def_length (int): Absolute length of the definition in bp.
        row_start (int): Position of the row, as the file writes it.
        row_length (int): Absolute length of the row in bp.

    Returns:
        bool: True if the row meets the criteria for this definition.

    Example:
        A 24 bp definition and a 26 bp row 20 bp after it; then a 224 kb
        definition with a row 75 bp longer at its position, and with a row
        26,387 bp before it.

        >>> meets_matching_criteria(45730325, 24, 45730345, 26)
        False
        >>> meets_matching_criteria(143858891, 224000, 143858891, 224075)
        True
        >>> meets_matching_criteria(143858891, 224000, 143832504, 200240)
        False
    """
    start_difference = abs(row_start - def_start)
    length_difference = abs(row_length - def_length)
    if def_length < EXACT_BELOW_BP:
        return start_difference == 0 and length_difference == 0
    return (
        start_difference <= start_allowance(def_length)
        and LENGTH_SIZE_DIVISOR * length_difference <= def_length
    )


# A duplication and an insertion are one kind of event, at every size and
# whichever of the two the definition or the row is written as.
_DUP_AND_INS = frozenset({"DUP", "INS"})
# A row or definition typed INDEL states sequence of equal length on both
# sides, and may be either a deletion or an insertion.
_INDEL_MEETS = frozenset({"DEL", "INS", "INDEL"})


def same_kind(def_type: str, row_type: str) -> bool:
    """Decide whether a row is the kind of event a definition describes.

    A row is the kind its file says it is. Equal types are one kind, and so
    are a duplication and an insertion. A type of INDEL meets a deletion, an
    insertion or another INDEL. Nothing else is the same kind: a breakend row
    or a copy-number row is not a deletion, whatever it spans.

    Types are compared as written, in upper case as the reader supplies them.

    Args:
        def_type (str): Type of the definition (DEL, INS, DUP, ...).
        row_type (str): Type of the row (DEL, INS, DUP, BND, CNV, ...).

    Returns:
        bool: True if the row may be compared with the definition at all.

    Example:
        >>> same_kind("INS", "DUP"), same_kind("DUP", "INS")
        (True, True)
        >>> same_kind("DEL", "BND"), same_kind("DEL", "DUP")
        (False, False)
    """
    if def_type == row_type:
        return True
    if def_type in _DUP_AND_INS and row_type in _DUP_AND_INS:
        return True
    if "INDEL" in (def_type, row_type):
        return def_type in _INDEL_MEETS and row_type in _INDEL_MEETS
    return False


def positions_to_compare(
    def_type: str,
    def_start: int,
    def_length: int,
    row_type: str,
    row_start: int,
    row_end: int,
) -> tuple[int, int]:
    """Choose the definition position and the row position to compare.

    Positions are compared as written, with one exception for a duplication
    met by an insertion. A duplication covers an interval and the copy may be
    written as an insertion at either end of it, so:

      - a DUP row against an insertion definition is taken at whichever end of
        the row's interval is nearer the definition;
      - an insertion row against a DUP definition is compared with whichever
        end of the definition's interval is nearer the row.

    Every other pairing, DUP with DUP and insertion with insertion included,
    is compared start to start.

    Args:
        def_type (str): Type of the definition.
        def_start (int): Position of the definition, as the database writes it.
        def_length (int): Absolute length of the definition in bp.
        row_type (str): Type of the row.
        row_start (int): Position of the row, as the file writes it.
        row_end (int): End of the row, as the file writes it.

    Returns:
        tuple[int, int]: The definition position and the row position to pass
        to :func:`meets_matching_criteria` as the two starts.

    Example:
        A DUP row whose interval ends where an insertion is defined; then an
        insertion row at the far end of a 119 kb DUP definition.

        >>> positions_to_compare("INS", 5000, 400, "DUP", 4600, 5000)
        (5000, 5000)
        >>> positions_to_compare("DUP", 143999961, 119000, "INS", 144118961, 144118961)
        (144118961, 144118961)
    """
    if def_type == "INS" and row_type == "DUP":
        nearer = min((row_start, row_end), key=lambda p: (abs(p - def_start), p))
        return def_start, nearer
    if def_type == "DUP" and row_type == "INS":
        ends = (def_start, def_start + def_length)
        nearer = min(ends, key=lambda p: (abs(p - row_start), p))
        return nearer, row_start
    return def_start, row_start


# A recorded form of a definition: the rows that ruled carriers of it have, kept
# for a definition whose carriers do not meet the criteria from its own token.
# Forms live in a file beside the database, one line per form.
#
# A line of kind EXCHANGE_FORM_KIND is one half of an exchange between two
# genes that was observed as junctions and not as a row of its own: the line
# of the deletion token holds the stretch replaced, the line of the insertion
# token the stretch given. Its start and end are the positions of the two
# junctions in that gene, as the rows write them, and its length is the end
# minus the start. Such a line marks its token as observed like any other
# line. No single row is ever matched through it.
FORMS_FILE = "sv_forms.tsv"
FORM_MARGIN_BP = 300  # each range of a form is widened by this at both ends
FORM_BUILDS = ("GRCh37", "GRCh38")
EXCHANGE_FORM_KIND = "BND"
LOSS_FORM_KIND = "LOSS"  # recorded from rows that state a loss from depth alone
GAIN_FORM_KIND = "GAIN"  # recorded from rows that state a gain from depth alone
# The rows of a run cover at least four fifths (0.8 x) of the shape they fit.
RUN_COVER_PARTS, RUN_COVER_OF = 4, 5
FORM_ROW_KINDS = (
    "DEL",
    "DUP",
    "INS",
    EXCHANGE_FORM_KIND,
    LOSS_FORM_KIND,
    GAIN_FORM_KIND,
)
FORM_COLUMNS = (
    "build",
    "chrom",
    "token",
    "row_kind",
    "start_low",
    "start_high",
    "end_low",
    "end_high",
    "length_low",
    "length_high",
    "carriers",
    "examples",
    "input",
    "ruled",
    "note",
)
_FORM_RANGES = ("start", "end", "length")
_FORM_NEVER_EMPTY = ("chrom", "token", "examples", "input", "ruled")


class SvFormsFileError(ValueError):
    """The forms file cannot be read exactly as it is written."""


@dataclass(slots=True, frozen=True)
class SvForm:
    """One recorded form of one database token in one genome build.

    The six range figures are the lowest and highest seen in the rows of ruled
    carriers. The rest says where the form comes from and is never tested.

    Attributes:
        build (str): Genome build the positions are in.
        chrom (str): Chromosome name (no ``chr`` prefix).
        token (str): Database token the form belongs to, as the database
            writes it for that build.
        row_kind (str): Type of the rows observed (DEL, DUP or INS);
            ``LOSS_FORM_KIND`` or ``GAIN_FORM_KIND`` for rows that state a
            loss or a gain of copies from depth alone, whose edges are where
            the depth changes and not where a junction lies; or
            ``EXCHANGE_FORM_KIND`` for one half of an exchange observed as
            junctions. For that kind the start and end are the positions of
            the exchange's two junctions in one gene and the length is the end
            minus the start.
        start_low (int): Lowest row start among the carriers.
        start_high (int): Highest row start among the carriers.
        end_low (int): Lowest row end among the carriers.
        end_high (int): Highest row end among the carriers.
        length_low (int): Shortest row among the carriers, in bp.
        length_high (int): Longest row among the carriers, in bp.
        carriers (int): Number of ruled carrier rows the ranges come from.
        examples (str): Carrier samples whose rows can be looked at.
        input_kind (str): Kind of input the rows came from (column ``input``).
        ruled (str): When, and by whom, the carriers were ruled.
        note (str): Why the form differs from the token. May be empty.
        line (int): Line of the forms file the form was read from.
    """

    build: str
    chrom: str
    token: str
    row_kind: str
    start_low: int
    start_high: int
    end_low: int
    end_high: int
    length_low: int
    length_high: int
    carriers: int
    examples: str
    input_kind: str
    ruled: str
    note: str
    line: int


def fits_form(
    form: SvForm, row_type: str, row_start: int, row_end: int, row_length: int
) -> bool:
    """Decide whether a row is written in a recorded form of a definition.

    The row fits when it is the form's kind and its start, its end and its
    length are each inside the form's range, widened by ``FORM_MARGIN_BP`` at
    both ends. The limits are inclusive. All three are tested: where a row's
    position slides, its start and end alone allow a far wider span of
    lengths than any carrier has.

    A form of kind ``EXCHANGE_FORM_KIND`` is fitted by no row, a breakend row
    included: it records an exchange assembled from two junctions, and one
    row states one junction at most.

    A form of kind ``LOSS_FORM_KIND`` or ``GAIN_FORM_KIND`` is fitted only by
    a row of that kind, which is a row that states a loss or a gain from depth
    alone (``form_kind_of_row``). Such a row fits no form of another kind, and
    a deletion or duplication row fits no form of these: a depth edge and a
    junction are different measurements of one event.

    Build and chromosome are not tested here. The caller looks forms up by
    chromosome and token, in the table that ``load_forms`` returns for the
    build in use. The kind of input a form was recorded from is not tested
    anywhere: forms of one definition are alternatives.

    Args:
        form (SvForm): The recorded form.
        row_type (str): Kind of the row as forms name it (DEL, DUP, INS,
            LOSS, GAIN, ...): ``form_kind_of_row``.
        row_start (int): Position of the row, as written.
        row_end (int): End of the row, as written.
        row_length (int): Absolute length of the row in bp.

    Returns:
        bool: True if the row fits the form.

    Example:
        A form recorded from 70.3 kb deletion rows whose start slides over
        3.6 kb. A carrier's row fits; a row with a fitting start and end and
        a length no carrier has does not.

        >>> form = SvForm(
        ...     build="GRCh38", chrom="1", token="25272547_DEL_59419",
        ...     row_kind="DEL", start_low=25264201, start_high=25267784,
        ...     end_low=25334526, end_high=25338112, length_low=70314,
        ...     length_high=70476, carriers=315, examples="HG00129",
        ...     input_kind="long reads", ruled="2026-12-02", note="", line=2,
        ... )
        >>> fits_form(form, "DEL", 25265487, 25335808, 70321)
        True
        >>> fits_form(form, "DEL", 25264201, 25338112, 73911)
        False
        >>> fits_form(form, "DUP", 25265487, 25335808, 70321)
        False
    """
    if form.row_kind == EXCHANGE_FORM_KIND or row_type != form.row_kind:
        return False
    return (
        _inside_widened(row_start, form.start_low, form.start_high)
        and _inside_widened(row_end, form.end_low, form.end_high)
        and _inside_widened(row_length, form.length_low, form.length_high)
    )


def form_kind_of_row(event: "SvEvent") -> str:
    """Give the kind a row has when it is compared with a recorded form.

    Returns:
        str: ``LOSS_FORM_KIND`` or ``GAIN_FORM_KIND`` for a row that states a
        loss or a gain from depth alone (``depth_direction``); the row's type
        for any other row.

    Example:
        >>> def row(kind, alt):
        ...     return SvEvent(
        ...         chrom="1", pos=25273063, end=25331683, svtype=kind, svlen=0,
        ...         alt=alt, id="r", qual="50", variant="v", info={},
        ...     )
        >>> form_kind_of_row(row("CNV", "<DEL>")), form_kind_of_row(row("CNV", "<DUP>"))
        ('LOSS', 'GAIN')
        >>> form_kind_of_row(row("DEL", "<DEL>")), form_kind_of_row(row("CNV", "<CNV>"))
        ('DEL', 'CNV')
    """
    return {LOSS: LOSS_FORM_KIND, GAIN: GAIN_FORM_KIND}.get(
        depth_direction(event), event.svtype
    )


def _inside_widened(value: int, low: int, high: int) -> bool:
    """True if a figure is inside a form's range widened by the margin."""
    return low - FORM_MARGIN_BP <= value <= high + FORM_MARGIN_BP


def load_forms_text() -> str:
    """Read the forms file from the package resources.

    Returns:
        str: The contents of the file.

    Raises:
        Exception: If the file cannot be read. A missing forms file is a
            broken install; an empty default would silently change which
            rows are matched.
    """
    resource_path = importlib.resources.files("rbceq2").joinpath(
        "resources", FORMS_FILE
    )
    return resource_path.read_text(encoding="utf-8")


def _whole_number(cell: str, column: str, where: str) -> int:
    """Read one cell as a whole number of one or more.

    Args:
        cell (str): The cell as written.
        column (str): Its column, for the message.
        where (str): File and line, for the message.

    Returns:
        int: The number.

    Raises:
        SvFormsFileError: If the cell is anything else.
    """
    if not (cell.isascii() and cell.isdigit()) or int(cell) < 1:
        raise SvFormsFileError(
            f"{where}: {column} is '{cell}', which is not a whole number of 1 or more"
        )
    return int(cell)


def parse_forms(
    text: str, defs: Iterable[SvDef], build: str
) -> dict[tuple[str, str], tuple[SvForm, ...]]:
    """Read the forms of one genome build from the text of a forms file.

    Every line is checked, whichever build it is for. A line of the build in
    use must also name a token that the database has for that build: ``defs``
    are the definitions ``load_db_defs`` read for it. Lines of the other build
    are not returned.

    Nothing is repaired. A file that cannot be read exactly is an error that
    names the line, because a form read wrongly would change which rows are
    matched without a trace. Cells are read as written, with no quoting. A
    blank line after the header holds no form and is passed over.

    Args:
        text (str): Contents of a forms file: a header line and one line per
            form, tab-separated, with the columns ``FORM_COLUMNS``.
        defs (Iterable[SvDef]): Structural definitions of the build in use.
        build (str): The build in use, one of ``FORM_BUILDS``.

    Returns:
        dict[tuple[str, str], tuple[SvForm, ...]]: The forms of each token,
            keyed by chromosome (no ``chr`` prefix) and token, in file order.

    Raises:
        SvFormsFileError: If the file is empty; the header is not the expected
            one; a line has
            the wrong number of cells; a build or row kind is unknown; a figure
            is not a whole number; a low is above its high; a cell that must
            be filled is empty; a line of the build in use names a token the
            database does not have; or a form is written twice.
        ValueError: If ``build`` is not one of ``FORM_BUILDS``.
    """
    if build not in FORM_BUILDS:
        raise ValueError(f"build '{build}' is not one of {', '.join(FORM_BUILDS)}")

    known_tokens = {(d.chrom, d.raw) for d in defs}
    forms: dict[tuple[str, str], list[SvForm]] = {}
    first_seen: dict[tuple, int] = {}

    lines = text.splitlines()
    if not lines:
        raise SvFormsFileError(f"{FORMS_FILE} line 1: the file is empty")

    for line_number, line in enumerate(lines, 1):
        where = f"{FORMS_FILE} line {line_number}"
        cells = line.split("\t")
        if line_number == 1:
            if tuple(cells) != FORM_COLUMNS:
                raise SvFormsFileError(
                    f"{where}: the columns are {cells}, expected {list(FORM_COLUMNS)}"
                )
            continue
        if not line.strip():
            continue
        if len(cells) != len(FORM_COLUMNS):
            raise SvFormsFileError(
                f"{where}: {len(cells)} cells, expected {len(FORM_COLUMNS)}"
            )
        row = dict(zip(FORM_COLUMNS, cells))

        if row["build"] not in FORM_BUILDS:
            raise SvFormsFileError(
                f"{where}: build '{row['build']}' is not one of "
                f"{', '.join(FORM_BUILDS)}"
            )
        if row["row_kind"] not in FORM_ROW_KINDS:
            raise SvFormsFileError(
                f"{where}: row_kind '{row['row_kind']}' is not one of "
                f"{', '.join(FORM_ROW_KINDS)}"
            )
        for column in _FORM_NEVER_EMPTY:
            if not row[column].strip():
                raise SvFormsFileError(f"{where}: {column} is empty")

        figures: dict[str, int] = {}
        for name in _FORM_RANGES:
            low = _whole_number(row[f"{name}_low"], f"{name}_low", where)
            high = _whole_number(row[f"{name}_high"], f"{name}_high", where)
            if low > high:
                raise SvFormsFileError(
                    f"{where}: {name}_low {low} is above {name}_high {high}"
                )
            figures[f"{name}_low"] = low
            figures[f"{name}_high"] = high
        carriers = _whole_number(row["carriers"], "carriers", where)

        chrom = row["chrom"].removeprefix("chr").removeprefix("CHR")
        identity = (
            row["build"],
            chrom,
            row["token"],
            row["row_kind"],
            *sorted(figures.items()),
        )
        if identity in first_seen:
            raise SvFormsFileError(
                f"{where}: the same form as line {first_seen[identity]}"
            )
        first_seen[identity] = line_number

        if row["build"] != build:
            continue
        if (chrom, row["token"]) not in known_tokens:
            raise SvFormsFileError(
                f"{where}: token '{row['token']}' on chromosome {chrom} is not a "
                f"structural definition of the database for {build}"
            )
        forms.setdefault((chrom, row["token"]), []).append(
            SvForm(
                build=row["build"],
                chrom=chrom,
                token=row["token"],
                row_kind=row["row_kind"],
                carriers=carriers,
                examples=row["examples"],
                input_kind=row["input"],
                ruled=row["ruled"],
                note=row["note"],
                line=line_number,
                **figures,
            )
        )

    return {key: tuple(found) for key, found in forms.items()}


def load_forms(
    defs: Iterable[SvDef], build: str
) -> dict[tuple[str, str], tuple[SvForm, ...]]:
    """Read the forms of one genome build from the file shipped beside the database.

    Args:
        defs (Iterable[SvDef]): Structural definitions of the build in use.
        build (str): The build in use, one of ``FORM_BUILDS``.

    Returns:
        dict[tuple[str, str], tuple[SvForm, ...]]: As ``parse_forms``.

    Raises:
        SvFormsFileError: As ``parse_forms``.
    """
    return parse_forms(load_forms_text(), defs, build)


# Coding exons. The database writes a large event as a position and a size, and
# those were set at the resolution of exons: such a token starts and ends at
# coding exons, and the true breakpoints lie in the introns either side. The
# exons a row changes can therefore be compared with the exons a definition
# changes where their positions cannot. The exons live in a file beside the
# database, one line per coding exon, for both genome builds.
EXONS_FILE = "coding_exons.tsv"
EXON_COLUMNS = (
    "build",
    "gene",
    "chrom",
    "strand",
    "transcript",
    "coding_exon",
    "start",
    "end",
)
_EXON_NEVER_EMPTY = ("gene", "chrom", "transcript")


class CodingExonsFileError(ValueError):
    """The coding exons file cannot be read exactly as it is written."""


@dataclass(slots=True, frozen=True, order=True)
class CodingExon:
    """One coding exon of one gene in one genome build.

    The fields are ordered so that exons sort by place on the chromosome.

    Attributes:
        chrom (str): Chromosome name (no ``chr`` prefix).
        start (int): First coding base of the exon (1-based).
        end (int): Last coding base of the exon (1-based, inclusive).
        gene (str): Gene name.
        number (int): Number of the exon among the gene's coding exons, from 1
            in the direction of the transcript. An exon with no coding base is
            not counted.
    """

    chrom: str
    start: int
    end: int
    gene: str
    number: int


class CodingExons:
    """The coding exons of one genome build.

    Built by ``parse_coding_exons``; the exons are kept per chromosome in
    order of position, so every answer comes back in the same order.
    """

    def __init__(self, build: str, exons: Iterable[CodingExon]) -> None:
        """Keep the exons of one build.

        Args:
            build (str): The build the positions are in.
            exons (Iterable[CodingExon]): Its coding exons, in any order.
        """
        self.build = build
        by_chrom: dict[str, list[CodingExon]] = defaultdict(list)
        for exon in exons:
            by_chrom[exon.chrom].append(exon)
        self._by_chrom = {
            chrom: tuple(sorted(found)) for chrom, found in by_chrom.items()
        }

    def __len__(self) -> int:
        """Number of coding exons held."""
        return sum(len(found) for found in self._by_chrom.values())

    def genes(self) -> tuple[str, ...]:
        """Names of the genes held, in alphabetical order."""
        return tuple(
            sorted({e.gene for found in self._by_chrom.values() for e in found})
        )

    def of_gene(self, gene: str) -> tuple[CodingExon, ...]:
        """Give every coding exon of one gene, in order of position.

        Example:
            >>> exons = CodingExons("GRCh38", [
            ...     CodingExon("1", 25284573, 25284759, "RHD", 2),
            ...     CodingExon("1", 25272548, 25272695, "RHD", 1),
            ...     CodingExon("1", 25408683, 25408869, "RHCE", 2),
            ... ])
            >>> [e.number for e in exons.of_gene("RHD")], exons.of_gene("XK")
            ([1, 2], ())
        """
        return tuple(
            exon
            for found in self._by_chrom.values()
            for exon in found
            if exon.gene == gene
        )

    def touched(self, chrom: str, first: int, last: int) -> tuple[CodingExon, ...]:
        """Give the coding exons with at least one base in a stretch.

        Args:
            chrom (str): Chromosome, with or without a ``chr`` prefix.
            first (int): First base of the stretch (1-based).
            last (int): Last base of the stretch (inclusive).

        Returns:
            tuple[CodingExon, ...]: The exons, in order of position. Empty if
                the stretch holds no coding base of a gene in the table.

        Example:
            The first two coding exons of a gene on the forward strand. A
            stretch that ends one base short of the second exon touches the
            first alone.

            >>> exons = CodingExons("GRCh38", [
            ...     CodingExon("1", 25272548, 25272695, "RHD", 1),
            ...     CodingExon("1", 25284573, 25284759, "RHD", 2),
            ... ])
            >>> [e.number for e in exons.touched("chr1", 25272000, 25284572)]
            [1]
            >>> [e.number for e in exons.touched("1", 25272695, 25284573)]
            [1, 2]
            >>> exons.touched("1", 25272696, 25284572)
            ()
        """
        return tuple(
            exon
            for exon in self._by_chrom.get(_without_chr(chrom), ())
            if exon.end >= first and exon.start <= last
        )


def describe_exons(exons: Iterable[CodingExon]) -> str:
    """Write a set of coding exons in one word, for the debug record.

    Genes come in order of position and each gene's exons as runs of numbers.
    The text holds no space, so it can stand as one value on a log line.

    Args:
        exons (Iterable[CodingExon]): Exons, as ``CodingExons.touched`` gives
            them.

    Returns:
        str: For example ``GYPE:1-3,GYPB:1-5``; empty for no exon.

    Example:
        >>> describe_exons([
        ...     CodingExon("4", 143999411, 143999449, "GYPB", 3),
        ...     CodingExon("4", 144001185, 144001283, "GYPB", 2),
        ...     CodingExon("4", 144101300, 144101400, "GYPA", 5),
        ...     CodingExon("4", 144104000, 144104100, "GYPA", 3),
        ... ])
        'GYPB:2-3,GYPA:3+5'
    """
    numbers: dict[str, list[int]] = {}
    for exon in sorted(exons):
        numbers.setdefault(exon.gene, []).append(exon.number)
    genes = []
    for gene, found in numbers.items():
        runs: list[list[int]] = []
        for number in sorted(set(found)):
            if runs and number == runs[-1][1] + 1:
                runs[-1][1] = number
            else:
                runs.append([number, number])
        genes.append(
            f"{gene}:"
            + "+".join(
                str(low) if low == high else f"{low}-{high}" for low, high in runs
            )
        )
    return ",".join(genes)


def load_coding_exons_text() -> str:
    """Read the coding exons file from the package resources.

    Returns:
        str: The contents of the file.

    Raises:
        Exception: If the file cannot be read. A missing file is a broken
            install; an empty default would silently change which rows are
            matched.
    """
    resource_path = importlib.resources.files("rbceq2").joinpath(
        "resources", EXONS_FILE
    )
    return resource_path.read_text(encoding="utf-8")


def _exon_number(cell: str, column: str, where: str) -> int:
    """Read one cell of the coding exons file as a whole number of one or more.

    Args:
        cell (str): The cell as written.
        column (str): Its column, for the message.
        where (str): File and line, for the message.

    Returns:
        int: The number.

    Raises:
        CodingExonsFileError: If the cell is anything else.
    """
    if not (cell.isascii() and cell.isdigit()) or int(cell) < 1:
        raise CodingExonsFileError(
            f"{where}: {column} is '{cell}', which is not a whole number of 1 or more"
        )
    return int(cell)


def parse_coding_exons(text: str, build: str) -> CodingExons:
    """Read the coding exons of one genome build from the text of the file.

    Every line is checked, whichever build it is for; lines of the other build
    are not returned. The lines of one gene in one build are one transcript:
    they name one chromosome, one strand and one transcript, their numbers run
    from 1 without a gap in file order, and each exon lies after the one
    before it in the direction of the transcript.

    Nothing is repaired. A file that cannot be read exactly is an error that
    names the line, because an exon read wrongly would change which rows are
    matched without a trace. Cells are read as written, with no quoting. A
    blank line after the header holds no exon and is passed over.

    Args:
        text (str): Contents of a coding exons file: a header line and one
            line per coding exon, tab-separated, with the columns
            ``EXON_COLUMNS``.
        build (str): The build in use, one of ``FORM_BUILDS``.

    Returns:
        CodingExons: The coding exons of the build in use.

    Raises:
        CodingExonsFileError: If the file is empty; the header is not the
            expected one; a line has the wrong number of cells; a build or
            strand is unknown; a figure is not a whole number; a start is
            above its end; a cell that must be filled is empty; a gene's
            lines disagree on chromosome, strand or transcript; its numbers
            do not run from 1 without a gap; or an exon does not lie after
            the one before it.
        ValueError: If ``build`` is not one of ``FORM_BUILDS``.
    """
    if build not in FORM_BUILDS:
        raise ValueError(f"build '{build}' is not one of {', '.join(FORM_BUILDS)}")

    lines = text.splitlines()
    if not lines:
        raise CodingExonsFileError(f"{EXONS_FILE} line 1: the file is empty")

    # Last line read of each gene in each build: what the next must follow.
    last_of_gene: dict[tuple[str, str], tuple[dict[str, str], CodingExon, int]] = {}
    kept: list[CodingExon] = []

    for line_number, line in enumerate(lines, 1):
        where = f"{EXONS_FILE} line {line_number}"
        cells = line.split("\t")
        if line_number == 1:
            if tuple(cells) != EXON_COLUMNS:
                raise CodingExonsFileError(
                    f"{where}: the columns are {cells}, expected {list(EXON_COLUMNS)}"
                )
            continue
        if not line.strip():
            continue
        if len(cells) != len(EXON_COLUMNS):
            raise CodingExonsFileError(
                f"{where}: {len(cells)} cells, expected {len(EXON_COLUMNS)}"
            )
        row = dict(zip(EXON_COLUMNS, cells))

        if row["build"] not in FORM_BUILDS:
            raise CodingExonsFileError(
                f"{where}: build '{row['build']}' is not one of "
                f"{', '.join(FORM_BUILDS)}"
            )
        if row["strand"] not in ("+", "-"):
            raise CodingExonsFileError(
                f"{where}: strand '{row['strand']}' is not + or -"
            )
        for column in _EXON_NEVER_EMPTY:
            if not row[column].strip():
                raise CodingExonsFileError(f"{where}: {column} is empty")
        number = _exon_number(row["coding_exon"], "coding_exon", where)
        start = _exon_number(row["start"], "start", where)
        end = _exon_number(row["end"], "end", where)
        if start > end:
            raise CodingExonsFileError(f"{where}: start {start} is above end {end}")

        exon = CodingExon(
            chrom=_without_chr(row["chrom"]),
            start=start,
            end=end,
            gene=row["gene"],
            number=number,
        )
        gene = (row["build"], row["gene"])
        before = last_of_gene.get(gene)
        if before is None:
            if number != 1:
                raise CodingExonsFileError(
                    f"{where}: the first line of {row['gene']} in {row['build']} "
                    f"is coding exon {number}, not 1"
                )
        else:
            before_row, before_exon, before_line = before
            for column in ("chrom", "strand", "transcript"):
                if row[column] != before_row[column]:
                    raise CodingExonsFileError(
                        f"{where}: {column} of {row['gene']} is '{row[column]}', "
                        f"but '{before_row[column]}' on line {before_line}"
                    )
            if number != before_exon.number + 1:
                raise CodingExonsFileError(
                    f"{where}: coding exon {number} of {row['gene']} follows "
                    f"coding exon {before_exon.number} on line {before_line}"
                )
            after = (
                start > before_exon.end
                if row["strand"] == "+"
                else end < before_exon.start
            )
            if not after:
                raise CodingExonsFileError(
                    f"{where}: coding exon {number} of {row['gene']} does not lie "
                    f"after coding exon {before_exon.number} on line {before_line} "
                    f"in the direction of the transcript"
                )
        last_of_gene[gene] = (row, exon, line_number)

        if row["build"] == build:
            kept.append(exon)

    return CodingExons(build, kept)


def load_coding_exons(build: str) -> CodingExons:
    """Read the coding exons of one genome build from the file shipped beside the database.

    Args:
        build (str): The build in use, one of ``FORM_BUILDS``.

    Returns:
        CodingExons: As ``parse_coding_exons``.

    Raises:
        CodingExonsFileError: As ``parse_coding_exons``.
    """
    return parse_coding_exons(load_coding_exons_text(), build)


@dataclass(slots=True)
class MatchResult:
    """One row matched to one definition.

    Attributes:
        db (SvDef): Database definition that was matched.
        vcf (SvEvent): The row selected as the match.
        distance (int): How far the row is from what it was matched to, in bp:
            ``pos_delta + len_delta``. Lower is closer.
        pos_delta (int): Difference in start, in bp. From the definition's
            token when the row met the criteria from the token or was matched
            by its exons; from the form's range of starts (0 inside it) when
            it fitted a form. Always 0 for a row that states a loss or a gain
            from depth alone and was matched by its exons: such a row is not
            compared with a token's position.
        len_delta (int): Difference in length, in bp, measured the same way.
        variant (str): The row as the variant table writes it.
        form (SvForm | None): The recorded form the row fitted, or None.
        exons (tuple[CodingExon, ...]): The coding exons the row and the
            definition both hold, when the row was matched by them: the best
            guess for a definition never observed. Empty otherwise.
        agreeing (tuple[SvEvent, ...]): Rows that state a loss or a gain from
            depth alone, were matched to the same definition and give the
            genotype this row gives. They are not entered; the debug record
            names them. Empty where there is none.
        beside (tuple[SvEvent, ...]): The loss rows in the facing gene that a
            whole-gene deletion was read through
            (``deletions_beside_exchanges``). Empty otherwise.
        beside_exons (tuple[CodingExon, ...]): The coding exons those rows
            hold in the facing gene.
        alike (tuple[str, ...]): The alleles of the other definitions the row
            was matched to by its exons, where it was matched by them to
            several and kept for this one (``select_best_per_vcf``). The debug
            record names them. Empty otherwise.
        written (SvEvent | None): The row as the file writes it, where a pair
            of definitions or a run of loss rows took some of the copies it
            has lost and ``vcf`` holds the copies left
            (``rows_alone_beside_pairs``, ``rows_alone_inside_runs``). For a
            run, the run as its rows give it, where ``vcf`` holds the copies a
            longer run left it, or holds copies added from rows of it that
            fit a shape of the same definition without the others
            (``alone``). None otherwise.
        to_runs (int): How many of the copies ``written`` has lost went to
            runs of loss rows (``rows_alone_inside_runs``). 0 otherwise.
        alone (tuple[MatchResult, ...]): For a run, the matches of its rows
            that fit a recorded shape of the same definition without the
            others: one row alone, or a shorter run of them. The run is
            entered for them (``SvMatcher.match``). Empty otherwise.
    """

    db: SvDef
    vcf: SvEvent
    distance: int
    pos_delta: int
    len_delta: int
    variant: str
    form: SvForm | None = None
    exons: tuple[CodingExon, ...] = ()
    agreeing: tuple[SvEvent, ...] = ()
    beside: tuple[SvEvent, ...] = ()
    beside_exons: tuple[CodingExon, ...] = ()
    alike: tuple[str, ...] = ()
    written: SvEvent | None = None
    to_runs: int = 0
    alone: tuple["MatchResult", ...] = ()

    @property
    def matched_by(self) -> str:
        """Say how the row was matched, for the debug record.

        Returns:
            str: ``token``; the forms file and line of the form it fitted,
            followed by ``+lost_beside(...)`` with the exons lost in the
            facing gene where it was read through such a loss; or
            ``best_guess_exons(...)`` with the coding exons it was matched by.
        """
        if self.form is not None and self.beside:
            return (
                f"form({FORMS_FILE}:{self.form.line})"
                f"+lost_beside({describe_exons(self.beside_exons)})"
            )
        if self.form is not None:
            return f"form({FORMS_FILE}:{self.form.line})"
        if self.exons:
            return f"best_guess_exons({describe_exons(self.exons)})"
        return "token"

    def __repr__(self) -> str:
        return (
            f"MatchResult(distance={self.distance}, pos_delta={self.pos_delta}, "
            f"len_delta={self.len_delta}, matched_by='{self.matched_by}', "
            f"db_id='{self.db.id}', db_raw='{self.db.raw}', "
            f"vcf_variant='{self.vcf.variant}')"
        )


def _beyond_range(value: int, low: int, high: int) -> int:
    """How far a figure lies outside a range, in bp; 0 inside it."""
    if value < low:
        return low - value
    if value > high:
        return value - high
    return 0


@dataclass(slots=True)
class SvMatcher:
    """Match structural rows to database definitions by fixed criteria.

    A row is matched to a definition in one of three ways:

      - from the token: the row is the definition's kind (``same_kind``) and
        its start and length meet ``meets_matching_criteria`` against the
        definition's own position and size;
      - through a form: the row fits a recorded form of the definition
        (``fits_form``). A row that states a loss or a gain from depth alone
        fits only a form recorded from such rows;
      - by its exons, the best guess for a definition never observed: the row
        is the definition's kind, holds exactly the coding exons the
        definition holds, and its length is within 0.2 x the definition's
        size (``_same_exons``).

    A row that states a loss or a gain from depth alone has no breakpoints, so
    it is never compared with a token's position. It is matched through a
    form recorded from such rows where the definition has been observed, and
    by its exons where it has not: a loss to a deletion, a gain to a
    duplication (``DEPTH_ROW_STATES``). A token that belongs to a pair
    (``pair_defs``) is not matched to such a row by exons: half of a pair is
    not entered from a depth row alone, and the pair is read from a loss and
    a gain together (``losses_and_gains_of_file``).

    A loss written in pieces is matched as one loss. A run is two or more
    loss rows from depth alone that follow one another among the sample's
    loss rows, none overlapping the one before (``runs``); a gain row between
    two of them does not end it. It fits a line recorded from loss rows where
    its first start and its last end are inside the line's ranges, each
    widened by ``FORM_MARGIN_BP``, and its rows together cover at least 0.8
    of the line's length; no loss need be stated over the gaps between its
    rows. It is read with the fewest copies lost on any of its rows and
    carries every FILTER value of its rows (``run_of_rows``). A run is
    compared with such lines alone: never with a token, and never by its
    exons. Rows that fit no line together are each read on their own. Gains
    are not read in runs.

    A row is evidence of an event in the sample only where the sample calls
    an alternate allele on it (``calls_an_alternate``). A file of several
    samples has a row for every event any of them has, and a sample without
    the event is uncalled or called reference there. Where the sample calls
    an alternate allele on any row matched to a definition, the row for the
    definition is chosen among those rows alone. Where it calls one on none,
    no row is evidence of the event and none can be rival evidence: the
    closest is kept, so that the definition is entered as not called or
    called reference, and at equal distance the first by position.

    Where a typed row and a row that states a loss or a gain from depth alone
    are matched to one definition, and the sample calls an alternate allele
    on both, the typed row is the evidence, however
    close the depth row lies to its recorded shape: the typed row has the
    breakpoints. The depth row must give the same genotype
    (``genotypes_agree``); the sample is refused where it does not.

    A definition is observed when the forms file has a line for it in the
    build in use, of any kind. Such a definition is matched from its token and
    its forms alone, never by exons: its breakpoints are known, and exons
    cannot tell two events apart that hold the same ones. A line that records
    one half of an exchange (``EXCHANGE_FORM_KIND``) marks its token observed
    and is fitted by no row.

    An exchange assembled from junctions is matched to a pair of definitions
    by ``match_exchanges``, in one of two ways:

      - through the forms: both tokens of the pair have a line of kind
        ``EXCHANGE_FORM_KIND``, and the exchange fits the two lines
        (``fits_exchange_forms``);
      - by its exons, where neither token has a line of any kind: the same
        gene receives, the stretch replaced holds exactly the coding exons the
        pair's deletion holds, and the stretch given exactly those its
        insertion holds. There is no test of length.

    Nothing else is read. No depth, support, quality or FILTER figure of a row
    decides whether it is matched, and no allowance on position grows with the
    size of the event or the confidence interval a row reports.

    Attributes:
        forms (Mapping[tuple[str, str], tuple[SvForm, ...]]): The recorded
            forms of the build in use, by chromosome and token, as
            ``load_forms`` returns them. It has no default: a matcher built
            without the forms would match fewer rows without a trace. Pass an
            empty mapping to match with no definition observed.
        exons (CodingExons): The coding exons of the build in use, as
            ``load_coding_exons`` returns them. No default, for the same
            reason. Pass an empty table to match nothing by exons.
    """

    forms: Mapping[tuple[str, str], tuple[SvForm, ...]]
    exons: CodingExons
    _exons_of_token: dict[tuple[str, str], tuple[CodingExon, ...]] = field(
        default_factory=dict, init=False, repr=False, compare=False
    )

    def _length(self, ev: SvEvent) -> int:
        """Compute absolute length for a VCF event.

        Args:
            ev (SvEvent): VCF event.

        Returns:
            int: Absolute length (prefers SVLEN, else end-pos).
        """
        return abs(ev.svlen or ev.size)

    def _same_exons(
        self, db: SvDef, ev: SvEvent, row_length: int
    ) -> tuple[CodingExon, ...]:
        """Give the coding exons a row is matched to a definition by, if any.

        The best guess for a definition never observed. The database set such
        a definition's position and size at the resolution of exons, so the
        row is compared by the exons it holds and not by where it starts. All
        of these must hold:

          - the definition is a deletion or a duplication written as a size
            (``written_as_a_size``). A definition written as an insertion is
            not matched this way: its token gives a stretch without saying
            whether that is where sequence arrives or where it is copied
            from. A definition that spells out its bases is matched this way
            by a row that states a loss or a gain from depth alone, which
            cannot state bases, and only where the definition is
            ``EXACT_BELOW_BP`` or longer;
          - the forms file has no line for it, so it has not been observed;
          - the row's length is within 0.2 x the definition's size (limit
            inclusive, in whole numbers);
          - the row is a deletion or a duplication with a stretch of its own,
            or states a loss or a gain from depth alone;
          - the definition holds at least one coding exon, and the row holds
            exactly the same ones. The definition's stretch is the base after
            its position and as many bases as its size; the row's is the base
            after its position to its end.

        The caller has already found the row to be the definition's kind.

        Args:
            db (SvDef): Database definition.
            ev (SvEvent): Row of the file.
            row_length (int): Absolute length of the row in bp.

        Returns:
            tuple[CodingExon, ...]: The exons both hold, or empty if the row
            is not matched this way.
        """
        if db.svtype not in ("DEL", "DUP"):
            return ()
        if not written_as_a_size(db.raw) and not (
            depth_direction(ev) and db.length >= EXACT_BELOW_BP
        ):
            return ()
        if self.forms.get((db.chrom, db.raw)):
            return ()
        if LENGTH_SIZE_DIVISOR * abs(row_length - db.length) > db.length:
            return ()
        if ev.end <= ev.pos:
            return ()
        if ev.svtype not in ("DEL", "DUP") and not depth_direction(ev):
            return ()
        key = (db.chrom, db.raw)
        if key not in self._exons_of_token:
            self._exons_of_token[key] = self.exons.touched(
                db.chrom, db.pos + 1, db.pos + db.length
            )
        of_definition = self._exons_of_token[key]
        if not of_definition:
            return ()
        of_row = self.exons.touched(ev.chrom, ev.pos + 1, ev.end)
        return of_row if of_row == of_definition else ()

    def fit(
        self, db: SvDef, ev: SvEvent, *, in_a_pair: bool = False
    ) -> MatchResult | None:
        """Match one row to one definition: token, form or exons.

        The exons are tried only where the row does not meet the criteria
        from the token. Where the row is matched in several ways, or through
        several forms, the closest is reported; at equal distance the token
        or the exons come first, then the forms in file order.

        A row that states a loss or a gain from depth alone is matched by its
        exons to a definition of the kind it states, and its distance is its
        difference in length alone. It is not matched by exons where the
        definition's token belongs to a pair.

        A run of loss rows (``runs``) is matched through a line recorded from
        loss rows alone, and only where its rows cover enough of the line
        (``run_covers``).

        Args:
            db (SvDef): Database definition.
            ev (SvEvent): Row of the file, or the one loss a run of its rows
                states.
            in_a_pair (bool): Whether the definition's token belongs to a pair
                of definitions (``pair_defs``). ``match`` works it out from
                the definitions it is given; it is read for a depth row only.

        Returns:
            MatchResult | None: The match, or None if the row is not matched
            to the definition.
        """
        row_length = self._length(ev)
        ways: list[tuple[int, int, SvForm | None, tuple[CodingExon, ...]]] = []

        if ev.pieces:
            pass  # a run is compared with recorded depth shapes alone
        elif same_kind(db.svtype, ev.svtype):
            def_start, row_start = positions_to_compare(
                db.svtype, db.pos, db.length, ev.svtype, ev.pos, ev.end
            )
            from_token = (abs(row_start - def_start), abs(row_length - db.length))
            if meets_matching_criteria(def_start, db.length, row_start, row_length):
                ways.append((*from_token, None, ()))
            else:
                held = self._same_exons(db, ev, row_length)
                if held:
                    ways.append((*from_token, None, held))
        elif DEPTH_ROW_STATES.get(depth_direction(ev)) == db.svtype and not in_a_pair:
            held = self._same_exons(db, ev, row_length)
            if held:
                ways.append((0, abs(row_length - db.length), None, held))

        for form in self.forms.get((db.chrom, db.raw), ()):
            if ev.pieces and not run_covers(form, ev):
                continue
            if fits_form(form, form_kind_of_row(ev), ev.pos, ev.end, row_length):
                ways.append(
                    (
                        _beyond_range(ev.pos, form.start_low, form.start_high),
                        _beyond_range(row_length, form.length_low, form.length_high),
                        form,
                        (),
                    )
                )

        if not ways:
            return None
        # min keeps the first of equal distances: the token, then file order.
        pos_delta, len_delta, form, held = min(ways, key=lambda way: way[0] + way[1])
        return MatchResult(
            db=db,
            vcf=ev,
            distance=pos_delta + len_delta,
            pos_delta=pos_delta,
            len_delta=len_delta,
            variant=ev.variant,
            form=form,
            exons=held,
        )

    def match(
        self, db_defs: Iterable[SvDef], events: Iterable[SvEvent]
    ) -> list[MatchResult]:
        """Match definitions to rows and return the closest row per definition.

        Args:
            db_defs (Iterable[SvDef]): Iterable of parsed DB definitions.
            events (Iterable[SvEvent]): Iterable of VCF SV events.

        Rows on which the sample calls an alternate allele are compared with
        each other only; a row on which it calls none is kept for a
        definition only where no row matched to it calls one.

        A row that states a loss or a gain from depth alone is not matched by
        its exons to a definition whose token belongs to a pair among the
        definitions given (``pair_defs``).

        The runs of loss rows of the file (``runs``) are matched beside its
        rows, each as the one loss it states. A match on a run has that loss
        as its row, and the loss names the rows it is made of (``pieces``).

        A row of a run can fit a recorded shape of the run's definition alone.
        The neighbouring loss rows say the loss goes on past that row, so the
        run is taken and the row alone is not compared with it. What the row
        has lost beyond the copies the run is read with is the same
        definition on another copy, and is added to the run's
        (``_run_before_rows_alone``). This is done only where one run stands
        as the closest once such rows are set aside and holds every one of
        them, and the definition has no typed row.

        Where rows at the same distance state different evidence, a row
        written exactly as the definition's token (same position, REF and ALT)
        is taken: it is the definition's own row, already in the variant table
        under that token. Any other such tie is refused.

        Where a definition has a typed row and a row that states a loss or a
        gain from depth alone, the closest row is chosen among the typed rows
        only. Every such depth row matched to the definition must then give
        the genotype the chosen row gives, and is kept with the match as
        agreeing.

        Returns:
            list[MatchResult]: The closest matched row per definition, ordered
            by (chrom, pos, distance). A definition no row is matched to has
            no entry.

        Raises:
            BeyondLogicError: Equally close rows have different event,
                genotype, phase or FILTER evidence, and none of them alone is
                written exactly as the definition; or a typed row and a depth
                row matched to one definition give different genotypes.
        """
        results: list[MatchResult] = []
        ev_by_chrom: dict[str, list[SvEvent]] = {}
        events = list(events)
        for ev in (*events, *self.runs(events)):
            ev_by_chrom.setdefault(ev.chrom, []).append(ev)

        db_defs = list(db_defs)
        # Half of a pair is not entered from a depth row alone.
        tokens_in_a_pair = {
            (definition.chrom, definition.raw)
            for pair in pair_defs(db_defs, self.exons)
            for definition in (pair.replaced, pair.given)
        }

        for db in db_defs:
            in_a_pair = (db.chrom, db.raw) in tokens_in_a_pair
            for ev in ev_by_chrom.get(db.chrom, []):
                found = self.fit(db, ev, in_a_pair=in_a_pair)
                if found is not None:
                    results.append(found)

        # Collect the final best distance before checking ambiguity: an eventual
        # closer row can supersede conflicting candidates encountered earlier.
        best: dict[tuple[str, str, str], list[MatchResult]] = {}
        # A definition takes its evidence from the rows on which the sample
        # calls an alternate allele. Rows on which it calls none are compared
        # only where there is no such row.
        called = {
            (r.db.id, r.db.raw, r.db.chrom)
            for r in results
            if calls_an_alternate(r.vcf)
        }
        results = [
            r
            for r in results
            if calls_an_alternate(r.vcf)
            or (r.db.id, r.db.raw, r.db.chrom) not in called
        ]
        # A definition with a typed row takes its evidence from typed rows.
        # Its depth rows are held apart and compared with the row chosen. That
        # is a comparison of evidence, so it is made only where the sample
        # calls an alternate allele.
        with_typed_row = {
            (r.db.id, r.db.raw, r.db.chrom)
            for r in results
            if not depth_direction(r.vcf)
            and (r.db.id, r.db.raw, r.db.chrom) in called
        }
        beside_typed: dict[tuple[str, str, str], list[MatchResult]] = {}
        # A loss row that fits a shape alone, or a run of loss rows that fits
        # one, whose rows are all rows of a longer run matched to the same
        # definition is set aside: the longer run is compared without it.
        in_runs: dict[tuple[str, str, str], list[frozenset[tuple]]] = {}
        for r in results:
            if r.vcf.pieces:
                in_runs.setdefault((r.db.id, r.db.raw, r.db.chrom), []).append(
                    _rows_of(r.vcf)
                )
        alone: dict[tuple[str, str, str], list[MatchResult]] = {}
        without_alone: dict[tuple[str, str, str], list[MatchResult]] = {}

        def keep_closest(table: dict, key: tuple, r: MatchResult) -> None:
            if key not in table or r.distance < table[key][0].distance:
                table[key] = [r]
            elif r.distance == table[key][0].distance:
                table[key].append(r)

        for r in results:
            key = (r.db.id, r.db.raw, r.db.chrom)
            if depth_direction(r.vcf) and key in with_typed_row:
                beside_typed.setdefault(key, []).append(r)
                continue
            keep_closest(best, key, r)
            if (
                r.form is not None
                and depth_direction(r.vcf) == LOSS
                and any(_rows_of(r.vcf) < rows for rows in in_runs.get(key, ()))
            ):
                alone.setdefault(key, []).append(r)
            else:
                keep_closest(without_alone, key, r)

        selected = []
        for key, tied in sorted(best.items()):
            run_first = self._run_before_rows_alone(
                without_alone.get(key, ()), alone.get(key, ())
            )
            if run_first is not None:
                selected.append(run_first)
                continue
            if key not in called:
                # No row is evidence of the event in this sample, so equally
                # close rows are not rival evidence: the first by position.
                tied = sorted(
                    tied,
                    key=lambda m: (m.vcf.pos, m.vcf.end, m.vcf.alt, m.vcf.id),
                )[:1]
            evidence = {self._evidence_key(match.vcf) for match in tied}
            if len(evidence) > 1:
                # A row written exactly as the definition is the definition's
                # own row: it is taken over another row at the same distance.
                own_token = f"{key[2]}:{key[1]}"
                own = [m for m in tied if m.vcf.variant == own_token]
                if len({self._evidence_key(m.vcf) for m in own}) == 1:
                    selected.append(
                        self._with_depth_rows(own[0], beside_typed.get(key, ()))
                    )
                    continue
                details = []
                for chrom, pos, end, kind, length, token, alt, gt, ps, filters in sorted(evidence):
                    details.append(
                        f"{chrom}:{pos}-{end} {kind} length={length} "
                        f"token={token} ALT={alt} GT={gt} PS={ps} "
                        f"FILTER={';'.join(filters)}"
                    )
                raise BeyondLogicError(
                    f"Equally ranked SV matches have different event or sample "
                    f"evidence for {key[0]} ({key[2]}:{key[1]}): "
                    + "; ".join(details),
                    raised_by="SvMatcher.match/ambiguous_equal_best_sv_evidence",
                )
            selected.append(
                self._with_depth_rows(tied[0], beside_typed.get(key, ()))
            )

        return sorted(selected, key=lambda r: (r.db.chrom, r.db.pos, r.distance))

    def _run_before_rows_alone(
        self, closest: Iterable[MatchResult], alone: Iterable[MatchResult]
    ) -> MatchResult | None:
        """Take a run over rows of it that fit a shape of its definition.

        The run is read with the fewest copies lost on any of its rows. A row
        of it that fits a shape of the same definition alone, or a shorter
        run of its rows that fits one, and has lost more copies than that,
        has the definition on another copy too: the run is then entered with
        those copies added, unphased, and keeps the run as its rows give it
        (``written``). A shorter run counts the fewest copies lost on any of
        its own rows. Several such rows or runs that have copies left state
        the other copy once, so the most left on any of them is added, not
        their sum.

        Args:
            closest (Iterable[MatchResult]): The closest matches to one
                definition once the matches in ``alone`` are set aside.
            alone (Iterable[MatchResult]): The matches to that definition of
                loss rows that fit a recorded shape alone, and of runs of
                loss rows that fit one, whose rows are all rows of a longer
                run matched to it.

        Returns:
            MatchResult | None: The run's match, naming the matches in
            ``alone``. None where there is none, where the closest matches
            state different evidence or are not a run, or where the run does
            not hold every row of them: the definition is then chosen as any
            other.
        """
        closest = list(closest)
        alone = sorted(
            alone, key=lambda m: (m.vcf.pos, m.vcf.end, m.vcf.alt, m.vcf.id)
        )
        if not alone or not closest:
            return None
        if len({self._evidence_key(match.vcf) for match in closest}) > 1:
            return None
        run = closest[0]
        if not run.vcf.pieces:
            return None
        rows = _rows_of(run.vcf)
        if any(not _rows_of(match.vcf) < rows for match in alone):
            return None
        taken = copies_lost(run.vcf)
        left = max(copies_lost(match.vcf) - taken for match in alone)
        if left < 1:
            return replace(run, alone=tuple(alone))
        return replace(
            run,
            vcf=_with_copies(run.vcf, taken + left),
            written=run.vcf,
            alone=tuple(alone),
        )

    def runs(self, events: Iterable[SvEvent]) -> list[SvEvent]:
        """Give the runs of loss rows that have the edges of a recorded shape.

        The rows that state a loss from depth alone in the sample are put in
        order of position, chromosome by chromosome. A row on which the
        sample calls no alternate allele states no loss in it and is left
        out. A run is two or more of these rows that follow one another, none
        starting before the end of the one before: a loss that overlaps the
        one before ends a run. A gain row is not looked at, so one that lies
        between two losses does not end a run and gives it nothing.

        A run is given where its first start and its last end are each inside
        the ranges of one line recorded from loss rows, widened by
        ``FORM_MARGIN_BP``. Whether its rows cover enough of that line is
        tested when it is matched (``fit``).

        Args:
            events (Iterable[SvEvent]): The rows of one file.

        Returns:
            list[SvEvent]: Each run as the one loss it states
            (``run_of_rows``), in order of chromosome and position.
        """
        by_chrom: dict[str, list[SvEvent]] = {}
        for row in events:
            if depth_direction(row) == LOSS and copies_lost(row) >= 1:
                by_chrom.setdefault(row.chrom, []).append(row)
        shapes: dict[str, list[SvForm]] = {}
        for (chrom, _token), forms in self.forms.items():
            for form in forms:
                if form.row_kind == LOSS_FORM_KIND:
                    shapes.setdefault(chrom, []).append(form)

        found: dict[tuple[str, int, int], list[SvEvent]] = {}
        for chrom, rows in by_chrom.items():
            rows.sort(key=lambda row: (row.pos, row.end, row.id, row.alt))
            for form in shapes.get(chrom, ()):
                for first, start in enumerate(rows):
                    if not _inside_widened(
                        start.pos, form.start_low, form.start_high
                    ):
                        continue
                    last = first
                    while (
                        last + 1 < len(rows)
                        and rows[last + 1].pos >= rows[last].end
                    ):
                        last += 1
                        if _inside_widened(
                            rows[last].end, form.end_low, form.end_high
                        ):
                            found[(chrom, first, last)] = rows[first : last + 1]
        stated = (run_of_rows(found[key]) for key in sorted(found))
        return [run for run in stated if run is not None]

    def _with_depth_rows(
        self, chosen: MatchResult, depth_matches: Iterable[MatchResult]
    ) -> MatchResult:
        """Compare a typed row chosen for a definition with its depth rows.

        Args:
            chosen (MatchResult): The typed row chosen for the definition.
            depth_matches (Iterable[MatchResult]): The rows that state a loss
                or a gain from depth alone and were matched to the same
                definition.

        Returns:
            MatchResult: ``chosen``, with the depth rows as ``agreeing``.

        Raises:
            BeyondLogicError: A depth row gives a genotype other than the
                chosen row's.
        """
        rows = sorted(
            (match.vcf for match in depth_matches),
            key=lambda row: (row.pos, row.end, row.alt, row.id),
        )
        if not rows:
            return chosen
        differing = [row for row in rows if not genotypes_agree(chosen.vcf, row)]
        if differing:
            raise BeyondLogicError(
                f"A typed row and a depth row are both matched to "
                f"{chosen.db.id} ({chosen.db.chrom}:{chosen.db.raw}) and give "
                f"different genotypes: {chosen.vcf.svtype} {chosen.vcf.chrom}:"
                f"{chosen.vcf.pos}-{chosen.vcf.end} "
                f"GT={genotype_read(chosen.vcf)}; "
                + "; ".join(describe_depth_row(row) for row in differing),
                raised_by="SvMatcher.match/typed_row_and_depth_row_for_one_definition",
            )
        return replace(chosen, agreeing=tuple(rows))

    def _exons_of(self, definition: SvDef) -> tuple[CodingExon, ...]:
        """The coding exons a definition written as a size holds."""
        key = (definition.chrom, definition.raw)
        if key not in self._exons_of_token:
            self._exons_of_token[key] = self.exons.touched(
                definition.chrom, definition.pos + 1, definition.pos + definition.length
            )
        return self._exons_of_token[key]

    def exchange_forms(self, pair: ExchangeDef) -> tuple[tuple[SvForm, SvForm], ...]:
        """Give the recorded forms of a pair: one form for each of its tokens.

        A pair is observed as an exchange when both its tokens have a line of
        kind ``EXCHANGE_FORM_KIND``. Where each has several, the first line of
        one token goes with the first of the other, and so on in file order.

        Args:
            pair (ExchangeDef): A pair of definitions.

        Returns:
            tuple[tuple[SvForm, SvForm], ...]: For each recorded form of the
            pair, the form of the stretch replaced and that of the stretch
            given. Empty for a pair not observed as an exchange.

        Raises:
            SvFormsFileError: The two tokens do not have the same number of
                such lines, so a line has no partner.
        """
        replaced, given = (
            tuple(
                form
                for form in self.forms.get((definition.chrom, definition.raw), ())
                if form.row_kind == EXCHANGE_FORM_KIND
            )
            for definition in (pair.replaced, pair.given)
        )
        if len(replaced) != len(given):
            raise SvFormsFileError(
                f"{FORMS_FILE}: an exchange is recorded by a {EXCHANGE_FORM_KIND} "
                f"line for each of its two tokens; {pair.replaced.raw} has "
                f"{len(replaced)} and {pair.given.raw} has {len(given)}"
            )
        return tuple(zip(replaced, given))

    def fit_exchange(
        self, pair: ExchangeDef, exchange: Exchange
    ) -> (
        tuple[
            tuple[SvForm, SvForm] | None,
            tuple[tuple[CodingExon, ...], tuple[CodingExon, ...]],
        ]
        | None
    ):
        """Match one exchange to one pair: through its forms or by its exons.

        Args:
            pair (ExchangeDef): A pair of definitions.
            exchange (Exchange): An assembled exchange.

        Returns:
            The forms fitted (None when matched by exons) and the coding exons
            replaced and given (empty when matched through the forms); or
            None if the exchange is not matched to the pair.
        """
        if (
            exchange.chrom != pair.replaced.chrom
            or exchange.receives != pair.receives
            or exchange.gives != pair.gives
        ):
            return None
        recorded = self.exchange_forms(pair)
        if recorded:
            for forms in recorded:
                if fits_exchange_forms(exchange, *forms):
                    return (forms, ((), ()))
            return None
        if any(
            self.forms.get((definition.chrom, definition.raw))
            for definition in (pair.replaced, pair.given)
        ):
            return None
        of_pair = (self._exons_of(pair.replaced), self._exons_of(pair.given))
        if not of_pair[0] or not of_pair[1]:
            return None
        of_exchange = (
            self.exons.touched(exchange.chrom, *exchange.replaced),
            self.exons.touched(exchange.chrom, *exchange.given),
        )
        return (None, of_exchange) if of_exchange == of_pair else None

    def match_exchanges(
        self, pairs: Iterable[ExchangeDef], exchanges: Iterable[Exchange]
    ) -> list[ExchangeMatch]:
        """Match assembled exchanges to the pairs of definitions they state.

        Each match carries one genotype, phase set and FILTER for both tokens
        of its pair, read from every row of the exchange's junctions
        (``genotype_of_rows``, ``filter_of_rows``). An exchange matched to no
        pair is never refused, whatever its rows say.

        Args:
            pairs (Iterable[ExchangeDef]): Pairs, as ``exchange_defs`` gives
                them.
            exchanges (Iterable[Exchange]): Exchanges of one file, as
                ``assemble_exchanges`` gives them.

        Returns:
            list[ExchangeMatch]: One match per pair an exchange was matched
            to, in order of the pair's position. No allele is chosen.

        Raises:
            BeyondLogicError: The rows of a matched exchange call different
                alleles (one copy in one row, two in another); or two
                exchanges of the file are matched to one pair.
            SvFormsFileError: As ``exchange_forms``.
        """
        held = list(exchanges)
        matches: list[ExchangeMatch] = []
        for pair in pairs:
            fitted = [
                (exchange, found)
                for exchange in held
                if (found := self.fit_exchange(pair, exchange)) is not None
            ]
            if not fitted:
                continue
            name = "+".join(pair.tokens)
            if len(fitted) > 1:
                raise BeyondLogicError(
                    f"Two exchanges of one file are matched to {name}: "
                    + "; ".join(
                        f"{exchange.source} paired_by={exchange.paired_by}"
                        for exchange, _found in fitted
                    ),
                    raised_by="SvMatcher.match_exchanges/two_exchanges_for_one_pair",
                )
            (exchange, (forms, exons)), = fitted
            rows = rows_of_exchange(exchange)
            stated = genotype_of_rows(rows)
            if stated is None:
                raise BeyondLogicError(
                    f"The rows of the exchange matched to {name} call different "
                    f"alleles: "
                    + "; ".join(
                        f"{row.chrom}:{row.pos} ALT={row.alt} "
                        f"GT={row.sample_value.split(':', 1)[0]}"
                        for row in rows
                    ),
                    raised_by="SvMatcher.match_exchanges/rows_disagree_on_genotype",
                )
            matches.append(
                ExchangeMatch(
                    pair=pair,
                    exchange=exchange,
                    forms=forms,
                    exons=exons,
                    genotype=stated[0],
                    phase_set=stated[1],
                    filter_value=filter_of_rows(rows),
                )
            )
        return matches

    def _evidence_key(self, event: SvEvent) -> tuple:
        """Compare evidence used downstream without treating quality as a vote.

        Unphased genotype ordering is immaterial; chromosome-copy counts and
        phased order remain distinct. Different phase sets can provide alternative
        linkage evidence even where the called alleles agree. FILTER labels are
        compared as a set. Depth, quality, record IDs and FORMAT ordering do not
        determine which event supplies a call.
        """
        values = dict(zip(event.sample_fmt.split(":"), event.sample_value.split(":")))
        gt = values.get("GT", ".").strip()
        ps = (values.get("PS", ".").strip() or ".") if "|" in gt else "."
        if "|" not in gt:
            gt = "/".join(sorted(gt.split("/")))
        filters = tuple(sorted(set(event.filter_value.split(";"))))
        return (
            event.chrom, event.pos, event.end, event.svtype, self._length(event),
            event.variant, event.alt, gt, ps, filters,
        )


def _ci_lookup(names: list[str]) -> dict[str, str]:
    """Case-insensitive header map: lower->original.

    Args:
        names (list[str]): Column names.

    Returns:
        dict[str, str]: Mapping from lowercase column names to originals.
    """
    return {n.lower(): n for n in names}


def _looks_like_sv_token(tok: str, min_delta: int = 10) -> bool:
    """Heuristically check if a string looks like our SV token.

    Accepts:
      - word form: 25272547_del_59kb
      - sequence form: <pos>_<REF>_<ALT>, where sequences are DNA and either
        |len(ALT) - len(REF)| >= min_delta or max(len(REF), len(ALT)) >= min_delta.
    """
    if not tok or "_" not in tok:
        return False
    s = tok.strip()

    if re.match(r"^\d+_(del|dup|ins|inv|cnv)_", s, flags=re.I):
        return True

    parts = s.split("_")
    if len(parts) >= 3:
        p0, p1, p2 = parts[0], parts[1], parts[2]
        if p0.isdigit():
            dna = set("ACGTNacgtn")
            if set(p1) <= dna and set(p2) <= dna:
                delta = abs(len(p2) - len(p1))
                if delta >= min_delta or max(len(p1), len(p2)) >= min_delta:
                    return True
    return False


def load_db_defs(
    df: pd.DataFrame,
    chrom_col: str | None = None,
    svtoken_col: str | None = None,
) -> list["SvDef"]:
    """Auto-detect and load SV definitions from a pre-read DB DataFrame.

    Args:
        df (pd.DataFrame): Pre-loaded DB as a DataFrame.
        chrom_col (str | None): Column name for chromosome (case-insensitive).
        svtoken_col (str | None): Column with SV token(s); if None, scan all.

    Returns:
        list[SvDef]: Parsed structural variant definitions.
    """
    defs: list["SvDef"] = []
    token_hits = 0
    ci = _ci_lookup(df.columns.tolist())

    if chrom_col:
        chrom_key = ci.get(chrom_col.lower())
    else:
        chrom_key = ci.get("chrom") or ci.get("chr")

    if chrom_key is None:
        # Try GRCh38 scaffold columns (repo-specific fallback)
        chrom_key = ci.get("grch38") or ci.get("grch37")
        if chrom_key is None:
            return defs

    if svtoken_col:
        token_key = ci.get(svtoken_col.lower())
    else:
        token_key = None  # trigger scan-all

    allele_key = (
        ci.get("allele") or ci.get("id") or ci.get("genotype") or ci.get("name")
    )

    for _, row in df.iterrows():
        chrom = (str(row.get(chrom_key) or "")).strip()
        chrom = chrom.removeprefix("chr").removeprefix("CHR")
        if not chrom:
            continue

        candidates: list[str] = []
        if token_key:
            candidates = [str(row.get(token_key, ""))]
        else:
            for k, v in row.items():
                if not v or not isinstance(v, str):
                    continue
                if _looks_like_sv_token(v):
                    candidates.append(v)
                elif any(_looks_like_sv_token(t.strip()) for t in re.split(r"[;,]", v)):
                    candidates.append(v)

        if not candidates:
            continue

        allele_id = (
            str(row.get(allele_key) or row.get("Genotype") or "-")
            if allele_key
            else (str(row.get("Genotype") or "-"))
        )

        for raw in candidates:
            for tok in re.split(r"[;,]", raw):
                tok = tok.strip()
                if not tok or not _looks_like_sv_token(tok):
                    continue
                svd = parse_db_token(chrom, tok, db_id=str(allele_id))
                if svd:
                    defs.append(svd)
                    token_hits += 1

    return defs


@runtime_checkable
class VariantSource(Protocol):
    """Protocol for any source that yields structural variant events."""

    def events(self) -> Iterator["SvEvent"]:
        """Yield structural variant events.

        Returns:
            Iterator[SvEvent]: Sequence of parsed structural variant events.
        """
        ...


@dataclass(slots=True, frozen=True)
class ConfidenceInterval:
    """Confidence intervals for SV breakpoints.

    Attributes:
        left (int): Lower CI bound (inclusive) relative to POS/END.
        right (int): Upper CI bound (inclusive) relative to POS/END.
    """

    left: int = 0
    right: int = 0


@dataclass(slots=True, frozen=True)
class SvEvent:
    """Normalized structural variant description.

    Attributes:
        chrom (str): Chromosome name (no 'chr' prefix).
        pos (int): 1-based left-most position.
        end (int): 1-based end position.
        svtype (str): SV type (DEL, DUP, INS, INV, CNV, BND, INDEL, etc.).
        svlen (int): Signed SV length (DEL negative, DUP/INS positive). 0 if unknown.
        alt (str): ALT field from VCF.
        id (str): Variant ID from VCF.
        qual (str): QUAL column from VCF.
        info (dict[str, str]): Parsed INFO field as strings.
        cipos (ConfidenceInterval): CI around POS.
        ciend (ConfidenceInterval): CI around END.
        sample_fmt (str): Raw FORMAT column for single-sample VCFs.
        sample_value (str): Raw sample value column for single-sample VCFs.
        filter_value (str): Source row FILTER labels, or '.' if unavailable.
        pieces (tuple[SvEvent, ...]): Empty for a row of the file. For the one
            loss a run of loss rows states (``run_of_rows``), those rows in
            order of position.
    """

    chrom: str
    pos: int
    end: int
    svtype: str
    svlen: int
    alt: str
    id: str
    qual: str
    variant: str
    info: dict[str, str]
    cipos: ConfidenceInterval = field(default_factory=ConfidenceInterval)
    ciend: ConfidenceInterval = field(default_factory=ConfidenceInterval)
    sample_fmt: str = "."
    sample_value: str = "."
    filter_value: str = "."
    pieces: tuple["SvEvent", ...] = ()

    @property
    def size(self) -> int:
        """Absolute event size.

        Returns:
            int: Absolute size from `svlen` if present, else from `end - pos`.
        """
        if self.svlen != 0:
            return abs(self.svlen)
        return abs(self.end - self.pos)


def _parse_info(info: str) -> dict[str, str]:
    """Parse a VCF INFO field into a dictionary.

    Args:
        info (str): Raw INFO column.

    Returns:
        dict[str, str]: Parsed key-value pairs, with flags set to "True".
    """
    if info == "." or not info:
        return {}
    out: dict[str, str] = {}
    for info_field in info.split(";"):
        if not info_field:
            continue
        if "=" in info_field:
            k, v = info_field.split("=", 1)
            out[k] = v
        else:
            out[info_field] = "True"
    return out


def _parse_ci(val: str | None) -> ConfidenceInterval:
    """Parse a CIPOS/CIEND style value into a ConfidenceInterval.

    Args:
        val (str | None): Comma-separated 'a,b' string.

    Returns:
        ConfidenceInterval: Parsed confidence interval.
    """
    if not val:
        return ConfidenceInterval()
    try:
        a, b = val.split(",")
        return ConfidenceInterval(left=int(a), right=int(b))
    except Exception:
        return ConfidenceInterval()


def is_breakend_alt(alt: str) -> bool:
    """Is this ALT written in the bracket form of a breakend row?

    Sequence alleles and symbolic alleles hold no bracket, so a bracket
    anywhere in the ALT marks a breakend row.

    Args:
        alt (str): The ALT field.

    Returns:
        bool: True for a breakend ALT such as 'N]chr1:25399455]'.

    Example:
        >>> is_breakend_alt("N]chr1:25399455]"), is_breakend_alt("[chr1:25382768[N")
        (True, True)
        >>> is_breakend_alt("<DEL>"), is_breakend_alt("CATGAACTTACTGGG")
        (False, False)
    """
    return "[" in alt or "]" in alt


def _is_large_indel(ref: str, alt: str, threshold: int) -> bool:
    """Determine if REF/ALT implies a large indel.

    Args:
        ref (str): REF allele sequence.
        alt (str): ALT allele sequence(s), comma-separated.
        threshold (int): Minimum size threshold in bp.

    Returns:
        bool: True if large indel detected.
    """
    if alt == "." or alt == "*" or alt.startswith("<") or is_breakend_alt(alt):
        return False
    for a in alt.split(","):
        if (
            abs(len(a) - len(ref)) >= threshold
            or len(ref) >= threshold
            or len(a) >= threshold
        ):
            return True
    return False


def sequence_indel_event(
    ref: str, alt: str, min_size: int
) -> tuple[str, int, int] | None:
    """Type a row from its sequences when INFO declares no structural type.

    The one place that turns REF and ALT lengths into an event, so that the
    structural reader and any earlier row selection cannot disagree about
    which sequence rows carry one.

    Args:
        ref (str): REF allele sequence.
        alt (str): ALT field, comma-separated when several alleles are listed.
        min_size (int): Minimum size threshold in bp.

    Returns:
        tuple[str, int, int] | None: The type (DEL, INS or INDEL), the signed
        length taken from the first ALT allele, and the reference span in bp;
        None when no listed length reaches the threshold.

    Example:
        >>> sequence_indel_event("ACGTACGTACGTA", "A", 10)
        ('DEL', -12, 13)
        >>> sequence_indel_event("A", "C", 10) is None
        True
        >>> sequence_indel_event("N", "N]chr1:25399455]", 10) is None
        True
    """
    if not _is_large_indel(ref, alt, min_size):
        return None
    first_alt = alt.split(",")[0]
    delta = len(first_alt) - len(ref)
    svtype = "DEL" if delta < 0 else ("INS" if delta > 0 else "INDEL")
    return svtype, delta, max(len(ref), 1)


def untyped_row_can_emit_event(ref: str, alt: str, min_size: int) -> bool:
    """Can the structural reader emit an event for a row whose INFO names no type?

    Exact for sequence alleles: True only when SvReader would emit the row at
    this threshold. A wholly symbolic ALT is answered True without looking
    further, because its size comes from INFO, which this function is not
    given. A breakend ALT is answered True as well: the reader types such a
    row from its ALT and no size applies to it. Rows whose INFO names a type
    are outside its scope; the reader decides those from INFO.

    Args:
        ref (str): REF allele sequence.
        alt (str): ALT field, comma-separated when several alleles are listed.
        min_size (int): Minimum size threshold in bp.

    Returns:
        bool: False only if the reader is certain to emit nothing for the row.

    Example:
        >>> untyped_row_can_emit_event("ACGTACGTACGTA", "A,<NON_REF>", 10)
        True
        >>> untyped_row_can_emit_event("A", "C,<NON_REF>", 10)
        False
    """
    if (alt.startswith("<") and alt.endswith(">")) or is_breakend_alt(alt):
        return True
    inferred = sequence_indel_event(ref, alt, min_size)
    if inferred is None:
        return False
    _, svlen, span = inferred
    size = abs(svlen) if svlen != 0 else span
    return size >= min_size


_NOT_ORDINARY = frozenset("<>[]")  # a symbolic allele or a breakend


@dataclass(slots=True, frozen=True)
class ReadWindows:
    """Where an ordinary row is kept at read for the sake of a definition.

    An ordinary row is one whose ALT is written as sequence: no symbolic
    allele and no breakend. The read of a file keeps such a row only at a
    database position or when a sequence is longer than 50 characters, so a
    row of 10 to 50 bp beside a structural definition never reached the
    matcher. This holds the positions where it must: within the start
    allowance of a structural definition of 30 bp or more.

    The windows say where a row may start, and nothing about whether it will
    be matched; kind and length are the matcher's to decide.

    Attributes:
        min_size (int): The run's --min_size.
        bounds (Mapping[str, tuple[tuple[int, ...], tuple[int, ...]]]): Per
            chromosome, without a 'chr' prefix, the first and last positions
            of each window, merged where they meet and in ascending order.
    """

    min_size: int
    bounds: Mapping[str, tuple[tuple[int, ...], tuple[int, ...]]]

    def keeps(self, chrom: str, pos: int, ref: str, alt: str) -> bool:
        """Decide whether an ordinary row is kept for the matcher.

        Args:
            chrom (str): Chromosome, without a 'chr' prefix.
            pos (int): Position of the row, as the file writes it.
            ref (str): REF field.
            alt (str): ALT field, comma-separated when several alleles are
                listed.

        Returns:
            bool: True if the row is ordinary, its sequences reach min_size as
            the structural reader measures them, and it starts in a window.

        Example:
            >>> windows = read_windows(
            ...     [SvDef("1", 25300925, "INS", 37, "t", "RHD*08N.01")], 10
            ... )
            >>> windows.keeps("1", 25300956, "N", "N" + 35 * "A")
            True
            >>> windows.keeps("1", 25300956, "A", "C")
            False
            >>> windows.keeps("1", 25301000, "N", "N" + 35 * "A")
            False
        """
        if len(ref) < self.min_size and len(alt) < self.min_size:
            return False
        bounds = self.bounds.get(chrom)
        if bounds is None:
            return False
        index = bisect_right(bounds[0], pos) - 1
        if index < 0 or bounds[1][index] < pos:
            return False
        if not _NOT_ORDINARY.isdisjoint(alt):
            return False
        return untyped_row_can_emit_event(ref, alt, self.min_size)


def read_windows(db_defs: Iterable[SvDef], min_size: int) -> ReadWindows:
    """Build the windows in which an ordinary row is kept at read.

    One window per structural definition of 30 bp or more, reaching the start
    allowance of that definition to either side of its position. A definition
    under 30 bp is matched only by a row at its own position, which the read
    keeps already, so it has no window.

    Args:
        db_defs (Iterable[SvDef]): Structural definitions of the database.
        min_size (int): The run's --min_size.

    Returns:
        ReadWindows: The windows, merged per chromosome.

    Example:
        A 37 bp definition is given 74 bp to either side; a 24 bp definition
        is given nothing.

        >>> windows = read_windows(
        ...     [
        ...         SvDef("1", 25300925, "INS", 37, "t", "RHD*08N.01"),
        ...         SvDef("18", 45730325, "DEL", 24, "t", "JK*01N.09"),
        ...     ],
        ...     10,
        ... )
        >>> dict(windows.bounds)
        {'1': ((25300851,), (25300999,))}
    """
    spans: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for definition in db_defs:
        if definition.length < EXACT_BELOW_BP:
            continue
        allowed = start_allowance(definition.length)
        chrom = definition.chrom.removeprefix("chr")
        spans[chrom].append((definition.pos - allowed, definition.pos + allowed))
    bounds: dict[str, tuple[tuple[int, ...], tuple[int, ...]]] = {}
    for chrom, windows in sorted(spans.items()):
        merged: list[tuple[int, int]] = []
        for low, high in sorted(windows):
            if merged and low <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], high))
            else:
                merged.append((low, high))
        bounds[chrom] = (
            tuple(low for low, _ in merged), tuple(high for _, high in merged)
        )
    return ReadWindows(min_size=min_size, bounds=bounds)


# ---- junctions: what a breakend row states ----

KEEPS_LEFT = "left"  # the sequence up to and including the position is joined
KEEPS_RIGHT = "right"  # the sequence from the position onward is joined

_BRACKET_ALT = re.compile(
    r"^(?P<lead>[^\[\]<>,]*)(?P<bracket>[\[\]])(?P<mate>[^\[\]<>,]+)"
    r"(?P=bracket)(?P<trail>[^\[\]<>,]*)$"
)
_MATE_KEYS = ("MATEID", "MATE_ID", "MATE")


@dataclass(slots=True, frozen=True, order=True)
class JunctionEnd:
    """One end of a junction: a position and the side of it that is joined.

    Attributes:
        chrom (str): Chromosome name (no 'chr' prefix).
        pos (int): 1-based position, as the row writes it.
        side (str): KEEPS_LEFT when the sequence up to the position is joined,
            KEEPS_RIGHT when the sequence from the position onward is.
    """

    chrom: str
    pos: int
    side: str


def breakend_junction_ends(
    chrom: str, pos: int, alt: str
) -> tuple[JunctionEnd, JunctionEnd] | None:
    """Read the junction a breakend row states from its own POS and ALT.

    The ALT of a breakend row has one of four bracket forms, where t stands
    for the row's own bases and p for the other position:

    - t[p[  the sequence right of p is joined after t
    - t]p]  the sequence left of p, reversed, is joined after t
    - ]p]t  the sequence left of p is joined before t
    - [p[t  the sequence right of p, reversed, is joined before t

    So the row's own end keeps its left when t comes first and its right when
    t comes last, and the other end keeps its right for '[' and its left for
    ']'. Nothing else is read: the row is taken as written.

    Args:
        chrom (str): The row's chromosome, with or without 'chr'.
        pos (int): The row's POS.
        alt (str): The row's ALT.

    Returns:
        tuple[JunctionEnd, JunctionEnd] | None: The row's own end and the other
        end; None when the ALT is not one bracket-form allele naming a position.

    Example:
        >>> own, other = breakend_junction_ends("chr1", 25293909, "N]chr1:25399455]")
        >>> (own.pos, own.side), (other.pos, other.side)
        ((25293909, 'left'), (25399455, 'left'))
        >>> own, other = breakend_junction_ends("1", 25309851, "[chr1:25382768[N")
        >>> (own.pos, own.side), (other.pos, other.side)
        ((25309851, 'right'), (25382768, 'right'))
        >>> breakend_junction_ends("1", 25265844, "<DEL>") is None
        True
    """
    found = _BRACKET_ALT.match(alt)
    if found is None:
        return None
    lead, trail = found["lead"], found["trail"]
    if bool(lead) == bool(trail):
        return None
    mate_chrom, _, mate_pos = found["mate"].rpartition(":")
    if not mate_chrom or not mate_pos.isdigit():
        return None
    own = JunctionEnd(
        _without_chr(chrom), int(pos), KEEPS_LEFT if lead else KEEPS_RIGHT
    )
    other = JunctionEnd(
        _without_chr(mate_chrom),
        int(mate_pos),
        KEEPS_RIGHT if found["bracket"] == "[" else KEEPS_LEFT,
    )
    return own, other


def _without_chr(chrom: str) -> str:
    """Give a chromosome name without a leading 'chr'."""
    chrom = str(chrom)
    return chrom[3:] if chrom.startswith("chr") else chrom


@dataclass(slots=True, frozen=True)
class Junction:
    """Two positions joined, as one breakend row or its two mate rows state it.

    One row states a junction whole: its own position, the other position and
    the side of each that is joined. The mate row states the same junction from
    the other end, so the two rows are one junction, not two. A junction is not
    a deletion or a duplication, whatever its sides; it is matched to nothing
    by SvMatcher.

    Attributes:
        first (JunctionEnd): The lower end, by chromosome name then position.
        second (JunctionEnd): The other end.
        rows (tuple[SvEvent, ...]): The row, or the two mate rows, in file
            order. Each keeps its own genotype and FILTER; none is chosen here.
            With two rows each end is the one its own row writes.
        event_ids (tuple[str, ...]): The EVENT ids the rows carry, each once,
            in file order. The grouping the file states. It does not decide
            which rows are one junction; ``assemble_exchanges`` pairs
            junctions that share one.
    """

    first: JunctionEnd
    second: JunctionEnd
    rows: tuple[SvEvent, ...]
    event_ids: tuple[str, ...] = ()

    @property
    def ends(self) -> tuple[JunctionEnd, JunctionEnd]:
        """Both ends, lower first."""
        return (self.first, self.second)


def _named_mate(event: SvEvent) -> str:
    """Give the ID a breakend row names as its mate, or '' when it names none."""
    for key in _MATE_KEYS:
        named = event.info.get(key, "")
        if named and named != ".":
            return named.split(",")[0]
    return ""


def _stated_homology(event: SvEvent) -> int:
    """Give the length of identical sequence a row states at its junction, or 0."""
    stated = event.info.get("HOMLEN", "").split(",")[0]
    return int(stated) if stated.isdigit() else 0


def _junction(ends: Iterable[JunctionEnd], rows: tuple[SvEvent, ...]) -> Junction:
    """Build a junction with its ends in order and its rows' EVENT ids.

    A row may carry several ids, written with commas between them; each is
    kept as an id of its own.
    """
    first, second = sorted(ends)
    event_ids: list[str] = []
    for row in rows:
        for event_id in row.info.get("EVENT", "").split(","):
            if event_id and event_id != "." and event_id not in event_ids:
                event_ids.append(event_id)
    return Junction(first, second, rows, tuple(event_ids))


def junctions_of_rows(rows: Iterable[SvEvent]) -> list[Junction]:
    """Read breakend rows as junctions, the two rows of a mate pair as one.

    - A row states one junction, read by breakend_junction_ends.
    - Two rows are one junction when one names the other as its mate and the
      two state the same junction: the sides match, and each row's position
      is where the other points or away from it by exactly the homology
      length both rows state (HOMLEN). The join of such a junction can be
      written anywhere in the identical stretch, and each row writes its own
      end of it.
    - Two rows that name no mate are one junction when each states the
      other's position with the matching sides.
    - Named mates that state different junctions are two junctions.
    - A row whose mate is not among the rows is a junction on its own.
    - Rows that are not breakend rows are passed over.

    Rows are taken in the order given and a row is used once, so the result
    does not depend on anything but the rows and their order.

    Args:
        rows (Iterable[SvEvent]): Rows as SvReader types them.

    Returns:
        list[Junction]: One junction per row or mate pair, in the order of each
        junction's first row.
    """
    stated: list[tuple[SvEvent, JunctionEnd, JunctionEnd]] = []
    for row in rows:
        ends = breakend_junction_ends(row.chrom, row.pos, row.alt)
        if ends is not None:
            stated.append((row, *ends))

    by_id: dict[str, list[int]] = defaultdict(list)
    for index, (row, _, _) in enumerate(stated):
        if row.id and row.id != ".":
            by_id[row.id].append(index)

    partner_of: dict[int, int] = {}

    def join(index: int, other: int) -> None:
        partner_of[index] = other
        partner_of[other] = index

    def reciprocal(index: int, other: int, apart: int = 0) -> bool:
        _, own, far = stated[index]
        _, other_own, other_far = stated[other]
        return (
            (own.chrom, own.side) == (other_far.chrom, other_far.side)
            and (far.chrom, far.side) == (other_own.chrom, other_own.side)
            and abs(own.pos - other_far.pos) == apart
            and abs(far.pos - other_own.pos) == apart
        )

    for index, (row, _, _) in enumerate(stated):
        if index in partner_of:
            continue
        named = by_id.get(_named_mate(row), [])
        if len(named) == 1 and named[0] != index and named[0] not in partner_of:
            other = named[0]
            homology = _stated_homology(row)
            if reciprocal(index, other) or (
                homology > 0
                and homology == _stated_homology(stated[other][0])
                and reciprocal(index, other, homology)
            ):
                join(index, other)

    unnamed: dict[tuple[JunctionEnd, JunctionEnd], list[int]] = defaultdict(list)
    for index, (row, own, far) in enumerate(stated):
        if index in partner_of or _named_mate(row):
            continue
        waiting = unnamed.get((far, own), [])
        if waiting:
            join(waiting.pop(0), index)
        else:
            unnamed[(own, far)].append(index)

    found: list[Junction] = []
    for index, (row, own, far) in enumerate(stated):
        other = partner_of.get(index)
        if other is None:
            found.append(_junction((own, far), (row,)))
        elif other > index:
            found.append(_junction((own, stated[other][1]), (row, stated[other][0])))
    return found


# ---- exchanges: two junctions between two genes that face each other ----
#
# Where two near-identical genes lie on opposite strands, a stretch of one that
# is replaced by the facing stretch of the other is written as two junctions
# between them: one where the receiving gene stops and the other begins, which
# keeps the left of both positions, and one where the receiving gene resumes,
# which keeps the right of both. The lower gene receives when the junction that
# keeps the left is below the one that keeps the right in the lower gene and
# above it in the upper gene; the upper gene receives the other way round.
#
# Junctions are made into exchanges as follows. Distance decides nothing.
#
#   1. An exchange is two joins between the two genes, one of each kind.
#   2. A chain is read as one join: two junctions with at most
#      EXCHANGE_MARGIN_BP of one gene's sequence between an end that keeps its
#      right and an end that keeps its left. The join is between their other
#      ends.
#   3. Junctions that keep the same sides and whose ends are both within
#      EXCHANGE_MARGIN_BP state one join and are read once.
#   4. Joins that fit an observed exchange (a pair of forms of kind
#      EXCHANGE_FORM_KIND) are paired first, where each fits it with one
#      partner only.
#   5. Then joins that share an EVENT id are paired. Of the rest, a join is
#      paired only when it has one possible partner and that partner has only
#      it; otherwise it is paired with none.
#   6. A join is one edge of one exchange, except that joins sharing an EVENT
#      id may make two exchanges that lie on opposite sides of one join. Where
#      a join has two partners on the same side, none of the joins connected
#      to it through such pairs is paired.

EXCHANGE_MARGIN_BP = FORM_MARGIN_BP
PAIRED_AS_OBSERVED = "observed"
PAIRED_BY_ID = "same_id"
PAIRED_BY_ID_SHARED = "same_id,shared_junction"
PAIRED_NO_CHOICE = "no_choice"


@dataclass(slots=True, frozen=True)
class FacingGenes:
    """Two genes on one chromosome that lie on opposite strands, and their ground.

    A gene's ground is the stretch a junction end must lie in to count as that
    gene's. It runs from the gene's first coding base to its last, and beyond
    each by half the distance between the two genes' coding bases, so the two
    grounds meet half-way between the genes.

    Attributes:
        chrom (str): Chromosome name (no ``chr`` prefix).
        lower (str): Name of the gene at the lower positions.
        upper (str): Name of the other gene.
        lower_ground (tuple[int, int]): First and last base of the lower
            gene's ground.
        upper_ground (tuple[int, int]): First and last base of the upper
            gene's ground.
    """

    chrom: str
    lower: str
    upper: str
    lower_ground: tuple[int, int]
    upper_ground: tuple[int, int]

    def gene_at(self, chrom: str, pos: int) -> str:
        """Give the gene whose ground a position lies in, or '' for neither."""
        if _without_chr(chrom) != self.chrom:
            return ""
        if self.lower_ground[0] <= pos <= self.lower_ground[1]:
            return self.lower
        if self.upper_ground[0] <= pos <= self.upper_ground[1]:
            return self.upper
        return ""


def facing_genes(exons: CodingExons, gene_a: str, gene_b: str) -> FacingGenes:
    """Give two genes of the exon table as a facing pair, with their ground.

    Args:
        exons (CodingExons): The coding exons of the build in use.
        gene_a (str): One gene.
        gene_b (str): The other gene.

    Returns:
        FacingGenes: The pair, the lower gene first.

    Raises:
        ValueError: If a gene is not in the table or has fewer than two coding
            exons; the genes are on different chromosomes; their coding bases
            overlap; or their exons are numbered in the same direction, which
            means they do not lie on opposite strands.

    Example:
        >>> exons = CodingExons("GRCh38", [
        ...     CodingExon("1", 1000, 1100, "LOW", 1),
        ...     CodingExon("1", 3000, 3100, "LOW", 2),
        ...     CodingExon("1", 5101, 5200, "HIGH", 2),
        ...     CodingExon("1", 7000, 7100, "HIGH", 1),
        ... ])
        >>> pair = facing_genes(exons, "HIGH", "LOW")
        >>> pair.lower, pair.lower_ground, pair.upper, pair.upper_ground
        ('LOW', (0, 4100), 'HIGH', (4101, 8100))
        >>> pair.gene_at("chr1", 4100), pair.gene_at("1", 4101), pair.gene_at("1", 9000)
        ('LOW', 'HIGH', '')
    """
    found: dict[str, list[CodingExon]] = {gene_a: [], gene_b: []}
    for chrom_exons in exons._by_chrom.values():
        for exon in chrom_exons:
            if exon.gene in found:
                found[exon.gene].append(exon)
    for gene, held in found.items():
        if len(held) < 2:
            raise ValueError(
                f"{gene} has {len(held)} coding exons in the exon table; a facing "
                "pair needs two or more of each gene"
            )
    if gene_a == gene_b or found[gene_a][0].chrom != found[gene_b][0].chrom:
        raise ValueError(f"{gene_a} and {gene_b} are not two genes of one chromosome")

    def numbered_upward(held: list[CodingExon]) -> bool:
        return held[0].number < held[-1].number

    lower, upper = sorted((gene_a, gene_b), key=lambda gene: found[gene][0].start)
    lower_first, lower_last = found[lower][0].start, max(e.end for e in found[lower])
    upper_first, upper_last = found[upper][0].start, max(e.end for e in found[upper])
    if upper_first <= lower_last:
        raise ValueError(f"the coding bases of {lower} and {upper} overlap")
    if numbered_upward(found[lower]) == numbered_upward(found[upper]):
        raise ValueError(f"{lower} and {upper} do not lie on opposite strands")
    reach = (upper_first - lower_last - 1) // 2
    return FacingGenes(
        chrom=found[lower][0].chrom,
        lower=lower,
        upper=upper,
        lower_ground=(lower_first - reach, lower_last + reach),
        upper_ground=(lower_last + reach + 1, upper_last + reach),
    )


@dataclass(slots=True, frozen=True)
class JoinBetweenGenes:
    """One join between two facing genes, as one junction or more state it.

    Attributes:
        lower (JunctionEnd): The end in the lower gene's ground.
        upper (JunctionEnd): The end in the upper gene's ground. Both ends
            keep the same side.
        junctions (tuple[Junction, ...]): Every junction that states the join,
            in the order the reader gave them: the two junctions of a chain,
            and every further statement of the same join.
        stated (int): How many times the join is stated: 1, or more where a
            chain and a direct junction, or two junctions, state it.
        chain (tuple[int, int] | None): For a join first read from a chain,
            the two positions the chain's stretch of sequence lies between.
    """

    lower: JunctionEnd
    upper: JunctionEnd
    junctions: tuple[Junction, ...]
    stated: int = 1
    chain: tuple[int, int] | None = None

    @property
    def side(self) -> str:
        """The side both ends keep."""
        return self.lower.side

    @property
    def event_ids(self) -> tuple[str, ...]:
        """The EVENT ids of the junctions, each once, in order."""
        found: list[str] = []
        for junction in self.junctions:
            for event_id in junction.event_ids:
                if event_id not in found:
                    found.append(event_id)
        return tuple(found)


def joins_between(
    junctions: Iterable[Junction], genes: FacingGenes
) -> list[JoinBetweenGenes]:
    """Read junctions as the joins they state between two facing genes.

    Points 2 and 3 of the rule above. Only junctions with both ends in the
    ground of the two genes are read.

    - A junction with one end in each gene's ground, both keeping the same
      side, is a join.
    - A chain is a join: an end of one junction that keeps its right and an
      end of another that keeps its left, in the ground of one gene, with at
      most ``EXCHANGE_MARGIN_BP`` between them. The join is between the two
      other ends.
    - Joins that keep the same side and whose ends are both within
      ``EXCHANGE_MARGIN_BP`` are one join. Its ends are those of the first, with
      a direct junction before a chain and then in order of position.

    Args:
        junctions (Iterable[Junction]): Junctions of one file, as
            ``junctions_of_rows`` gives them.
        genes (FacingGenes): The two genes.

    Returns:
        list[JoinBetweenGenes]: The joins, direct junctions before chains and
        then in order of position.
    """
    held = [
        junction
        for junction in junctions
        if genes.gene_at(junction.first.chrom, junction.first.pos)
        and genes.gene_at(junction.second.chrom, junction.second.pos)
    ]
    # (is a chain, ends in order, indices of the junctions, the chain's stretch)
    read: list[
        tuple[bool, tuple[JunctionEnd, JunctionEnd], tuple[int, ...], tuple[int, int] | None]
    ] = [(False, junction.ends, (index,), None) for index, junction in enumerate(held)]
    for index, junction in enumerate(held):
        for which, end in enumerate(junction.ends):
            if end.side != KEEPS_RIGHT:
                continue
            for other_index, other in enumerate(held):
                if other_index == index:
                    continue
                for other_which, other_end in enumerate(other.ends):
                    if (
                        other_end.side != KEEPS_LEFT
                        or not 0 <= other_end.pos - end.pos <= EXCHANGE_MARGIN_BP
                        or genes.gene_at(end.chrom, end.pos)
                        != genes.gene_at(other_end.chrom, other_end.pos)
                    ):
                        continue
                    outer = (junction.ends[1 - which], other.ends[1 - other_which])
                    first, second = sorted(outer)
                    read.append(
                        (
                            True,
                            (first, second),
                            tuple(sorted((index, other_index))),
                            (end.pos, other_end.pos),
                        )
                    )

    between = sorted(
        item
        for item in read
        if item[1][0].side == item[1][1].side
        and genes.gene_at(item[1][0].chrom, item[1][0].pos) == genes.lower
        and genes.gene_at(item[1][1].chrom, item[1][1].pos) == genes.upper
    )
    kept: list[list] = []  # [lower end, upper end, indices, times stated, stretch]
    for _is_chain, (lower, upper), members, stretch in between:
        for join in kept:
            if (
                join[0].side == lower.side
                and abs(join[0].pos - lower.pos) <= EXCHANGE_MARGIN_BP
                and abs(join[1].pos - upper.pos) <= EXCHANGE_MARGIN_BP
            ):
                join[2].update(members)
                join[3] += 1
                break
        else:
            kept.append([lower, upper, set(members), 1, stretch])
    return [
        JoinBetweenGenes(
            lower=lower,
            upper=upper,
            junctions=tuple(held[index] for index in sorted(members)),
            stated=stated,
            chain=stretch,
        )
        for lower, upper, members, stated, stretch in kept
    ]


@dataclass(slots=True, frozen=True)
class Exchange:
    """A stretch of one gene replaced by the facing stretch of the other.

    The four positions are those of the two joins, as the rows write them. The
    stretch replaced is the bases strictly between its two positions; the
    stretch given runs from its first position to its last, both included.

    Attributes:
        chrom (str): Chromosome name (no ``chr`` prefix).
        receives (str): The gene that holds the exchange.
        gives (str): The gene whose stretch it now carries.
        replaced_start (int): Where the receiving gene stops.
        replaced_end (int): Where the receiving gene resumes.
        given_start (int): Lower position of the stretch given.
        given_end (int): Upper position of the stretch given.
        keeps_left (JoinBetweenGenes): The join that keeps the left of both
            positions.
        keeps_right (JoinBetweenGenes): The join that keeps the right of both.
        paired_by (str): Why the two joins are one exchange: one of
            ``PAIRED_AS_OBSERVED``, ``PAIRED_BY_ID``, ``PAIRED_BY_ID_SHARED``
            and ``PAIRED_NO_CHOICE``.
    """

    chrom: str
    receives: str
    gives: str
    replaced_start: int
    replaced_end: int
    given_start: int
    given_end: int
    keeps_left: JoinBetweenGenes
    keeps_right: JoinBetweenGenes
    paired_by: str = ""

    @property
    def replaced(self) -> tuple[int, int]:
        """First and last base of the stretch replaced."""
        return (self.replaced_start + 1, self.replaced_end - 1)

    @property
    def given(self) -> tuple[int, int]:
        """First and last base of the stretch given."""
        return (self.given_start, self.given_end)

    @property
    def junctions(self) -> tuple[Junction, ...]:
        """Every junction of both joins, each once."""
        found = list(self.keeps_left.junctions)
        for junction in self.keeps_right.junctions:
            if not any(junction is held for held in found):
                found.append(junction)
        return tuple(found)

    @property
    def source(self) -> str:
        """The two joins, the one that keeps the left first, as positions."""
        return " and ".join(
            f"{self.chrom}:{join.lower.pos}-{self.chrom}:{join.upper.pos}"
            for join in (self.keeps_left, self.keeps_right)
        )


def exchange_of_joins(
    keeps_left: JoinBetweenGenes, keeps_right: JoinBetweenGenes, genes: FacingGenes
) -> Exchange | None:
    """Give the exchange two joins state, if they state one.

    Point 1 of the rule above. The lower gene receives when the join that
    keeps the left is below the other in the lower gene and above it in the
    upper gene; the upper gene receives the other way round. Both stretches
    must hold at least one base.

    Args:
        keeps_left (JoinBetweenGenes): A join that keeps the left of its ends.
        keeps_right (JoinBetweenGenes): A join that keeps the right.
        genes (FacingGenes): The two genes.

    Returns:
        Exchange | None: The exchange, not yet paired by anything; None when
        the two joins do not state one.
    """
    if keeps_left.side != KEEPS_LEFT or keeps_right.side != KEEPS_RIGHT:
        return None
    left_low, left_high = keeps_left.lower.pos, keeps_left.upper.pos
    right_low, right_high = keeps_right.lower.pos, keeps_right.upper.pos
    if left_low < right_low and left_high > right_high:
        receives, gives = genes.lower, genes.upper
        replaced, given = (left_low, right_low), (right_high, left_high)
    elif left_low > right_low and left_high < right_high:
        receives, gives = genes.upper, genes.lower
        replaced, given = (left_high, right_high), (right_low, left_low)
    else:
        return None
    if replaced[1] - replaced[0] < 2:
        return None
    return Exchange(
        chrom=genes.chrom,
        receives=receives,
        gives=gives,
        replaced_start=replaced[0],
        replaced_end=replaced[1],
        given_start=given[0],
        given_end=given[1],
        keeps_left=keeps_left,
        keeps_right=keeps_right,
    )


def fits_exchange_forms(
    exchange: Exchange, replaced_form: SvForm, given_form: SvForm
) -> bool:
    """Decide whether an exchange is the one two forms record.

    The exchange fits when the two positions of its stretch replaced, and
    their difference, are inside the ranges of the first form, and those of
    its stretch given are inside the ranges of the second, each widened by
    ``FORM_MARGIN_BP`` at both ends. Both forms must be of kind
    ``EXCHANGE_FORM_KIND`` and on the exchange's chromosome.

    Args:
        exchange (Exchange): The exchange.
        replaced_form (SvForm): The form of the stretch replaced.
        given_form (SvForm): The form of the stretch given.

    Returns:
        bool: True if it fits both.
    """
    stretches = (
        (replaced_form, exchange.replaced_start, exchange.replaced_end),
        (given_form, exchange.given_start, exchange.given_end),
    )
    return all(
        form.row_kind == EXCHANGE_FORM_KIND
        and form.chrom == exchange.chrom
        and _inside_widened(start, form.start_low, form.start_high)
        and _inside_widened(end, form.end_low, form.end_high)
        and _inside_widened(end - start, form.length_low, form.length_high)
        for form, start, end in stretches
    )


@dataclass(slots=True, frozen=True)
class ExchangeAssembly:
    """What the junctions of one file make between two facing genes.

    Attributes:
        exchanges (tuple[Exchange, ...]): The exchanges built, in order of
            position in the lower gene.
        unpaired (tuple[tuple[JoinBetweenGenes, tuple[JoinBetweenGenes, ...]], ...]):
            Every join that is in no exchange, with the joins it could have
            been paired with (none for a join that fits no other).
    """

    exchanges: tuple[Exchange, ...]
    unpaired: tuple[tuple[JoinBetweenGenes, tuple[JoinBetweenGenes, ...]], ...]


def assemble_exchanges(
    junctions: Iterable[Junction],
    genes: FacingGenes,
    observed: Iterable[tuple[SvForm, SvForm]] = (),
) -> ExchangeAssembly:
    """Make the junctions of one file into exchanges between two facing genes.

    The rule above, points 1 to 6. Nothing is matched to a definition here,
    and no genotype, FILTER, support or quality figure of a row is read.

    Args:
        junctions (Iterable[Junction]): Junctions of one file, as
            ``junctions_of_rows`` gives them.
        genes (FacingGenes): The two genes.
        observed (Iterable[tuple[SvForm, SvForm]]): The observed exchanges of
            the two genes: for each, the form of the stretch replaced and the
            form of the stretch given. Empty to pair nothing as observed.

    Returns:
        ExchangeAssembly: The exchanges built and the joins left unpaired.
    """
    joins = joins_between(junctions, genes)
    recorded = tuple(observed)
    lefts = [index for index, join in enumerate(joins) if join.side == KEEPS_LEFT]
    rights = [index for index, join in enumerate(joins) if join.side == KEEPS_RIGHT]

    # Every pair of joins that states an exchange: (left, right, exchange).
    options: list[tuple[int, int, Exchange]] = []
    for left in lefts:
        for right in rights:
            if any(
                one is other
                for one in joins[left].junctions
                for other in joins[right].junctions
            ):
                continue
            exchange = exchange_of_joins(joins[left], joins[right], genes)
            if exchange is not None:
                options.append((left, right, exchange))

    built: list[Exchange] = []
    serves: dict[int, set[str]] = defaultdict(set)  # join -> genes it has an exchange in

    def build(left: int, right: int, exchange: Exchange, paired_by: str) -> None:
        serves[left].add(exchange.receives)
        serves[right].add(exchange.receives)
        built.append(
            Exchange(
                chrom=exchange.chrom,
                receives=exchange.receives,
                gives=exchange.gives,
                replaced_start=exchange.replaced_start,
                replaced_end=exchange.replaced_end,
                given_start=exchange.given_start,
                given_end=exchange.given_end,
                keeps_left=exchange.keeps_left,
                keeps_right=exchange.keeps_right,
                paired_by=paired_by,
            )
        )

    # Point 4: an observed exchange first. A join that fits one with two
    # partners is paired with neither here; the nearer is not taken.
    fitting = [
        option
        for option in options
        if any(fits_exchange_forms(option[2], *forms) for forms in recorded)
    ]
    for left, right, exchange in fitting:
        if (
            sum(1 for other in fitting if other[0] == left) == 1
            and sum(1 for other in fitting if other[1] == right) == 1
        ):
            build(left, right, exchange, PAIRED_AS_OBSERVED)

    # Points 5 and 6: joins that share an EVENT id. A join may have one
    # exchange on each side of it; a group of joins in which one has two
    # partners on the same side is not paired at all.
    same_id = [
        (left, right, exchange)
        for left, right, exchange in options
        if set(joins[left].event_ids) & set(joins[right].event_ids)
        and exchange.receives not in serves[left]
        and exchange.receives not in serves[right]
    ]
    group_of: dict[int, int] = {}

    def root(join: int) -> int:
        group_of.setdefault(join, join)
        while group_of[join] != join:
            group_of[join] = group_of[group_of[join]]
            join = group_of[join]
        return join

    for left, right, _exchange in same_id:
        group_of[root(left)] = root(right)
    groups: dict[int, list[tuple[int, int, Exchange]]] = defaultdict(list)
    for option in same_id:
        groups[root(option[0])].append(option)
    for group in groups.values():
        partners: dict[tuple[int, str], int] = defaultdict(int)
        for left, right, exchange in group:
            partners[(left, exchange.receives)] += 1
            partners[(right, exchange.receives)] += 1
        if max(partners.values()) > 1:
            continue
        for left, right, exchange in group:
            shared = bool(serves[left] or serves[right]) or len(group) > 1
            build(left, right, exchange, PAIRED_BY_ID_SHARED if shared else PAIRED_BY_ID)

    # Point 5, the rest: only where there is no choice.
    rest = [
        option for option in options if not serves[option[0]] and not serves[option[1]]
    ]
    for left, right, exchange in rest:
        if (
            sum(1 for other in rest if other[0] == left) == 1
            and sum(1 for other in rest if other[1] == right) == 1
        ):
            build(left, right, exchange, PAIRED_NO_CHOICE)

    unpaired = []
    for index, join in enumerate(joins):
        if serves[index]:
            continue
        could = [
            joins[right if left == index else left]
            for left, right, _exchange in options
            if index in (left, right)
        ]
        unpaired.append((join, tuple(could)))
    built.sort(
        key=lambda e: (e.keeps_left.lower, e.keeps_right.lower, e.receives)
    )
    return ExchangeAssembly(exchanges=tuple(built), unpaired=tuple(unpaired))


# ---- matching an exchange to the pair of definitions that states it ----
#
# The database writes an exchange as two tokens held by one allele: a deletion
# in the gene that receives (the stretch replaced) and an insertion in the
# other gene (the stretch given). An assembled exchange is matched to the pair,
# never to one token of it.


@dataclass(slots=True, frozen=True)
class ExchangeDef:
    """A pair of definitions that together state one exchange.

    Attributes:
        replaced (SvDef): The deletion: the stretch replaced, in the gene that
            receives. The stretch is the base after its position and as many
            bases as its size.
        given (SvDef): The insertion: the stretch given, in the other gene,
            counted the same way.
        receives (str): The gene that holds the exchange.
        gives (str): The gene whose stretch it carries.
        alleles (tuple[str, ...]): Every allele that holds both tokens, in
            order of name.
    """

    replaced: SvDef
    given: SvDef
    receives: str
    gives: str
    alleles: tuple[str, ...]

    @property
    def tokens(self) -> tuple[str, str]:
        """The two tokens as the variant table writes them, the deletion first."""
        return (
            f"{self.replaced.chrom}:{self.replaced.raw}",
            f"{self.given.chrom}:{self.given.raw}",
        )


def exchange_defs(
    db_defs: Iterable[SvDef], genes: FacingGenes, exons: CodingExons
) -> list[ExchangeDef]:
    """Give the pairs of definitions that state an exchange between two genes.

    An allele states an exchange when, of its definitions written as a size
    whose stretch lies in the ground of the two genes, exactly one is a
    deletion and exactly one an insertion, the two lie in different genes, and
    the two stretches hold coding exons of the same numbers: exons 4 to 7 of
    one gene replaced by exons 4 to 7 of the other. An allele that holds more
    of either kind, or whose two stretches hold different exons, states
    something other than one such exchange and gives no pair. Alleles that
    hold the same two tokens give one pair.

    Args:
        db_defs (Iterable[SvDef]): Definitions of the build in use, as
            ``load_db_defs`` returns them.
        genes (FacingGenes): The two genes.
        exons (CodingExons): The coding exons of the build in use.

    Returns:
        list[ExchangeDef]: The pairs, in order of the deletion's position and
        then the two tokens.
    """

    def gene_of(definition: SvDef) -> str:
        first = genes.gene_at(definition.chrom, definition.pos + 1)
        last = genes.gene_at(definition.chrom, definition.pos + definition.length)
        return first if first == last else ""

    by_allele: dict[str, list[SvDef]] = defaultdict(list)
    for definition in db_defs:
        if (
            definition.svtype in ("DEL", "INS")
            and written_as_a_size(definition.raw)
            and gene_of(definition)
        ):
            by_allele[definition.id].append(definition)

    pairs: dict[tuple[str, str], tuple[SvDef, SvDef, list[str]]] = {}
    for allele, held in by_allele.items():
        deletions = {d.raw: d for d in held if d.svtype == "DEL"}
        insertions = {d.raw: d for d in held if d.svtype == "INS"}
        if len(deletions) != 1 or len(insertions) != 1:
            continue
        (replaced,), (given,) = deletions.values(), insertions.values()
        if gene_of(replaced) == gene_of(given):
            continue
        numbers = [
            [
                exon.number
                for exon in exons.touched(d.chrom, d.pos + 1, d.pos + d.length)
            ]
            for d in (replaced, given)
        ]
        if not numbers[0] or sorted(numbers[0]) != sorted(numbers[1]):
            continue
        key = (replaced.raw, given.raw)
        pairs.setdefault(key, (replaced, given, []))[2].append(allele)
    return [
        ExchangeDef(
            replaced=replaced,
            given=given,
            receives=gene_of(replaced),
            gives=gene_of(given),
            alleles=tuple(sorted(set(alleles))),
        )
        for replaced, given, alleles in sorted(
            pairs.values(), key=lambda pair: (pair[0].pos, pair[0].raw, pair[1].raw)
        )
    ]


@dataclass(slots=True, frozen=True)
class ExchangeMatch:
    """One assembled exchange matched to one pair of definitions.

    Both tokens of the pair carry the one genotype, phase set and FILTER given
    here; they are read from every row of the exchange's junctions.

    Attributes:
        pair (ExchangeDef): The pair of definitions matched.
        exchange (Exchange): The exchange, with its junctions and their rows.
        forms (tuple[SvForm, SvForm] | None): The forms the exchange fitted,
            that of the stretch replaced first; None when matched by exons.
        exons (tuple[tuple[CodingExon, ...], tuple[CodingExon, ...]]): The
            coding exons replaced and the coding exons given, when the
            exchange was matched by them; two empty tuples otherwise.
        genotype (str): The genotype every row states. Phased, as written,
            only where every row is phased alike in one phase set; otherwise
            unphased.
        phase_set (str): The phase set of a phased genotype, or ``.``.
        filter_value (str): ``PASS`` when every row is; otherwise every other
            FILTER value the rows carry, in order, joined by ``;``.
    """

    pair: ExchangeDef
    exchange: Exchange
    forms: tuple[SvForm, SvForm] | None
    exons: tuple[tuple[CodingExon, ...], tuple[CodingExon, ...]]
    genotype: str
    phase_set: str
    filter_value: str

    @property
    def matched_by(self) -> str:
        """Say how the exchange was matched, for the debug record.

        Returns:
            str: The forms file and the lines of the two forms it fitted, or
            ``best_guess_exons(...)`` with the exons replaced, ``<`` and the
            exons given.
        """
        if self.forms is not None:
            return f"form({FORMS_FILE}:{self.forms[0].line},{self.forms[1].line})"
        return (
            f"best_guess_exons({describe_exons(self.exons[0])}"
            f"<{describe_exons(self.exons[1])})"
        )

    @property
    def source(self) -> str:
        """The two joins of the exchange, for the debug record."""
        return self.exchange.source

    @property
    def variants(self) -> tuple[str, str]:
        """The source of each token, in the form the variant table writes.

        Returns:
            tuple[str, str]: For the deletion, the two positions the stretch
            replaced lies between; for the insertion, the first and last
            position of the stretch given. Each is written as
            ``<chrom>:<position>_junctions_<position>``.
        """
        exchange = self.exchange
        return (
            f"{exchange.chrom}:{exchange.replaced_start}_junctions_"
            f"{exchange.replaced_end}",
            f"{exchange.chrom}:{exchange.given_start}_junctions_{exchange.given_end}",
        )


def rows_of_exchange(exchange: Exchange) -> tuple[SvEvent, ...]:
    """Give every row of an exchange's junctions, each once, in file order."""
    found: list[SvEvent] = []
    for junction in exchange.junctions:
        for row in junction.rows:
            if not any(row is held for held in found):
                found.append(row)
    return tuple(sorted(found, key=lambda row: (row.pos, row.id, row.alt)))


def genotype_of_rows(rows: Iterable[SvEvent]) -> tuple[str, str] | None:
    """Give the one genotype a set of rows states, with its phase set.

    Rows agree when they call the same alleles, whatever the order and whether
    phased or not: ``0/1``, ``0|1`` and ``1|0`` agree; ``0/1`` and ``1/1`` do
    not. A row with no allele called (``./.``) states nothing and is left out.
    The phase is carried only where every row is phased, written alike and in
    the same phase set.

    Args:
        rows (Iterable[SvEvent]): Rows of one event.

    Returns:
        tuple[str, str] | None: The genotype and its phase set (``.`` for an
        unphased genotype), or None where two rows call different alleles.
        ``./.`` where no row calls an allele.

    Example:
        >>> def row(gt, ps="."):
        ...     return SvEvent(
        ...         chrom="1", pos=1, end=1, svtype="BND", svlen=0, alt="N]1:9]",
        ...         id="r", qual=None, variant="", info={},
        ...         cipos=ConfidenceInterval(0, 0), ciend=ConfidenceInterval(0, 0),
        ...         sample_fmt="GT:PS", sample_value=f"{gt}:{ps}",
        ...     )
        >>> genotype_of_rows([row("0|1", "7"), row("0|1", "7")])
        ('0|1', '7')
        >>> genotype_of_rows([row("0|1", "7"), row("1|0", "7"), row("0/1")])
        ('0/1', '.')
        >>> genotype_of_rows([row("0/1"), row("1/1")]) is None
        True
        >>> genotype_of_rows([row("1/1"), row("./.")])
        ('1/1', '.')
    """
    written: list[tuple[str, str]] = []
    for row in rows:
        values = dict(zip(row.sample_fmt.split(":"), row.sample_value.split(":")))
        written.append(
            (values.get("GT", ".").strip(), values.get("PS", ".").strip() or ".")
        )
    called = [
        (gt, ps)
        for gt, ps in written
        if any(allele != "." for allele in re.split(r"[/|]", gt))
    ]
    if not called:
        return ("./.", ".")
    alleles = {tuple(sorted(re.split(r"[/|]", gt))) for gt, _ps in called}
    if len(alleles) > 1:
        return None
    if (
        len(called) == len(written)
        and len(set(called)) == 1
        and "|" in called[0][0]
    ):
        return called[0]
    return ("/".join(alleles.pop()), ".")


def filter_of_rows(rows: Iterable[SvEvent]) -> str:
    """Give the one FILTER value a set of rows carries.

    Returns:
        str: ``PASS`` when every row is; otherwise every other value the rows
        carry, each once, in order, joined by ``;``.
    """
    values = {
        value.strip()
        for row in rows
        for value in (row.filter_value or ".").split(";")
        if value.strip()
    }
    others = sorted(values - {"PASS"})
    return ";".join(others) if others else "PASS"


# The pairs of genes between which exchanges are assembled: two genes of one
# chromosome that lie on opposite strands (facing_genes).
FACING_GENE_PAIRS = (("RHD", "RHCE"),)


@dataclass(slots=True, frozen=True)
class ExchangesOfFile:
    """What one file states between two facing genes, and what it was matched to.

    Attributes:
        genes (FacingGenes): The two genes.
        assembly (ExchangeAssembly): The exchanges built from the file's
            junctions and the joins left unpaired.
        matches (tuple[ExchangeMatch, ...]): The exchanges matched to a pair
            of definitions.
    """

    genes: FacingGenes
    assembly: ExchangeAssembly
    matches: tuple[ExchangeMatch, ...]

    def match_of(self, exchange: Exchange) -> ExchangeMatch | None:
        """Give the match of one of the assembly's exchanges, if it has one."""
        for match in self.matches:
            if match.exchange is exchange:
                return match
        return None


def exchanges_of_file(
    matcher: SvMatcher,
    db_defs: Iterable[SvDef],
    junctions: Iterable[Junction],
    gene_pairs: Iterable[tuple[str, str]] = FACING_GENE_PAIRS,
) -> list[ExchangesOfFile]:
    """Assemble a file's junctions into exchanges and match them, per gene pair.

    For each pair of facing genes: the pairs of definitions are read
    (``exchange_defs``), the junctions assembled with the recorded forms of
    those pairs paired first (``assemble_exchanges``), and the exchanges
    matched (``SvMatcher.match_exchanges``).

    Args:
        matcher (SvMatcher): The matcher of the build in use.
        db_defs (Iterable[SvDef]): Definitions of the build in use.
        junctions (Iterable[Junction]): The file's junctions, as
            ``SvReader.junctions`` gives them.
        gene_pairs (Iterable[tuple[str, str]]): The pairs of facing genes.

    Returns:
        list[ExchangesOfFile]: One entry per pair of genes, in the order given.

    Raises:
        BeyondLogicError: As ``SvMatcher.match_exchanges``.
        SvFormsFileError: As ``SvMatcher.exchange_forms``.
        ValueError: As ``facing_genes``.
    """
    definitions, held = list(db_defs), list(junctions)
    found: list[ExchangesOfFile] = []
    for gene_a, gene_b in gene_pairs:
        genes = facing_genes(matcher.exons, gene_a, gene_b)
        pairs = exchange_defs(definitions, genes, matcher.exons)
        observed = [forms for pair in pairs for forms in matcher.exchange_forms(pair)]
        assembly = assemble_exchanges(held, genes, observed)
        found.append(
            ExchangesOfFile(
                genes=genes,
                assembly=assembly,
                matches=tuple(matcher.match_exchanges(pairs, assembly.exchanges)),
            )
        )
    return found


def describe_join(join: JoinBetweenGenes) -> str:
    """Write a join for the debug record: its two positions, side and ids.

    Example:
        >>> join = JoinBetweenGenes(
        ...     lower=JunctionEnd("1", 25287801, KEEPS_LEFT),
        ...     upper=JunctionEnd("1", 25405618, KEEPS_LEFT),
        ...     junctions=(),
        ... )
        >>> describe_join(join)
        '1:25287801-1:25405618(keeps=left,EVENT=.)'
    """
    return (
        f"{join.lower.chrom}:{join.lower.pos}-{join.upper.chrom}:{join.upper.pos}"
        f"(keeps={join.side},EVENT={'&'.join(join.event_ids) or '.'})"
    )


# What a row claims to have been called from, as its INFO states it: a measure
# of abundance (depth), an adjacency (a junction), or both.
CLAIM_KEY = "SVCLAIM"
CLAIM_DEPTH = "D"
CLAIM_JUNCTION = "J"
CLAIM_DEPTH_AND_JUNCTION = "DJ"
CLAIMS = (CLAIM_DEPTH, CLAIM_JUNCTION, CLAIM_DEPTH_AND_JUNCTION)
# The kind of a row called from depth alone. No definition is this kind
# (``same_kind``), so such a row is matched to nothing.
COPY_NUMBER_KIND = "CNV"
_KINDS_AN_ALT_NAMES = ("DEL", "DUP")


def claim_of(info: dict[str, str]) -> str:
    """Give the claim a row writes, or '' where it writes none.

    Args:
        info (dict[str, str]): Parsed INFO of the row.

    Returns:
        str: 'D', 'J' or 'DJ' as written. Empty where the key is absent, is the
        missing value, lists a claim for each of several alleles, or holds
        anything else: such a row is read by its type alone.

    Example:
        >>> claim_of({"SVTYPE": "CNV", "SVCLAIM": "DJ"}), claim_of({"SVTYPE": "DEL"})
        ('DJ', '')
        >>> claim_of({"SVCLAIM": "."}), claim_of({"SVCLAIM": "D,J"})
        ('', '')
    """
    written = info.get(CLAIM_KEY, "")
    return written if written in CLAIMS else ""


def kind_from_claim(typed: str, alt: str, claim: str) -> str:
    """Give the kind a row is read as, from its type, its ALT and its claim.

    The claim decides; the type decides only where no claim is written:

      - a row that claims depth alone is a copy-number row, whatever type it
        is given. Its edges are where depth changes, not where sequence is
        joined, so it is not compared with a deletion or a duplication;
      - a row that claims a junction, alone or with depth, is a row of the
        kind its ALT names where the ALT is the symbolic deletion or
        duplication, and otherwise of the type it is given;
      - a row with no claim is of the type it is given.

    Args:
        typed (str): The row's type, from INFO, its sequences or its ALT.
        alt (str): The ALT field as written.
        claim (str): The claim as ``claim_of`` gives it.

    Returns:
        str: The kind the row is read as.

    Example:
        A copy-number row that claims both; one that claims depth alone; a
        row typed as a deletion that claims depth alone; rows with no claim.

        >>> kind_from_claim("CNV", "<DEL>", "DJ"), kind_from_claim("CNV", "<DUP>", "D")
        ('DEL', 'CNV')
        >>> kind_from_claim("DEL", "<DEL>", "D"), kind_from_claim("DUP", "<DUP:TANDEM>", "J")
        ('CNV', 'DUP')
        >>> kind_from_claim("CNV", "<DEL>", ""), kind_from_claim("DEL", "<DEL>", "")
        ('CNV', 'DEL')
    """
    if claim == CLAIM_DEPTH:
        return COPY_NUMBER_KIND
    if claim and typed == COPY_NUMBER_KIND and alt.startswith("<") and alt.endswith(">"):
        named = alt.strip("<>").split(":")[0].upper()
        if named in _KINDS_AN_ALT_NAMES:
            return named
    return typed


def is_copy_number_gain(info: dict[str, str], alt: str) -> bool:
    """Decide whether a row states a gain of copies measured from depth.

    Args:
        info (dict[str, str]): Parsed INFO of the row.
        alt (str): The ALT field as written.

    Returns:
        bool: True if the ALT is the symbolic duplication and the row is a
        copy-number row: typed as one in INFO, or claiming depth, alone or
        with a junction. A duplication row that claims a junction only is not
        one: it states a junction, not a number of copies.

    Example:
        >>> is_copy_number_gain({"SVTYPE": "CNV", "SVCLAIM": "DJ"}, "<DUP>")
        True
        >>> is_copy_number_gain({"SVTYPE": "DUP", "SVCLAIM": "J"}, "<DUP:TANDEM>")
        False
        >>> is_copy_number_gain({"SVTYPE": "CNV", "SVCLAIM": "D"}, "<DEL>")
        False
    """
    if not (alt.startswith("<") and alt.endswith(">")):
        return False
    if alt.strip("<>").split(":")[0].upper() != "DUP":
        return False
    return info.get("SVTYPE") == COPY_NUMBER_KIND or claim_of(info) in (
        CLAIM_DEPTH,
        CLAIM_DEPTH_AND_JUNCTION,
    )


def genotype_of_gain(event: "SvEvent") -> str | None:
    """Give the genotype a gain row states where it leaves an allele uncalled.

    A gain written from depth says how many copies there are and that the
    extra one exists, but not what the other chromosome carries: its genotype
    has one alternate allele and the rest missing. Where the copy number is
    exactly one more than the number of alleles the genotype has, there is one
    extra copy, and one extra copy is on one chromosome: the missing alleles
    are the reference. With two or more extra copies the row does not say
    whether they are on one chromosome or more, and it is left as written.

    Args:
        event (SvEvent): A row of the file.

    Returns:
        str | None: The genotype with its missing alleles read as the
        reference, the separator kept; None where the row is not such a gain,
        writes no copy number, has no missing allele or has not exactly one
        alternate allele, or has other than one extra copy.

    Example:
        >>> def gain(gt, cn, info="SVTYPE=CNV;SVCLAIM=D", alt="<DUP>"):
        ...     return SvEvent(
        ...         chrom="4", pos=143999879, end=144119377, svtype="CNV",
        ...         svlen=119498, alt=alt, id="GAIN.1", qual="150", variant="v",
        ...         info=_parse_info(info), sample_fmt="GT:CN",
        ...         sample_value=f"{gt}:{cn}",
        ...     )
        >>> genotype_of_gain(gain("./1", "3")), genotype_of_gain(gain(".|1", "3"))
        ('0/1', '0|1')
        >>> genotype_of_gain(gain("./1", "4")), genotype_of_gain(gain("1", "2"))
        (None, None)
    """
    if not is_copy_number_gain(event.info, event.alt):
        return None
    values = dict(zip(event.sample_fmt.split(":"), event.sample_value.split(":")))
    genotype = values.get("GT", "").strip()
    alleles = re.split(r"[/|]", genotype)
    missing = alleles.count(".")
    if not missing or len(alleles) - missing != 1:
        return None
    if any(allele in ("", "0") for allele in alleles):
        return None
    try:
        copies = float(values.get("CN", ""))
    except ValueError:
        return None
    if copies != len(alleles) + 1:
        return None
    return re.sub(r"\.", "0", genotype)


LOSS = "loss"
GAIN = "gain"
# The kind of definition a depth-alone row states as a single event.
DEPTH_ROW_STATES = {LOSS: "DEL", GAIN: "DUP"}


def calls_an_alternate(event: "SvEvent") -> bool:
    """Decide whether the sample calls an alternate allele on a row.

    A row with no genotype written is taken to call one: a file with no
    genotypes lists the events of its one sample.

    Example:
        >>> def row(gt, fmt="GT:CN"):
        ...     return SvEvent(
        ...         chrom="1", pos=25273063, end=25331683, svtype="CNV", svlen=0,
        ...         alt="<DEL>", id="r", qual="50", variant="v", info={},
        ...         sample_fmt=fmt, sample_value=f"{gt}:1",
        ...     )
        >>> [calls_an_alternate(row(gt)) for gt in ("0/1", "1|1", "./1", "1")]
        [True, True, True, True]
        >>> [calls_an_alternate(row(gt)) for gt in ("./.", "0/0", ".", "0|.", "0")]
        [False, False, False, False, False]
        >>> calls_an_alternate(row("x", fmt="DP:CN"))
        True
    """
    values = _sample_values(event)
    if "GT" not in values:
        return True
    return any(
        allele not in ("", ".", "0")
        for allele in re.split(r"[/|]", values["GT"].strip())
    )


def genotype_read(event: "SvEvent") -> str:
    """Give the genotype a row is entered with.

    Returns:
        str: The genotype as written, or as ``genotype_of_gain`` reads it for
        a gain of one extra copy that leaves an allele uncalled; ``.`` where
        the row writes none.
    """
    return genotype_of_gain(event) or (
        _sample_values(event).get("GT", ".").strip() or "."
    )


def genotypes_agree(first: "SvEvent", second: "SvEvent") -> bool:
    """Decide whether two rows matched to one definition give the same genotype.

    Each genotype is taken as the row is entered with it (``genotype_read``).
    The two agree where they have the same number of alleles and call the
    same ones. The order of the alleles counts only where both rows are
    phased in one phase set; otherwise ``0/1``, ``1/0`` and ``0|1`` are one
    genotype. An allele a row leaves uncalled states nothing, and agrees with
    whatever the other row calls there.

    Example:
        >>> def row(gt, cn="2", alt="<DEL>"):
        ...     return SvEvent(
        ...         chrom="1", pos=25273063, end=25331683, svtype="CNV", svlen=0,
        ...         alt=alt, id="r", qual="50", variant="v",
        ...         info={"SVTYPE": "CNV", "SVCLAIM": "D"}, sample_fmt="GT:CN",
        ...         sample_value=f"{gt}:{cn}",
        ...     )
        >>> genotypes_agree(row("0/1"), row("0|1")), genotypes_agree(row("0/1"), row("1/1"))
        (True, False)
        >>> genotypes_agree(row("0|1"), row("1|0")), genotypes_agree(row("1"), row("1/1"))
        (False, False)
        >>> one_extra, two_extra = row("./1", "3", "<DUP>"), row("./1", "4", "<DUP>")
        >>> genotypes_agree(row("1/1"), one_extra), genotypes_agree(row("1/1"), two_extra)
        (False, True)
    """
    written = genotype_read(first), genotype_read(second)
    one, other = (re.split(r"[/|]", genotype) for genotype in written)
    if len(one) != len(other):
        return False
    phase_sets = {
        _sample_values(row).get("PS", ".").strip() or "." for row in (first, second)
    }
    if all("|" in genotype for genotype in written) and len(phase_sets) == 1:
        return all(a == b or "." in (a, b) for a, b in zip(one, other))
    called = [Counter(a for a in alleles if a != ".") for alleles in (one, other)]
    return sum((called[0] - called[1]).values()) <= other.count(".") and sum(
        (called[1] - called[0]).values()
    ) <= one.count(".")


def depth_direction(event: "SvEvent") -> str:
    """Say whether a row is a loss or a gain of copies measured from depth alone.

    A row is depth alone when it claims depth and nothing else, or writes no
    claim and is typed as a copy-number row (``kind_from_claim``). Its ALT
    names the direction: the symbolic deletion is a loss, the symbolic
    duplication a gain.

    Args:
        event (SvEvent): A row, as the reader gives it.

    Returns:
        str: ``LOSS``, ``GAIN``, or '' for a row that is not depth alone or
        whose ALT names neither direction.

    Example:
        >>> def row(kind, alt):
        ...     return SvEvent(
        ...         chrom="1", pos=25294315, end=25310557, svtype=kind, svlen=0,
        ...         alt=alt, id="r", qual="50", variant="v", info={},
        ...     )
        >>> depth_direction(row("CNV", "<DEL>")), depth_direction(row("CNV", "<DUP>"))
        ('loss', 'gain')
        >>> depth_direction(row("DEL", "<DEL>")), depth_direction(row("CNV", "<CNV>"))
        ('', '')
    """
    if event.svtype != COPY_NUMBER_KIND:
        return ""
    alt = event.alt
    if not (alt.startswith("<") and alt.endswith(">")):
        return ""
    named = alt.strip("<>").split(":")[0].upper()
    return {"DEL": LOSS, "DUP": GAIN}.get(named, "")


def _sample_values(event: "SvEvent") -> dict[str, str]:
    """The sample's fields of a row, by FORMAT key."""
    return dict(zip(event.sample_fmt.split(":"), event.sample_value.split(":")))


def _genotype_alleles(event: "SvEvent") -> list[str]:
    """The alleles of a row's genotype as written, phased or not."""
    return re.split(r"[/|]", _sample_values(event).get("GT", ".").strip())


def _row_key(row: "SvEvent") -> tuple:
    """What tells one row of a file from another."""
    return (row.chrom, row.pos, row.end, row.alt, row.id)


def _rows_of(event: "SvEvent") -> frozenset[tuple]:
    """The rows a row or a run of rows is made of, as their keys."""
    return frozenset(_row_key(row) for row in (event.pieces or (event,)))


def _with_copies(event: "SvEvent", copies: int) -> "SvEvent":
    """Give a loss row or run read with a number of copies lost, unphased.

    The genotype keeps as many alleles as it is written with; the phase set,
    where the row writes one, is set to ``.``. Every other field stays as
    written.

    Example:
        >>> row = SvEvent(
        ...     chrom="1", pos=25271073, end=25323028, svtype="CNV", svlen=0,
        ...     alt="<DEL>", id="r", qual="50", variant="v", info={},
        ...     sample_fmt="GT:CN:PS", sample_value="1|1:0:77",
        ... )
        >>> _with_copies(row, 1).sample_value
        '0/1:0:.'
    """
    values = _sample_values(event)
    alleles = len(_genotype_alleles(event))
    values["GT"] = "/".join(["0"] * (alleles - copies) + ["1"] * copies)
    if "PS" in values:
        values["PS"] = "."
    return replace(
        event,
        sample_value=":".join(values[name] for name in event.sample_fmt.split(":")),
    )


def copies_lost(event: "SvEvent") -> int:
    """Give how many copies a loss row says are lost.

    Returns:
        int: The number of alternate alleles its genotype calls. 0 where it
        calls none: the row states no loss in this sample.

    Example:
        >>> def loss(gt):
        ...     return SvEvent(
        ...         chrom="1", pos=25294315, end=25310557, svtype="CNV", svlen=0,
        ...         alt="<DEL>", id="r", qual="50", variant="v", info={},
        ...         sample_fmt="GT:CN", sample_value=f"{gt}:1",
        ...     )
        >>> copies_lost(loss("0/1")), copies_lost(loss("1/1")), copies_lost(loss("./."))
        (1, 2, 0)
    """
    return sum(1 for allele in _genotype_alleles(event) if allele not in ("", ".", "0"))


def copies_gained(event: "SvEvent") -> int:
    """Give how many extra copies a gain row says there are.

    A gain written from depth states the copies it counted. The extra copies
    are that number less the number of alleles its genotype has. A row that
    writes no copy number states one extra copy for each alternate allele its
    genotype calls.

    Returns:
        int: The extra copies. 0 where the genotype calls no alternate allele,
        or the copy number is not a whole number of copies above the number
        of alleles: the row states no gain in this sample.

    Example:
        >>> def gain(sample, fmt="GT:CN"):
        ...     return SvEvent(
        ...         chrom="1", pos=25381890, end=25399049, svtype="CNV", svlen=0,
        ...         alt="<DUP>", id="r", qual="50", variant="v", info={},
        ...         sample_fmt=fmt, sample_value=sample,
        ...     )
        >>> copies_gained(gain("./1:3")), copies_gained(gain("./1:4"))
        (1, 2)
        >>> copies_gained(gain("./.:2")), copies_gained(gain("./1:2"))
        (0, 0)
        >>> copies_gained(gain("0/1", fmt="GT")), copies_gained(gain("1", fmt="GT"))
        (1, 1)
    """
    alleles = _genotype_alleles(event)
    called = sum(1 for allele in alleles if allele not in ("", ".", "0"))
    if not called:
        return 0
    written = _sample_values(event).get("CN", "").strip()
    if written in ("", "."):
        return called
    try:
        extra = float(written) - len(alleles)
    except ValueError:
        return called
    return int(extra) if extra >= 1 and extra == int(extra) else 0


def genotype_of_run(rows: Iterable["SvEvent"]) -> tuple[str, str] | None:
    """Give the genotype and phase set of the one loss a run of rows states.

    The run is read with the fewest copies lost on any of its rows. A stretch
    lost on one copy throughout and on both copies in part is one loss on one
    copy; what the part has lost beyond that is left to another reading. The
    genotype has as many alleles as the rows' genotypes have.

    It is phased only where every row is phased in one phase set, the rows
    with the fewest copies call their alternate alleles at the same places,
    and every other row calls one at those places too.

    Args:
        rows (Iterable[SvEvent]): The loss rows of the run.

    Returns:
        tuple[str, str] | None: The genotype and its phase set (``.`` if
        unphased). None where there is no row, a row calls no alternate
        allele, or the rows' genotypes differ in their number of alleles.

    Example:
        >>> def loss(sample, pos=25271073, end=25283065):
        ...     return SvEvent(
        ...         chrom="1", pos=pos, end=end, svtype="CNV", svlen=0,
        ...         alt="<DEL>", id="r", qual="50", variant="v", info={},
        ...         sample_fmt="GT:CN:PS", sample_value=sample,
        ...     )
        >>> genotype_of_run([loss("0/1:1:."), loss("1/1:0:."), loss("0/1:1:.")])
        ('0/1', '.')
        >>> genotype_of_run([loss("1/1:0:."), loss("1/1:0:.")])
        ('1/1', '.')
        >>> genotype_of_run([loss("1|0:1:7"), loss("1|1:0:7")])
        ('1|0', '7')
        >>> genotype_of_run([loss("1|0:1:7"), loss("0|1:1:7")])
        ('0/1', '.')
        >>> genotype_of_run([loss("0/1:1:."), loss("./.:.:.")]) is None
        True
        >>> genotype_of_run([loss("0/1:1:."), loss("1:0:.")]) is None
        True
    """
    held = list(rows)
    written = [_genotype_alleles(row) for row in held]
    if not held or len({len(alleles) for alleles in written}) != 1:
        return None
    lost = [copies_lost(row) for row in held]
    copies = min(lost)
    if copies < 1:
        return None

    def places(alleles: list[str]) -> tuple[bool, ...]:
        return tuple(allele not in ("", ".", "0") for allele in alleles)

    values = [_sample_values(row) for row in held]
    phase_sets = {(value.get("PS", ".").strip() or ".") for value in values}
    fewest = {places(alleles) for alleles, n in zip(written, lost) if n == copies}
    if (
        all("|" in value.get("GT", "") for value in values)
        and len(phase_sets) == 1
        and "." not in phase_sets
        and len(fewest) == 1
    ):
        (at,) = fewest
        if all(
            called or not wanted
            for alleles in written
            for called, wanted in zip(places(alleles), at)
        ):
            return ("|".join("1" if place else "0" for place in at), phase_sets.pop())
    return ("/".join(["0"] * (len(written[0]) - copies) + ["1"] * copies), ".")


def run_of_rows(rows: Iterable["SvEvent"]) -> "SvEvent | None":
    """Give the one loss that a run of loss rows states together.

    The loss runs from the start of the first row to the end of the last. Its
    genotype is the one ``genotype_of_run`` reads; its FILTER is ``PASS``
    when every row passes and otherwise every other value the rows carry
    (``filter_of_rows``). It writes the claim its rows write where they all
    write the same one. It is written ``<chrom>:<first start>_loss_<last
    end>`` in the variant table and names its rows as ``pieces``.

    Args:
        rows (Iterable[SvEvent]): Two or more loss rows from depth alone, in
            order of position.

    Returns:
        SvEvent | None: The loss, or None where there are fewer than two rows
        or the rows give no one genotype (``genotype_of_run``).

    Example:
        >>> def loss(pos, end, sample, filter_value="PASS"):
        ...     return SvEvent(
        ...         chrom="1", pos=pos, end=end, svtype="CNV", svlen=0,
        ...         alt="<DEL>", id=f"r{pos}", qual="50", variant="v",
        ...         info={"SVCLAIM": "D"}, sample_fmt="GT:CN", sample_value=sample,
        ...         filter_value=filter_value,
        ...     )
        >>> run = run_of_rows([
        ...     loss(25271073, 25283065, "0/1:1"),
        ...     loss(25288042, 25331683, "0/1:1", "q10"),
        ... ])
        >>> run.variant, run.pos, run.end, run.sample_value, run.filter_value
        ('1:25271073_loss_25331683', 25271073, 25331683, '0/1:.', 'q10')
        >>> depth_direction(run), len(run.pieces), bases_of_run(run)
        ('loss', 2, 55633)
        >>> run_of_rows([loss(25271073, 25331683, "0/1:1")]) is None
        True
    """
    held = tuple(rows)
    read = genotype_of_run(held)
    if len(held) < 2 or read is None:
        return None
    genotype, phase_set = read
    first, last = held[0], held[-1]
    claims = {claim_of(row.info) for row in held}
    return SvEvent(
        chrom=first.chrom,
        pos=first.pos,
        end=last.end,
        svtype=COPY_NUMBER_KIND,
        svlen=0,
        alt="<DEL>",
        id=";".join(row.id for row in held),
        qual=".",
        variant=f"{first.chrom}:{first.pos}_{LOSS}_{last.end}",
        info={CLAIM_KEY: claims.pop()} if len(claims) == 1 and "" not in claims else {},
        sample_fmt="GT:PS",
        sample_value=f"{genotype}:{phase_set}",
        filter_value=filter_of_rows(held),
        pieces=held,
    )


def bases_of_run(run: "SvEvent") -> int:
    """Give how many bases the rows of a run cover: the sum of their stretches."""
    return sum(piece.end - piece.pos for piece in run.pieces)


def run_covers(form: SvForm, run: "SvEvent") -> bool:
    """Decide whether the rows of a run cover enough of a recorded shape.

    They do where together they cover at least 0.8 of the line's length
    (limit inclusive, in whole numbers). Where a line records a range of
    lengths, the longest is the one compared. Without this test a short loss
    at each end of a shape would be read as the whole of it.

    Example:
        >>> form = SvForm(
        ...     build="GRCh38", chrom="1", token="25272547_DEL_59419",
        ...     row_kind="LOSS", start_low=25271073, start_high=25271073,
        ...     end_low=25331683, end_high=25331683, length_low=60610,
        ...     length_high=60610, carriers=248, examples="HG00129",
        ...     input_kind="short reads, depth", ruled="2026-12-17", note="",
        ...     line=11,
        ... )
        >>> def run(*stretches):
        ...     return run_of_rows(
        ...         SvEvent(
        ...             chrom="1", pos=pos, end=end, svtype="CNV", svlen=0,
        ...             alt="<DEL>", id="r", qual="50", variant="v", info={},
        ...             sample_fmt="GT", sample_value="0/1",
        ...         )
        ...         for pos, end in stretches
        ...     )
        >>> run_covers(form, run((25271073, 25283065), (25292012, 25331683)))
        True
        >>> run_covers(form, run((25271073, 25283065), (25295188, 25331683)))
        False
    """
    return RUN_COVER_OF * bases_of_run(run) >= RUN_COVER_PARTS * form.length_high


def describe_run(run: "SvEvent") -> str:
    """Write the rows of a run for the debug record, joined by ``+``."""
    return "+".join(describe_depth_row(piece) for piece in run.pieces)


def runs_short_of_copies(
    matches: Iterable[MatchResult], pairs: Iterable["LossAndGainMatch"]
) -> list[MatchResult]:
    """Give the matched runs whose rows have fewer copies lost than is asked.

    Every reading of a loss row takes copies from it. A row matched alone
    takes all it has lost, or what a pair of definitions or a run has left
    it (``rows_alone_beside_pairs``, ``rows_alone_inside_runs``). A run takes,
    from each of its rows, the copies the run is read with, so a row that has
    lost more keeps the rest for one other reading; a run that lies inside a
    longer one is read with the copies the longer one left it
    (``rows_alone_inside_runs``). A loss and a gain matched
    to a pair of definitions take the copies of their genotype from the loss
    row, or those the runs that hold the row leave it
    (``pairs_beside_runs``). A depth row or run that
    agrees with a typed row counts as a reading too. A row with fewer copies
    lost than its run is read with gives what it has: the rest was counted
    from a loss in the facing gene (``deletions_beside_exchanges``).

    Where the readings of a row ask for more copies than it has lost, every
    run that holds the row is given here, to be left out; the other readings
    stand. So two runs that overlap, neither inside the other, are both left
    out where a row they share has too few copies for both: together their
    rows state one loss that fits neither shape. One reading gives way to a
    run first: a match of the row alone by its exons
    (``guesses_given_up_for_runs``).

    Args:
        matches (Iterable[MatchResult]): The matches to be entered, one for
            each row or run (``select_best_per_vcf``).
        pairs (Iterable[LossAndGainMatch]): The losses and gains matched to
            pairs of definitions (``losses_and_gains_of_file``).

    Returns:
        list[MatchResult]: The matches on runs to leave out, in the order
        given.
    """

    def key(row: SvEvent) -> tuple:
        return (row.chrom, row.pos, row.end, row.alt, row.id)

    def called(genotype: str) -> int:
        return sum(
            1 for allele in re.split(r"[/|]", genotype) if allele not in ("", ".", "0")
        )

    asked: Counter = Counter()
    has: dict[tuple, int] = {}

    def take(row: SvEvent, copies: int) -> None:
        asked[key(row)] += copies
        has[key(row)] = max(has.get(key(row), 0), copies_lost(row))

    held = list(matches)
    for match in held:
        # A row entered with the copies another reading left it has lost what
        # the file writes, not what it is entered with.
        if match.written is not None and not match.vcf.pieces:
            has[key(match.written)] = copies_lost(match.written)
        for event in (match.vcf, *match.agreeing):
            if depth_direction(event) != LOSS:
                continue
            copies = copies_lost(event)
            for row in event.pieces or (event,):
                take(row, min(copies, copies_lost(row)))
    for pair in pairs:
        take(pair.loss, called(pair.genotype))
    return [
        match
        for match in held
        if any(asked[key(row)] > has[key(row)] for row in match.vcf.pieces)
    ]


def guesses_given_up_for_runs(
    matches: Iterable[MatchResult], pairs: Iterable["LossAndGainMatch"]
) -> list[MatchResult]:
    """Give the matches by exons to leave out so that a run of loss rows is entered.

    A loss row can be asked for twice: as one of a run matched through a
    recorded shape, and alone, matched by its exons to a definition never
    observed. Where the row has fewer copies lost than the two ask for, the
    run is the better evidence: it fits a shape recorded from carriers and
    accounts for every row of it, and the match by exons is a best guess that
    accounts for one. The guess is left out and the run is entered.

    A guess is given up only where a run that holds its row is entered once
    the guess is left out. Where the run stays short of copies for another
    reason, the guess stands and the run is left out (``runs_short_of_copies``).
    A row that has lost more copies than the run is read with keeps the rest
    for the guess, which is entered with them (``rows_alone_inside_runs``),
    and nothing is given up.

    Args:
        matches (Iterable[MatchResult]): The matches to be entered, one for
            each row or run (``select_best_per_vcf``).
        pairs (Iterable[LossAndGainMatch]): The losses and gains matched to
            pairs of definitions (``losses_and_gains_of_file``).

    Returns:
        list[MatchResult]: The matches by exons to leave out, in the order
        given.
    """
    held = list(matches)
    pairs = list(pairs)
    short = runs_short_of_copies(held, pairs)
    if not short:
        return []

    def key(row: SvEvent) -> tuple:
        return (row.chrom, row.pos, row.end, row.alt, row.id)

    def rows_of(runs: list[MatchResult]) -> set[tuple]:
        return {key(piece) for run in runs for piece in run.vcf.pieces}

    in_a_short_run = rows_of(short)
    guesses = [
        match
        for match in held
        if match.exons
        and match.form is None
        and not match.vcf.pieces
        and depth_direction(match.vcf) == LOSS
        and key(match.vcf) in in_a_short_run
    ]
    if not guesses:
        return []
    without = [m for m in held if not any(m is guess for guess in guesses)]
    still_short = runs_short_of_copies(without, pairs)
    now_entered = rows_of(
        [run for run in short if not any(run is other for other in still_short)]
    )
    return [match for match in guesses if key(match.vcf) in now_entered]


@dataclass(frozen=True)
class RowBesideAPair:
    """A loss row matched alone whose lost copies a pair of definitions takes first.

    Attributes:
        match (MatchResult): The row matched alone, as it was to be entered.
        pair (LossAndGainMatch): The loss and the gain matched to a pair of
            definitions, the loss being that row.
        left (MatchResult | None): The match to enter in its place: the row
            with the copies the pair leaves it. None where the pair takes
            every copy the row has lost, and the row alone enters nothing.
    """

    match: MatchResult
    pair: "LossAndGainMatch"
    left: MatchResult | None


def rows_alone_beside_pairs(
    matches: Iterable[MatchResult], pairs: Iterable["LossAndGainMatch"]
) -> list[RowBesideAPair]:
    """Give the loss rows matched alone that are also the loss of a pair.

    A loss row can be asked for twice: alone, matched to a single definition
    through a recorded shape or by its exons, and with a gain in the facing
    gene, matched to a pair of definitions. The gain tells the two apart. A
    deletion writes none; a loss and a gain over the same exons state a
    stretch replaced. So the pair takes its copies from the row first, as many
    as its genotype calls.

    The copies the row has lost beyond those are read as the single
    definition: both copies lost and one gained is the pair on one chromosome
    and the single definition on the other. The genotype is then written with
    the copies left and unphased, since no row says which chromosome each of
    the two is on. Where the pair takes every copy, the row alone enters
    nothing.

    Only a row of the file that states a loss from depth alone is read so. A
    run of loss rows takes its copies before the pair (``pairs_beside_runs``,
    ``runs_beside_pairs``); a typed row, and a depth row that agrees with
    one, stand as they are.

    Args:
        matches (Iterable[MatchResult]): The matches to be entered, one for
            each row or run (``select_best_per_vcf``).
        pairs (Iterable[LossAndGainMatch]): The losses and gains matched to
            pairs of definitions (``losses_and_gains_of_file``).

    Returns:
        list[RowBesideAPair]: One for each such row, in the order its match
        was given.
    """

    def key(row: SvEvent) -> tuple:
        return (row.chrom, row.pos, row.end, row.alt, row.id)

    def called(genotype: str) -> int:
        return sum(
            1 for allele in re.split(r"[/|]", genotype) if allele not in ("", ".", "0")
        )

    by_loss = {key(pair.loss): pair for pair in pairs}
    found: list[RowBesideAPair] = []
    for match in matches:
        row = match.vcf
        if row.pieces or depth_direction(row) != LOSS or key(row) not in by_loss:
            continue
        pair = by_loss[key(row)]
        left = copies_lost(row) - called(pair.genotype)
        if left < 1:
            found.append(RowBesideAPair(match=match, pair=pair, left=None))
            continue
        found.append(
            RowBesideAPair(
                match=match,
                pair=pair,
                left=replace(match, vcf=_with_copies(row, left), written=row),
            )
        )
    return found


@dataclass(frozen=True)
class RowInsideRuns:
    """A loss row or run whose lost copies longer runs that hold it take first.

    Attributes:
        match (MatchResult): The row matched alone, or the run, as it was to
            be entered.
        runs (tuple[MatchResult, ...]): The matched runs of loss rows that
            hold every row of it and more, each matched to another
            definition.
        left (MatchResult | None): The match to enter in its place: the row
            or run with the copies the longer runs leave it. None where they
            take every copy it has lost, and it enters nothing.
    """

    match: MatchResult
    runs: tuple[MatchResult, ...]
    left: MatchResult | None


def rows_alone_inside_runs(
    matches: Iterable[MatchResult], left_out: Iterable[MatchResult] = ()
) -> list[RowInsideRuns]:
    """Give the loss rows and runs whose rows are all rows of a longer run.

    A loss row can be asked for twice: alone, where it fits a recorded shape
    of one definition, and as one of a run of loss rows that fits a recorded
    shape of another. The neighbouring rows tell the two apart. A deletion
    that ends at the row's edges writes no loss beside it; loss rows that go
    on to the edges of a longer shape state the longer loss. So the run takes
    its copies from the row first, as many as the run is read with.

    The copies the row has lost beyond those are read as the row alone: both
    copies lost on a row inside a run lost on one copy is the run's
    definition on one chromosome and the row's on the other. The genotype is
    then written with the copies left and unphased, since no row says which
    chromosome each of the two is on. Where the runs take every copy, the row
    alone enters nothing.

    A run of loss rows that fits a recorded shape is read the same way where
    every row of it is also a row of a longer matched run: one row alone is
    a run of one row, and how a file cuts a loss into rows does not change
    what it states. The longer run takes its copies first. The shorter run
    has lost the fewest copies lost on any of its rows, and is entered with
    what the longer run leaves of them. The longest are worked out first, so
    a run that lies inside one and holds another gives the innermost only
    what it was itself left with. Two runs that overlap, neither inside the
    other, are not read so (``runs_short_of_copies``).

    A row matched alone by its coding exons to a definition never observed
    is read so too where the runs leave it a copy: it is entered with the
    copies left. Where they leave none it is not given here; the match by
    exons then gives way to the run under ``guesses_given_up_for_runs``.
    A row or run matched in another way is not read so. A run and a row or
    shorter run of it matched to the same definition are one match already
    (``SvMatcher.match``).

    Args:
        matches (Iterable[MatchResult]): The matches to be entered, one for
            each row or run (``select_best_per_vcf``).
        left_out (Iterable[MatchResult]): Matches on runs that are not
            entered (``runs_short_of_copies``). They take nothing.

    Returns:
        list[RowInsideRuns]: One for each such row or run, in the order its
        match was given.
    """
    held = list(matches)
    left_out = list(left_out)
    runs = [
        match
        for match in held
        if match.vcf.pieces
        and depth_direction(match.vcf) == LOSS
        and not any(match is out for out in left_out)
    ]
    # What each run is read with, once the longer runs have taken theirs.
    reads = {id(run): copies_lost(run.vcf) for run in runs}
    found: dict[int, RowInsideRuns] = {}
    longest_first = sorted(
        range(len(held)), key=lambda at: (-len(_rows_of(held[at].vcf)), at)
    )
    for at in longest_first:
        match = held[at]
        event = match.vcf
        # A row matched alone by its exons, to a definition never observed.
        by_exons = bool(match.exons) and match.form is None and not event.pieces
        if (
            (match.form is None and not by_exons)
            or match.beside
            or depth_direction(event) != LOSS
            or any(match is out for out in left_out)
        ):
            continue
        holding = [run for run in runs if _rows_of(event) < _rows_of(run.vcf)]
        taken = sum(min(reads[id(run)], copies_lost(event)) for run in holding)
        if not taken:
            continue
        left = copies_lost(event) - taken
        if event.pieces:
            reads[id(match)] = max(left, 0)
        if left < 1:
            if by_exons:
                continue
            found[at] = RowInsideRuns(match=match, runs=tuple(holding), left=None)
            continue
        found[at] = RowInsideRuns(
            match=match,
            runs=tuple(holding),
            left=replace(
                match,
                vcf=_with_copies(event, left),
                written=match.written or event,
                to_runs=match.to_runs + taken,
            ),
        )
    return [found[at] for at in sorted(found)]


def _copies_called(genotype: str) -> int:
    """How many alleles of a genotype are called as an alternate."""
    return sum(
        1 for allele in re.split(r"[/|]", genotype) if allele not in ("", ".", "0")
    )


@dataclass(frozen=True)
class RunBesideAPair:
    """A run entered with copies a row of it added, which a pair takes first.

    Attributes:
        match (MatchResult): The run, as it was to be entered.
        pair (LossAndGainMatch): The loss and the gain matched to a pair of
            definitions, the loss being a row of the run that fits a shape of
            the run's definition alone.
        to_pair (int): The copies of that row that go to the pair and not to
            the run.
        left (MatchResult): The run to enter in its place.
    """

    match: MatchResult
    pair: "LossAndGainMatch"
    to_pair: int
    left: MatchResult


def runs_beside_pairs(
    matches: Iterable[MatchResult], pairs: Iterable["LossAndGainMatch"]
) -> list[RunBesideAPair]:
    """Give the runs entered with copies of a row alone that a pair takes first.

    A run of loss rows is entered with copies added where a row of it fits a
    shape of the run's definition alone and has lost more copies than the run
    is read with (``SvMatcher.match``). That row can also be, with a gain in
    the facing gene, the loss of a pair of definitions. The run takes the
    copies it is read with first (``pairs_beside_runs``) and the pair takes
    its copies before the row alone (``rows_alone_beside_pairs``). So of the
    copies the run leaves on the row the pair takes as many as its genotype
    calls, and only the rest are added to the run.

    A shorter run of the run's rows that added copies is a run, and keeps
    them before the pair. A run that a longer run has taken copies from is
    left as it is.

    Args:
        matches (Iterable[MatchResult]): The matches to be entered, one for
            each row or run (``select_best_per_vcf``).
        pairs (Iterable[LossAndGainMatch]): The losses and gains matched to
            pairs of definitions (``losses_and_gains_of_file``).

    Returns:
        list[RunBesideAPair]: One for each run entered with fewer copies
        added, in the order its match was given.
    """
    by_loss = {_row_key(pair.loss): pair for pair in pairs}
    found: list[RunBesideAPair] = []
    for match in matches:
        run = match.written
        if run is None or not run.pieces or not match.alone or match.to_runs:
            continue
        own = copies_lost(run)
        added = copies_lost(match.vcf) - own
        if added < 1:
            continue
        first: tuple["LossAndGainMatch", int] | None = None
        still = 0
        for row in match.alone:
            beyond = copies_lost(row.vcf) - own
            pair = None if row.vcf.pieces else by_loss.get(_row_key(row.vcf))
            to_pair = 0
            if pair is not None:
                to_pair = min(_copies_called(pair.genotype), max(beyond, 0))
                if to_pair and first is None:
                    first = (pair, to_pair)
            still = max(still, beyond - to_pair)
        if first is None or still == added:
            continue
        found.append(
            RunBesideAPair(
                match=match,
                pair=first[0],
                to_pair=first[1],
                left=(
                    replace(match, vcf=_with_copies(run, own + still))
                    if still
                    else replace(match, vcf=run, written=None)
                ),
            )
        )
    return found


@dataclass(frozen=True)
class PairBesideRuns:
    """A loss and a gain matched to a pair, whose loss row runs take from first.

    Attributes:
        pair (LossAndGainMatch): The loss and the gain, as they were matched.
        runs (tuple[MatchResult, ...]): The runs of loss rows to be entered
            that hold the loss row, as they are entered.
        to_runs (int): How many of the copies the pair's genotype calls the
            runs leave it without.
        left (LossAndGainMatch | None): The match to enter in its place, with
            the copies the runs leave the loss row, unphased. None where they
            leave none, and the pair enters nothing.
    """

    pair: "LossAndGainMatch"
    runs: tuple[MatchResult, ...]
    to_runs: int
    left: "LossAndGainMatch | None"


def pairs_beside_runs(
    matches: Iterable[MatchResult],
    pairs: Iterable["LossAndGainMatch"],
    left_out: Iterable[MatchResult] = (),
) -> list[PairBesideRuns]:
    """Give the pairs whose loss row is a row of a run that leaves it too few copies.

    A loss row can be asked for twice: as one of a run of loss rows that fits
    a recorded shape, and, with a gain in the facing gene, as the loss of a
    pair of definitions. The run accounts for every loss row of it; the pair
    accounts for one of them and the gain, and a stretch replaced on a copy
    leaves the rows beside it with that copy. So the run takes its copies
    from the row first, as many as it is entered with
    (``rows_alone_inside_runs``), and the pair is entered with the copies
    left where those are fewer than its genotype calls: unphased, since no
    row says which chromosome each of the two is on. Where none is left the
    pair enters nothing, and its gain is read as nothing.

    A pair whose loss row has copies enough for both is not given: it is
    entered as it was matched.

    Args:
        matches (Iterable[MatchResult]): The matches to be entered, one for
            each row or run (``select_best_per_vcf``).
        pairs (Iterable[LossAndGainMatch]): The losses and gains matched to
            pairs of definitions (``losses_and_gains_of_file``).
        left_out (Iterable[MatchResult]): Runs among ``matches`` that are not
            to be entered (``runs_short_of_copies``). They take nothing.

    Returns:
        list[PairBesideRuns]: One for each such pair, in the order given.
    """
    held = list(matches)
    left_out = list(left_out)
    inside = {id(got.match): got for got in rows_alone_inside_runs(held, left_out)}
    runs: list[MatchResult] = []
    for match in held:
        if (
            not match.vcf.pieces
            or depth_direction(match.vcf) != LOSS
            or any(match is out for out in left_out)
        ):
            continue
        got = inside.get(id(match))
        if got is None:
            runs.append(match)
        elif got.left is not None:
            runs.append(got.left)
    found: list[PairBesideRuns] = []
    for pair in pairs:
        row = pair.loss
        holding = [run for run in runs if _row_key(row) in _rows_of(run.vcf)]
        if not holding:
            continue
        taken = sum(min(copies_lost(run.vcf), copies_lost(row)) for run in holding)
        asked = _copies_called(pair.genotype)
        left = copies_lost(row) - taken
        if asked <= left:
            continue
        if left < 1:
            found.append(
                PairBesideRuns(pair=pair, runs=tuple(holding), to_runs=asked, left=None)
            )
            continue
        alleles = len(re.split(r"[/|]", pair.genotype))
        found.append(
            PairBesideRuns(
                pair=pair,
                runs=tuple(holding),
                to_runs=asked - left,
                left=replace(
                    pair,
                    genotype="/".join(["0"] * (alleles - left) + ["1"] * left),
                    phase_set=".",
                ),
            )
        )
    return found


def pair_defs(db_defs: Iterable[SvDef], exons: CodingExons) -> list[ExchangeDef]:
    """Give the pairs of definitions that state one stretch replaced by another.

    An allele states such a pair when, of its definitions written as a size,
    exactly one is a deletion and exactly one an insertion or duplication, the
    two are on one chromosome, each holds coding exons of one gene only, and
    the two genes differ: exons of one gene lost, exons of another present
    once more. Nothing is asked of where the two genes lie or which way each
    runs, and no exon number is compared between them. An allele that holds
    more of either kind states something else and gives no pair. Alleles that
    hold the same two tokens give one pair.

    Args:
        db_defs (Iterable[SvDef]): Definitions of the build in use, as
            ``load_db_defs`` returns them.
        exons (CodingExons): The coding exons of the build in use.

    Returns:
        list[ExchangeDef]: The pairs, in order of chromosome, the deletion's
        position and then the two tokens. ``receives`` is the gene of the
        deletion and ``gives`` the gene of the insertion or duplication.
    """

    def held(definition: SvDef) -> tuple[CodingExon, ...]:
        return exons.touched(
            definition.chrom, definition.pos + 1, definition.pos + definition.length
        )

    def gene_of(definition: SvDef) -> str:
        genes = {exon.gene for exon in held(definition)}
        return genes.pop() if len(genes) == 1 else ""

    by_allele: dict[str, list[SvDef]] = defaultdict(list)
    for definition in db_defs:
        if definition.svtype in ("DEL", "INS", "DUP") and written_as_a_size(
            definition.raw
        ):
            by_allele[definition.id].append(definition)
    pairs: dict[tuple[str, str, str], tuple[SvDef, SvDef, list[str]]] = {}
    for allele, definitions in by_allele.items():
        deletions = {d.raw: d for d in definitions if d.svtype == "DEL"}
        additions = {d.raw: d for d in definitions if d.svtype != "DEL"}
        if len(deletions) != 1 or len(additions) != 1:
            continue
        (replaced,), (given,) = deletions.values(), additions.values()
        if replaced.chrom != given.chrom:
            continue
        if not gene_of(replaced) or not gene_of(given):
            continue
        if gene_of(replaced) == gene_of(given):
            continue
        key = (replaced.chrom, replaced.raw, given.raw)
        pairs.setdefault(key, (replaced, given, []))[2].append(allele)
    return [
        ExchangeDef(
            replaced=replaced,
            given=given,
            receives=gene_of(replaced),
            gives=gene_of(given),
            alleles=tuple(sorted(set(alleles))),
        )
        for replaced, given, alleles in sorted(
            pairs.values(),
            key=lambda pair: (pair[0].chrom, pair[0].pos, pair[0].raw, pair[1].raw),
        )
    ]


@dataclass(slots=True, frozen=True)
class LossAndGainMatch:
    """One loss and one gain of a file matched to one pair of definitions.

    Both tokens of the pair carry the one genotype, phase set and FILTER given
    here.

    Attributes:
        pair (ExchangeDef): The pair of definitions matched.
        loss (SvEvent): The loss row.
        gain (SvEvent): The gain row.
        exons (tuple[tuple[CodingExon, ...], tuple[CodingExon, ...]]): The
            coding exons the loss holds and those the gain holds.
        copies (tuple[int, int]): The copies lost and the extra copies gained,
            as the two rows state them.
        genotype (str): The smaller of the two numbers of copies, written as
            a genotype of as many alleles as the loss row's has. Phased only
            where ``genotype_of_loss_and_gain`` says so. Fewer copies,
            unphased, where a run of loss rows that holds the loss row
            takes its copies first (``pairs_beside_runs``).
        phase_set (str): The phase set of a phased genotype, or ``.``.
        filter_value (str): ``PASS`` when both rows are; otherwise every other
            FILTER value the two carry, in order, joined by ``;``.
    """

    pair: ExchangeDef
    loss: SvEvent
    gain: SvEvent
    exons: tuple[tuple[CodingExon, ...], tuple[CodingExon, ...]]
    copies: tuple[int, int]
    genotype: str
    phase_set: str
    filter_value: str

    @property
    def matched_by(self) -> str:
        """Say how the two rows were matched, for the debug record.

        Returns:
            str: ``exons_lost_and_gained(...)`` with the exons the loss holds,
            ``<`` and the exons the gain holds.
        """
        return (
            f"exons_lost_and_gained({describe_exons(self.exons[0])}"
            f"<{describe_exons(self.exons[1])})"
        )

    @property
    def source(self) -> str:
        """The two rows, for the debug record."""
        return f"{describe_depth_row(self.loss)} {describe_depth_row(self.gain)}"

    @property
    def variants(self) -> tuple[str, str]:
        """The source of each token, in the form the variant table writes.

        Returns:
            tuple[str, str]: For the deletion the loss row, for the insertion
            or duplication the gain row, each written as
            ``<chrom>:<POS>_loss_<END>`` or ``<chrom>:<POS>_gain_<END>``.
        """
        return (
            f"{self.loss.chrom}:{self.loss.pos}_{LOSS}_{self.loss.end}",
            f"{self.gain.chrom}:{self.gain.pos}_{GAIN}_{self.gain.end}",
        )


def describe_depth_row(event: "SvEvent", held: Iterable[CodingExon] = ()) -> str:
    """Write a loss or gain row for the debug record: its stretch and what it states.

    Args:
        event (SvEvent): The row.
        held (Iterable[CodingExon]): The coding exons the row holds, to be
            written with it; none are written where none are given.

    Example:
        >>> loss = SvEvent(
        ...     chrom="1", pos=25294315, end=25310557, svtype="CNV", svlen=0,
        ...     alt="<DEL>", id="r", qual="50", variant="v", info={},
        ...     sample_fmt="GT:CN", sample_value="0/1:1",
        ... )
        >>> describe_depth_row(loss)
        'loss=1:25294315-25310557(GT=0/1,CN=1)'
        >>> describe_depth_row(loss, [CodingExon("1", 25300946, 25301093, "RHD", 4)])
        'loss=1:25294315-25310557(RHD:4,GT=0/1,CN=1)'
    """
    values = _sample_values(event)
    exons = describe_exons(held)
    return (
        f"{depth_direction(event) or event.svtype}={event.chrom}:{event.pos}-"
        f"{event.end}({exons + ',' if exons else ''}"
        f"GT={values.get('GT', '.')},CN={values.get('CN', '.')})"
    )


def genotype_of_loss_and_gain(loss: "SvEvent", gain: "SvEvent") -> tuple[str, str]:
    """Give the genotype and phase set of a stretch replaced, from its two rows.

    The two rows need not state the same number of copies: a sample with the
    replaced stretch on one chromosome and the whole gene deleted on the other
    has two copies lost and one gained. The stretch replaced is present as
    many times as the smaller of the two numbers. The genotype has as many
    alleles as the loss row's.

    It is phased only where both rows are phased in one phase set, call their
    alternate alleles at the same places, and so state the same copies there.

    Args:
        loss (SvEvent): The loss row; it calls at least one alternate allele.
        gain (SvEvent): The gain row; it states at least one extra copy.

    Returns:
        tuple[str, str]: The genotype and its phase set (``.`` if unphased).

    Example:
        >>> def row(alt, sample, end=25310557):
        ...     return SvEvent(
        ...         chrom="1", pos=25294315, end=end, svtype="CNV", svlen=0,
        ...         alt=alt, id="r", qual="50", variant="v", info={},
        ...         sample_fmt="GT:CN:PS", sample_value=sample,
        ...     )
        >>> genotype_of_loss_and_gain(row("<DEL>", "0/1:1:."), row("<DUP>", "./1:3:."))
        ('0/1', '.')
        >>> genotype_of_loss_and_gain(row("<DEL>", "1/1:0:."), row("<DUP>", "./1:3:."))
        ('0/1', '.')
        >>> genotype_of_loss_and_gain(row("<DEL>", "1/1:0:."), row("<DUP>", "1/1:4:."))
        ('1/1', '.')
        >>> genotype_of_loss_and_gain(row("<DEL>", "1|0:1:7"), row("<DUP>", "1|.:3:7"))
        ('1|0', '7')
        >>> genotype_of_loss_and_gain(row("<DEL>", "1|0:1:7"), row("<DUP>", ".|1:3:7"))
        ('0/1', '.')
    """
    copies = min(copies_lost(loss), copies_gained(gain))
    lost, gained = _genotype_alleles(loss), _genotype_alleles(gain)

    def places(alleles: list[str]) -> list[bool]:
        return [allele not in ("", ".", "0") for allele in alleles]

    written = [_sample_values(row) for row in (loss, gain)]
    phase_sets = {(values.get("PS", ".").strip() or ".") for values in written}
    if (
        all("|" in values.get("GT", "") for values in written)
        and len(phase_sets) == 1
        and "." not in phase_sets
        and places(lost) == places(gained)
        and sum(places(lost)) == copies
    ):
        return (
            "|".join("1" if place else "0" for place in places(lost)),
            phase_sets.pop(),
        )
    return ("/".join(["0"] * (len(lost) - copies) + ["1"] * copies), ".")


@dataclass(slots=True, frozen=True)
class LossesAndGainsOfFile:
    """What the depth-alone losses and gains of one file state, pair by pair.

    Attributes:
        matches (tuple[LossAndGainMatch, ...]): A loss and a gain matched to
            a pair of definitions, neither row being in another such match.
        set_aside (tuple[LossAndGainMatch, ...]): Matches not to be entered,
            because one of the two rows is in more than one.
        unmatched (tuple[tuple[SvEvent, SvEvent], ...]): Each loss in the
            receiving gene of a pair of definitions with each gain in its
            giving gene, where the two match no pair.
    """

    matches: tuple[LossAndGainMatch, ...]
    set_aside: tuple[LossAndGainMatch, ...]
    unmatched: tuple[tuple[SvEvent, SvEvent], ...]


def losses_and_gains_of_file(
    pairs: Iterable[ExchangeDef], events: Iterable[SvEvent], exons: CodingExons
) -> LossesAndGainsOfFile:
    """Match the depth-alone losses and gains of a file to pairs of definitions.

    Every loss is tried with every gain against every pair. A loss and a gain
    match a pair when the loss holds exactly the coding exons the pair's
    deletion holds, and the gain holds at least the coding exons the pair's
    insertion or duplication holds and none of another gene. Each row is
    compared with the token of its own gene; no exon number is carried from
    one gene to the other and no position or length is compared, since the
    edge of a depth row is where the depth changes and not where a junction
    lies. A loss with no such gain matches no pair.

    A row that calls no alternate allele in the sample, or a gain that states
    no extra copy, is neither a loss nor a gain in it.

    A match is kept only when neither of its rows is in another match; where a
    row is in two, all of them are set aside.

    Args:
        pairs (Iterable[ExchangeDef]): Pairs, as ``pair_defs`` gives them.
        events (Iterable[SvEvent]): The rows of one file, as the reader gives
            them.
        exons (CodingExons): The coding exons of the build in use.

    Returns:
        LossesAndGainsOfFile: The matches, the matches set aside and the
        combinations that match nothing, each in order of position.
    """
    held_pairs = list(pairs)
    rows = list(events)
    losses = [
        row for row in rows if depth_direction(row) == LOSS and copies_lost(row) >= 1
    ]
    gains = [
        row for row in rows if depth_direction(row) == GAIN and copies_gained(row) >= 1
    ]

    def held(chrom: str, first: int, last: int) -> tuple[CodingExon, ...]:
        return exons.touched(chrom, first, last)

    def of_row(row: SvEvent) -> tuple[CodingExon, ...]:
        return held(row.chrom, row.pos + 1, row.end)

    def of_token(definition: SvDef) -> tuple[CodingExon, ...]:
        return held(
            definition.chrom, definition.pos + 1, definition.pos + definition.length
        )

    def order(row: SvEvent) -> tuple:
        return (row.chrom, row.pos, row.end, row.id, row.alt)

    found: list[LossAndGainMatch] = []
    for pair in held_pairs:
        replaced, given = of_token(pair.replaced), of_token(pair.given)
        for loss in losses:
            if loss.chrom != pair.replaced.chrom or of_row(loss) != replaced:
                continue
            for gain in gains:
                gained = of_row(gain)
                if (
                    gain.chrom != pair.given.chrom
                    or not set(given) <= set(gained)
                    or any(exon.gene != pair.gives for exon in gained)
                ):
                    continue
                genotype, phase_set = genotype_of_loss_and_gain(loss, gain)
                found.append(
                    LossAndGainMatch(
                        pair=pair,
                        loss=loss,
                        gain=gain,
                        exons=(replaced, gained),
                        copies=(copies_lost(loss), copies_gained(gain)),
                        genotype=genotype,
                        phase_set=phase_set,
                        filter_value=filter_of_rows((loss, gain)),
                    )
                )
    found.sort(key=lambda match: (order(match.loss), order(match.gain), match.pair.tokens))

    def times_used(row: SvEvent) -> int:
        return sum(1 for match in found if match.loss is row or match.gain is row)

    kept = [
        match
        for match in found
        if times_used(match.loss) == 1 and times_used(match.gain) == 1
    ]
    genes = {(pair.replaced.chrom, pair.receives, pair.gives) for pair in held_pairs}
    unmatched: list[tuple[SvEvent, SvEvent]] = []
    for loss in sorted(losses, key=order):
        lost = {exon.gene for exon in of_row(loss)}
        for gain in sorted(gains, key=order):
            gained = {exon.gene for exon in of_row(gain)}
            if len(lost) != 1 or len(gained) != 1 or loss.chrom != gain.chrom:
                continue
            if (loss.chrom, *lost, *gained) not in genes:
                continue
            if any(match.loss is loss and match.gain is gain for match in found):
                continue
            unmatched.append((loss, gain))
    return LossesAndGainsOfFile(
        matches=tuple(kept),
        set_aside=tuple(match for match in found if match not in kept),
        unmatched=tuple(unmatched),
    )


# A whole-gene deletion beside an exchange into the gene that faces it, read
# from depth. Each entry names the gene deleted, the gene that receives the
# exchange, and the coding exons of the deleted gene that neither gene's rows
# need hold: the depth rows of the measured carriers end before RHD exon 10
# whether or not an exchange is there.
DELETED_BESIDE_EXCHANGE = (("RHD", "RHCE", (10,)),)
KEPT = "kept"


@dataclass(slots=True, frozen=True)
class LossBesideDeletionMatch:
    """A loss in one gene matched to a pair of definitions beside a deletion.

    Beside a whole-gene deletion, a stretch of the deleted gene given to the
    gene that faces it writes no gain: the deletion takes the copy the
    exchange adds. The stretch the deletion's rows leave out, or have fewer
    copies lost over, stands as the gain.

    Both tokens of the pair carry the one genotype, phase set and FILTER given
    here.

    Attributes:
        pair (ExchangeDef): The pair of definitions matched.
        loss (SvEvent): The loss row in the gene that receives.
        deletion (SvEvent): The whole-gene deletion as read from its rows
            (``pieces``, or the row itself).
        stretch (tuple[int, int]): Where the stretch that stands as the gain
            starts and ends.
        exons (tuple[tuple[CodingExon, ...], tuple[CodingExon, ...]]): The
            coding exons the loss holds and those the stretch holds.
        copies (tuple[int, int]): The copies lost on the loss row and the
            copies the stretch has over the rest of the deleted gene.
        genotype (str): The smaller of the two numbers of copies, written
            unphased as a genotype of as many alleles as the loss row's has.
        phase_set (str): ``.``; no row carries the phase of the stretch.
        filter_value (str): ``PASS`` when the loss row and every row of the
            deletion pass; otherwise every other FILTER value they carry.
    """

    pair: ExchangeDef
    loss: SvEvent
    deletion: SvEvent
    stretch: tuple[int, int]
    exons: tuple[tuple[CodingExon, ...], tuple[CodingExon, ...]]
    copies: tuple[int, int]
    genotype: str
    phase_set: str
    filter_value: str

    @property
    def matched_by(self) -> str:
        """Say how the loss and the stretch were matched, for the debug record.

        Returns:
            str: ``exons_lost_and_kept_beside_deletion(...)`` with the exons
            the loss holds, ``<`` and the exons the stretch holds.
        """
        return (
            f"exons_lost_and_kept_beside_deletion({describe_exons(self.exons[0])}"
            f"<{describe_exons(self.exons[1])})"
        )

    @property
    def source(self) -> str:
        """The loss row, the stretch and the deletion's rows, for the debug record."""
        rows = self.deletion.pieces or (self.deletion,)
        return (
            f"{describe_depth_row(self.loss)} "
            f"{KEPT}={self.loss.chrom}:{self.stretch[0]}-{self.stretch[1]} "
            f"deletion_rows={'+'.join(describe_depth_row(row) for row in rows)}"
        )

    @property
    def variants(self) -> tuple[str, str]:
        """The source of each token, in the form the variant table writes.

        Returns:
            tuple[str, str]: For the deletion the loss row, written
            ``<chrom>:<POS>_loss_<END>``; for the insertion or duplication the
            stretch, written ``<chrom>:<start>_kept_<end>``.
        """
        return (
            f"{self.loss.chrom}:{self.loss.pos}_{LOSS}_{self.loss.end}",
            f"{self.loss.chrom}:{self.stretch[0]}_{KEPT}_{self.stretch[1]}",
        )


@dataclass(slots=True, frozen=True)
class BesideADeletion:
    """What the depth rows of one file state at a deletion beside an exchange.

    Attributes:
        matches (tuple[MatchResult, ...]): The matches to be entered: those
            given, with a deletion read through a loss in the facing gene
            added, or put in place of the same rows read without it.
        exchanges (tuple[LossBesideDeletionMatch, ...]): A loss in the facing
            gene and a stretch of the deleted gene matched to a pair of
            definitions, the loss being in no other such match.
        set_aside (tuple[LossBesideDeletionMatch, ...]): Such matches not to
            be entered, because the loss row is in more than one.
    """

    matches: tuple[MatchResult, ...]
    exchanges: tuple[LossBesideDeletionMatch, ...]
    set_aside: tuple[LossBesideDeletionMatch, ...]


def deletions_beside_exchanges(
    matcher: SvMatcher,
    db_defs: Iterable[SvDef],
    events: Iterable[SvEvent],
    matches: Iterable[MatchResult],
    pairs: "LossesAndGainsOfFile",
) -> BesideADeletion:
    """Read a whole-gene deletion and an exchange into the facing gene together.

    A sample with a gene deleted on one chromosome and a stretch of that gene
    given to the facing gene on the other shows, in depth, the two added
    together: losses over the deleted gene except the stretch given, where
    the exchange puts a copy back, and a loss over the stretch replaced in the
    facing gene. No gain is written. For each pair of genes in
    ``DELETED_BESIDE_EXCHANGE`` and each definition that holds every coding
    exon of the gene deleted and has a recorded loss shape:

    The deletion. Where no row is matched to the definition, the loss rows
    that lie inside its recorded shapes are read as it when they follow one
    another without overlap, the first begins at the start of a recorded shape
    or the last ends at the end of one (each widened by ``FORM_MARGIN_BP``),
    they leave at least one coding exon out, and for every coding exon they
    leave out a loss in the facing gene holds the exon of the same number.
    The exons named in ``DELETED_BESIDE_EXCHANGE`` need be held by neither.
    The rows need not cover any part of the shape's length.

    Its copies. A deletion read from several rows has the fewest copies lost
    on any of them (``genotype_of_run``). A row whose coding exons are all
    held, number for number, by a loss in the facing gene is first counted
    with its own copies lost plus those lost there, and no more than the most
    lost on any other row: over a stretch given away, the copies lost are the
    copies deleted less the copies given. This holds for a run matched through
    a recorded shape too. A genotype read with copies counted so is unphased.

    Its FILTER. A deletion read through a loss in the facing gene carries
    every FILTER value of its own rows and of that loss. Rows read without it
    (a row or a run matched through a recorded shape, its copies unchanged by
    the counting) are left as they are.

    The exchange. Where the deletion is read from depth rows, a stretch its
    rows leave out inside its recorded shapes, or have fewer copies lost over
    than the deletion has, stands as a gain of the difference. A loss in the
    facing gene and such a stretch are matched to a pair of definitions as a
    loss and a gain are (``losses_and_gains_of_file``): the loss holds exactly
    the coding exons the pair's deletion holds, the stretch at least those its
    insertion or duplication holds. A loss already in a match of a loss and a
    gain, or matched alone to a definition, is passed over.

    Nothing is read where the definition already has a row, called by the
    sample, that is not a loss from depth alone. A row matched to the
    definition on which the sample calls no alternate allele is no reading of
    it: it does not stop the deletion being read, and gives way to it.

    Args:
        matcher (SvMatcher): The matcher, for its forms and exons.
        db_defs (Iterable[SvDef]): Definitions of the build in use.
        events (Iterable[SvEvent]): The rows of one file.
        matches (Iterable[MatchResult]): The matches to be entered, one for
            each row or run (``select_best_per_vcf``).
        pairs (LossesAndGainsOfFile): The losses and gains of the file
            matched to pairs of definitions.

    Returns:
        BesideADeletion: The matches to be entered and the exchanges read.
    """
    held = list(matches)
    definitions = list(db_defs)
    rows = [row for row in events if not row.pieces]
    losses = sorted(
        (row for row in rows if depth_direction(row) == LOSS and copies_lost(row) >= 1),
        key=lambda row: (row.chrom, row.pos, row.end, row.id, row.alt),
    )
    exons = matcher.exons
    all_pairs = pair_defs(definitions, exons)
    in_a_pair = [
        match.loss for match in (*pairs.matches, *pairs.set_aside)
    ]

    def numbers(row_or_stretch: tuple[str, int, int], gene: str) -> frozenset[int]:
        chrom, first, last = row_or_stretch
        return frozenset(
            exon.number for exon in exons.touched(chrom, first, last) if exon.gene == gene
        )

    def of_row(row: SvEvent) -> tuple[str, int, int]:
        return (row.chrom, row.pos + 1, row.end)

    def unphased(alleles: int, copies: int) -> str:
        return "/".join(["0"] * (alleles - copies) + ["1"] * copies)

    found: list[LossBesideDeletionMatch] = []
    seen: set[tuple[str, str]] = set()
    for deleted, receives, not_asked in DELETED_BESIDE_EXCHANGE:
        for definition in sorted(definitions, key=lambda d: (d.chrom, d.pos, d.raw, d.id)):
            key = (definition.chrom, definition.raw)
            if definition.svtype != "DEL" or key in seen:
                continue
            whole = exons.of_gene(deleted)
            if not whole or set(whole) - set(matcher._exons_of(definition)):
                continue
            shapes = [
                form
                for form in matcher.forms.get(key, ())
                if form.row_kind == LOSS_FORM_KIND
            ]
            if not shapes:
                continue
            seen.add(key)
            chrom = definition.chrom
            span = (
                min(form.start_low for form in shapes),
                max(form.end_high for form in shapes),
            )
            facing = [
                row
                for row in losses
                if row.chrom == chrom and numbers(of_row(row), receives)
            ]

            def lost_facing(wanted: frozenset[int]) -> tuple[int, tuple[SvEvent, ...]]:
                """The copies lost in the facing gene over exons, and the rows."""
                fewest, through = None, []
                for number in sorted(wanted):
                    holding = [
                        row for row in facing if number in numbers(of_row(row), receives)
                    ]
                    if not holding:
                        return 0, ()
                    most = max(holding, key=copies_lost)
                    fewest = (
                        copies_lost(most)
                        if fewest is None
                        else min(fewest, copies_lost(most))
                    )
                    through.extend(row for row in holding if row not in through)
                return (fewest or 0), tuple(through)

            matched = [
                (index, match)
                for index, match in enumerate(held)
                if match is not None and (match.db.chrom, match.db.raw) == key
            ]
            # A row on which the sample calls no alternate allele states
            # nothing in it and is no reading of the definition.
            current = [
                (index, match) for index, match in matched if calls_an_alternate(match.vcf)
            ]
            uncalled = [
                index for index, match in matched if not calls_an_alternate(match.vcf)
            ]
            if any(depth_direction(match.vcf) != LOSS for _, match in current):
                continue
            if len(current) > 1:
                continue

            if current:
                index, match = current[0]
                pieces = match.vcf.pieces or (match.vcf,)
                form = match.form
            else:
                index, match = None, None
                pieces = tuple(
                    row
                    for row in losses
                    if row.chrom == chrom
                    and row.pos >= span[0] - FORM_MARGIN_BP
                    and row.end <= span[1] + FORM_MARGIN_BP
                )
                if not pieces or any(
                    later.pos < earlier.end for earlier, later in zip(pieces, pieces[1:])
                ):
                    continue
                anchored = [
                    form
                    for form in shapes
                    if _inside_widened(pieces[0].pos, form.start_low, form.start_high)
                    or _inside_widened(pieces[-1].end, form.end_low, form.end_high)
                ]
                if not anchored:
                    continue
                form = anchored[0]
                left_out = (
                    frozenset(exon.number for exon in whole)
                    - frozenset().union(*(numbers(of_row(row), deleted) for row in pieces))
                    - frozenset(not_asked)
                )
                if not left_out or not lost_facing(left_out)[0]:
                    continue

            # The copies of each row, counted with those lost in the facing gene.
            own = [copies_lost(row) for row in pieces]
            most = max(own)
            counted, through_rows = [], []
            for row, copies in zip(pieces, own):
                held_here = numbers(of_row(row), deleted)
                beside, through = lost_facing(held_here) if held_here else (0, ())
                if copies < most and beside:
                    counted.append(min(most, copies + beside))
                    through_rows.append(through)
                else:
                    counted.append(copies)
                    through_rows.append(())
            read = genotype_of_run(pieces)
            if read is None:
                continue
            copies_read = min(counted)
            alleles = len(_genotype_alleles(pieces[0]))
            through: list[SvEvent] = []
            if match is None:
                through.extend(lost_facing(left_out)[1])
            if copies_read > min(own):
                read = (unphased(alleles, copies_read), ".")
                for row_copies, rows_through in zip(own, through_rows):
                    if row_copies < copies_read:
                        through.extend(r for r in rows_through if r not in through)
            through = sorted(
                {id(row): row for row in through}.values(),
                key=lambda row: (row.pos, row.end, row.id, row.alt),
            )

            if match is None or copies_read > min(own):
                first, last = pieces[0], pieces[-1]
                claims = {claim_of(row.info) for row in pieces}
                deletion = SvEvent(
                    chrom=chrom,
                    pos=first.pos,
                    end=last.end,
                    svtype=COPY_NUMBER_KIND,
                    svlen=0,
                    alt="<DEL>",
                    id=";".join(row.id for row in pieces),
                    qual=".",
                    variant=f"{chrom}:{first.pos}_{LOSS}_{last.end}",
                    info=(
                        {CLAIM_KEY: claims.pop()}
                        if len(claims) == 1 and "" not in claims
                        else {}
                    ),
                    sample_fmt="GT:PS",
                    sample_value=f"{read[0]}:{read[1]}",
                    filter_value=filter_of_rows((*pieces, *through)),
                    pieces=tuple(pieces),
                )
                beside_exons = tuple(
                    exon
                    for row in through
                    for exon in exons.touched(*of_row(row))
                    if exon.gene == receives
                )
                entered = MatchResult(
                    db=match.db if match is not None else definition,
                    vcf=deletion,
                    distance=match.distance if match is not None else 0,
                    pos_delta=match.pos_delta if match is not None else 0,
                    len_delta=match.len_delta if match is not None else 0,
                    variant=deletion.variant,
                    form=form,
                    beside=tuple(through),
                    beside_exons=tuple(sorted(set(beside_exons))),
                )
                if index is None:
                    held.append(entered)
                    # It takes the place of a row the sample does not call.
                    for other in uncalled:
                        held[other] = None
                else:
                    held[index] = entered
            else:
                deletion = match.vcf

            # The stretches that stand as a gain: left out, or fewer copies lost.
            stretches: list[tuple[int, int, int]] = []
            at = span[0]
            for row, copies in zip(pieces, own):
                if row.pos > at:
                    stretches.append((at, row.pos, copies_read))
                if copies < copies_read:
                    stretches.append((row.pos, row.end, copies_read - copies))
                at = max(at, row.end)
            if at < span[1]:
                stretches.append((at, span[1], copies_read))

            taken = [
                row
                for other in held
                if other is not None
                for stated in (other.vcf, *other.agreeing)
                for row in (stated.pieces or (stated,))
            ]
            for pair in all_pairs:
                if pair.receives != receives or pair.gives != deleted:
                    continue
                if pair.replaced.chrom != chrom:
                    continue
                replaced = matcher._exons_of(pair.replaced)
                given = matcher._exons_of(pair.given)
                for loss in facing:
                    if any(loss is row for row in (*in_a_pair, *taken)):
                        continue
                    if exons.touched(*of_row(loss)) != replaced:
                        continue
                    for start, end, kept in stretches:
                        in_stretch = exons.touched(chrom, start + 1, end)
                        if not set(given) <= set(in_stretch):
                            continue
                        copies = min(copies_lost(loss), kept)
                        found.append(
                            LossBesideDeletionMatch(
                                pair=pair,
                                loss=loss,
                                deletion=deletion,
                                stretch=(start, end),
                                exons=(
                                    replaced,
                                    tuple(e for e in in_stretch if e.gene == deleted),
                                ),
                                copies=(copies_lost(loss), kept),
                                genotype=unphased(len(_genotype_alleles(loss)), copies),
                                phase_set=".",
                                filter_value=filter_of_rows(
                                    (loss, *(deletion.pieces or (deletion,)))
                                ),
                            )
                        )

    found.sort(
        key=lambda m: (m.loss.chrom, m.loss.pos, m.loss.end, m.loss.id, m.stretch, m.pair.tokens)
    )

    def times_used(row: SvEvent) -> int:
        return sum(1 for match in found if match.loss is row)

    kept_matches = [match for match in found if times_used(match.loss) == 1]
    return BesideADeletion(
        matches=tuple(
            sorted(
                (match for match in held if match is not None),
                key=lambda r: (r.vcf.chrom, r.vcf.pos, r.vcf.end, r.distance, r.db.id),
            )
        ),
        exchanges=tuple(kept_matches),
        set_aside=tuple(match for match in found if match not in kept_matches),
    )


def describe_row(event: "SvEvent", held: Iterable[CodingExon] = ()) -> str:
    """Write a row that has a stretch for the debug record.

    A row that states a loss or a gain from depth alone is named by that; any
    other row by its type. The copy number is written where the row has one.

    Args:
        event (SvEvent): The row.
        held (Iterable[CodingExon]): The coding exons the row holds, to be
            written with it; none are written where none are given.

    Example:
        >>> def row(svtype, info, fmt, value):
        ...     return SvEvent(
        ...         chrom="1", pos=25271767, end=25331683, svtype=svtype,
        ...         svlen=-59916, alt="<DEL>", id="r", qual="50", variant="v",
        ...         info=info, sample_fmt=fmt, sample_value=value,
        ...     )
        >>> exon = CodingExon("1", 25272548, 25272695, "RHD", 1)
        >>> describe_row(row("DEL", {"SVCLAIM": "DJ"}, "GT:CN", "0/1:1"), [exon])
        'DEL=1:25271767-25331683(RHD:1,GT=0/1,CN=1)'
        >>> describe_row(row("CNV", {"SVCLAIM": "D"}, "GT:CN", "0/1:1"))
        'loss=1:25271767-25331683(GT=0/1,CN=1)'
        >>> describe_row(row("DEL", {}, "GT", "1/1"), [exon])
        'DEL=1:25271767-25331683(RHD:1,GT=1/1)'
    """
    values = _sample_values(event)
    stated = [describe_exons(held), f"GT={values.get('GT', '.')}"]
    if "CN" in values:
        stated.append(f"CN={values['CN']}")
    return (
        f"{depth_direction(event) or event.svtype}={event.chrom}:{event.pos}-"
        f"{event.end}({','.join(part for part in stated if part)})"
    )


def rows_matched_to_nothing(
    matcher: "SvMatcher",
    db_defs: Iterable[SvDef],
    events: Iterable["SvEvent"],
    named: Iterable["SvEvent"],
) -> list[tuple["SvEvent", tuple[CodingExon, ...]]]:
    """Give the rows of a file that hold a coding exon and are matched to nothing.

    These are the rows the debug record would otherwise not mention. A row is
    given when all of these hold:

      - it is not a breakend: junctions are assembled and named on their own;
      - the sample calls an alternate allele on it (``calls_an_alternate``);
      - it holds at least one coding exon of the table: one base or more of
        the exon lies between the base after its position and its end;
      - it is none of the rows given as named: those entered, and those the
        debug record already names another way;
      - it is matched to no definition (``SvMatcher.fit``). A row that is
        matched to one, and was passed over for a closer row, is not given.

    Args:
        matcher (SvMatcher): The matcher of the file, with its forms and exons.
        db_defs (Iterable[SvDef]): The definitions of the database.
        events (Iterable[SvEvent]): The rows of the file, as the reader gives
            them.
        named (Iterable[SvEvent]): Rows of ``events`` already entered or
            named; compared as the same objects, not by value.

    Returns:
        list[tuple[SvEvent, tuple[CodingExon, ...]]]: Each row with the exons
        it holds, in order of chromosome, position, end, type and id.
    """
    db_defs = list(db_defs)
    already = {id(row) for row in named}
    tokens_in_a_pair = {
        (definition.chrom, definition.raw)
        for pair in pair_defs(db_defs, matcher.exons)
        for definition in (pair.replaced, pair.given)
    }
    found = []
    for row in events:
        if row.svtype == "BND" or id(row) in already:
            continue
        if not calls_an_alternate(row):
            continue
        held = matcher.exons.touched(
            row.chrom, row.pos + 1, max(row.end, row.pos + 1)
        )
        if not held:
            continue
        if any(
            matcher.fit(
                definition, row,
                in_a_pair=(definition.chrom, definition.raw) in tokens_in_a_pair,
            )
            is not None
            for definition in db_defs
            if definition.chrom == row.chrom
        ):
            continue
        found.append((row, held))
    return sorted(
        found,
        key=lambda item: (
            item[0].chrom, item[0].pos, item[0].end, item[0].svtype, item[0].id
        ),
    )


def _get_svlen_from_info(info: dict[str, str]) -> int:
    """Extract SVLEN from INFO dict, handling multi-allelic and missing cases.

    Args:
        info: Parsed INFO dictionary.

    Returns:
        int: SVLEN value (may be negative for DEL), or 0 if not present/parseable.
    """
    if "SVLEN" not in info:
        return 0
    svlen_str = info["SVLEN"]
    # Handle multi-allelic: take first value
    first_val = svlen_str.split(",")[0]
    # Handle negative values (common for DEL)
    if first_val.lstrip("-").isdigit():
        return int(first_val)
    return 0


@dataclass(slots=True, frozen=True)
class SvReader:
    """Generic structural variant reader for VCF DataFrames.

    Works with VCFs from any SV caller that uses standard VCF fields:
    - SVTYPE (in INFO)
    - SVLEN (in INFO, optional)
    - END (in INFO, optional)
    - CIPOS/CIEND (in INFO, optional)

    Supported callers include:
    - Long-read: Sniffles2, SVIM, CuteSV, NanoVar, pbsv
    - Short-read: Manta, LUMPY, DELLY, GRIDSS, CNVnator, GATK-gCNV, DRAGEN

    Attributes:
        df (pd.DataFrame): DataFrame containing VCF data with 'variant' column
            (created by encoders.py).
        min_size (int): Minimum size threshold for emitting events.
    """

    df: pd.DataFrame
    min_size: int = 10

    def junctions(self) -> list[Junction]:
        """Read the breakend rows of the VCF DataFrame as junctions.

        Returns:
            list[Junction]: One junction per breakend row or mate pair; see
            junctions_of_rows. Nothing is matched to a junction here.
        """
        return junctions_of_rows(self._typed_rows())

    def events(self) -> Iterator[SvEvent]:
        """Iterate over structural variant events in the VCF DataFrame.

        Yields:
            SvEvent: Parsed structural variant events meeting size threshold.

        Note:
            - Requires 'variant' column (from encoders.py)
            - Expects CHROM without 'chr' prefix
            - Handles BND pairs via MATEID caching
        """
        bnd_cache: dict[str, SvEvent] = {}

        for event in self._typed_rows():
            if event.svtype == "BND":
                mate_id = event.info.get("MATEID") or event.info.get("MATE") or ""
                if mate_id:
                    if mate_id in bnd_cache:
                        yield bnd_cache.pop(mate_id)
                        yield event
                    else:
                        bnd_cache[event.id] = event
                else:
                    yield event
            else:
                if event.size >= self.min_size:
                    yield event

    def _typed_rows(self) -> Iterator[SvEvent]:
        """Give every row that has a structural type, before any is held back.

        Yields:
            SvEvent: One per row typed from INFO, from its sequences or from a
            symbolic ALT, whatever its size.
        """
        for row in self.df.itertuples(index=True, name="Row"):
            chrom = str(row.CHROM)
            if chrom.startswith("chr"):
                chrom = chrom[3:]

            info = _parse_info(row.INFO)
            pos = int(row.POS)
            end = int(info.get("END", row.POS))
            alt = str(row.ALT)
            alt_is_symbolic = alt.startswith("<") and alt.endswith(">")

            svtype = info.get("SVTYPE")
            svlen = _get_svlen_from_info(info)

            if svtype is None:
                inferred = sequence_indel_event(row.REF, alt, self.min_size)
                if inferred is not None:
                    svtype, svlen, span = inferred
                    end = pos + span

            if svtype is None and alt_is_symbolic:
                token = alt.strip("<>")
                svtype = token.split(":")[0].upper()

            if svtype is None and breakend_junction_ends(chrom, pos, alt):
                svtype = "BND"  # a breakend row whose INFO names no type

            if svtype is None:
                continue
            svtype = kind_from_claim(svtype, alt, claim_of(info))

            cipos = _parse_ci(info.get("CIPOS"))
            ciend = _parse_ci(info.get("CIEND"))

            variant_str = getattr(row, "variant", f"{chrom}:{pos}_{svtype}")

            sample_fmt = getattr(row, "FORMAT", ".")
            sample_value = getattr(row, "SAMPLE", ".")

            event = SvEvent(
                chrom=chrom,
                pos=pos,
                end=end,
                svtype=svtype,
                svlen=svlen,
                alt=alt,
                id=str(row.ID),
                qual=str(row.QUAL),
                info=info,
                variant=variant_str,
                cipos=cipos,
                ciend=ciend,
                sample_fmt=str(sample_fmt),
                sample_value=str(sample_value),
                filter_value=str(getattr(row, "FILTER", ".")),
            )

            yield event


def select_best_per_vcf(matches: Iterable[MatchResult]) -> list[MatchResult]:
    """Give each row to the closest of the definitions it was matched to.

    A row matched to several definitions is kept for one: the definition at
    the smallest distance (start difference plus length difference, in bp).
    Definitions at the same distance are taken in order of allele name, then
    token, so the choice never depends on input order.

    Several definitions can hold the same coding exons at sizes one row fits
    alike. A row matched to them by its exons is kept for the nearest in
    length like any other, where a depth row's length says little about
    which of them it is; the match kept names the alleles of the others
    (``alike``).

    A depth row that agrees with a typed row (``agreeing``) in a match that
    is kept is that typed row's event, and the typed row has the breakpoints.
    It is not also kept, by its exons, for another definition: one event
    would be entered twice.

    Args:
        matches (Iterable[MatchResult]): Matches as ``SvMatcher.match``
            returns them.

    Returns:
        list[MatchResult]: One match per row, ordered by the row's position.
    """
    def key_of(row: SvEvent) -> tuple[str, int, int, str]:
        return (row.chrom, row.pos, row.end, row.svtype)

    def closest(group: list[MatchResult]) -> MatchResult:
        return min(group, key=lambda r: (r.distance, r.db.id, r.db.raw))

    by_vcf: dict[tuple[str, int, int, str], list[MatchResult]] = defaultdict(list)
    for m in matches:
        by_vcf[key_of(m.vcf)].append(m)
    # Only typed rows have agreeing depth rows, and no typed row is one, so
    # taking these out changes no match they come from.
    agrees_with_a_typed_row = {
        key_of(row) for group in by_vcf.values() for row in closest(group).agreeing
    }

    filtered = []
    for key, group in by_vcf.items():
        if key in agrees_with_a_typed_row:
            group = [m for m in group if not m.exons]
            if not group:
                continue
        kept = closest(group)
        if kept.exons:
            others = sorted(
                {
                    other.db.id
                    for other in group
                    if other.exons and other.db.raw != kept.db.raw
                }
            )
            if others:
                kept = replace(kept, alike=tuple(others))
        filtered.append(kept)
    filtered.sort(
        key=lambda r: (r.vcf.chrom, r.vcf.pos, r.vcf.end, r.distance, r.db.id)
    )
    return filtered
