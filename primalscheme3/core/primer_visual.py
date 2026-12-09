import pathlib
from dataclasses import dataclass

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from primalbedtools.amplicons import create_amplicons
from primalbedtools.bedfiles import BedLine, BedLineParser

# Create in the classes from primalscheme3
from primalscheme3.core.config import Config, MappingType
from primalscheme3.core.create_report_data import calc_gc
from primalscheme3.core.errors import UsageError
from primalscheme3.core.mapping import (
    check_for_end_on_gap,
    create_mapping,
    fix_end_on_gap,
    ref_index_to_msa,
)
from primalscheme3.core.primerscorer import PrimerScorer
from primalscheme3.core.seq_functions import (
    expand_ambs,
    extend_ambiguous_base,
    reverse_complement,
)
from primalscheme3.core.thermo import calc_annealing_profile
from primalscheme3.models import ModelNotFound


class PlotlyText:
    """
    A class to hold the text for a plotly heatmap.
    """

    primer_name: str
    primer_seq: str
    genome_seq: str

    def __init__(
        self,
        primer_name: str,
        primer_seq: str,
        genome_seq: str,
    ):
        self.primer_name = primer_name
        self.primer_seq = primer_seq
        self.genome_seq = genome_seq

    def format_str(self) -> str:
        if not self.primer_seq:
            return (
                f"5'{self.primer_seq}: {self.primer_name}<br>5'<br>5'{self.genome_seq}"
            )
        cigar = []
        for p, g in zip(self.primer_seq[::-1], self.genome_seq[::-1], strict=False):
            p_exp = set(extend_ambiguous_base(p.upper()))
            g_exp = set(extend_ambiguous_base(g.upper()))
            if p_exp != {"N"} and g_exp != {"N"} and (p_exp & g_exp):
                cigar.append("|")
            else:
                cigar.append(".")
        cigar_str = "".join(cigar[::-1])
        pad = " " * max(0, len(self.primer_seq) - len(self.genome_seq))
        cigar_str = f"{pad}{cigar_str}"
        if len(self.genome_seq) > len(self.primer_seq):
            tail = self.genome_seq[-len(self.primer_seq) :]
        else:
            tail = f"{pad}{self.genome_seq}"
        return f"5'{self.primer_seq}: {self.primer_name}<br>5'{cigar_str}<br>5'{tail}"


def get_primers_from_msa(
    array: np.ndarray, index: int, forward: bool = True, length: int = 20, row=0
) -> dict[int, str | None]:
    """
    Get a primer from an MSA array.
    """
    row_data = {}
    if forward:
        for row in range(array.shape[0]):
            row_data[row] = None
            start_pos = max(index - length, 0)
            while start_pos >= 0:
                # Get slice
                initial_slice = array[row, start_pos:index]
                # Check for gaps or end-padding on set base
                if initial_slice.size == 0 or initial_slice[-1] in ("-", " "):
                    break
                sequence = "".join(initial_slice).replace("-", "")
                if not sequence:
                    break
                # Check for gaps in the slice
                if len(sequence) == length:
                    row_data[row] = sequence
                    break
                # Walk left
                start_pos -= 1

            # If the primer walks out the MSA just take what we have a rjust it
            if start_pos == -1:
                row_data[row] = (
                    "".join(array[row, 0:index]).replace("-", "").rjust(length)
                )

    else:
        for row in range(array.shape[0]):
            row_data[row] = None
            end_pos = min(index + length, array.shape[1])
            while end_pos <= array.shape[1]:
                # Get slice
                initial_slice = array[row, index:end_pos]
                # Check for gaps or end-padding on set base
                if initial_slice.size == 0 or initial_slice[0] in ("-", " "):
                    break
                sequence = "".join(initial_slice).replace("-", "")
                # Covered removed gaps
                if not sequence:
                    break
                # Check for gaps in the slice
                if len(sequence) == length:
                    row_data[row] = reverse_complement(sequence)
                    break
                # Walk right
                end_pos += 1

            # If the primer walks out the MSA just take what we have a ljust it
            if end_pos == array.shape[1] + 1:
                sequence = "".join(array[row, index:end_pos]).replace("-", "")
                row_data[row] = reverse_complement(sequence).rjust(length)
    return row_data


def calc_primer_hamming(seq1, seq2) -> int:
    """
    Calculate the hamming distance between two sequences of equal length. Ignores N.
    :param seq1: The primer sequence in 5' to 3' orientation.
    :param seq2: The primer sequence in 5' to 3' orientation.
    :return: The number of mismatches between the two sequences.
    """
    dif = 0
    for seq1b, seq2b in zip(seq1[::-1], seq2[::-1], strict=False):
        seq1b_exp = set(extend_ambiguous_base(seq1b))
        seq2b_exp = set(extend_ambiguous_base(seq2b))

        if (
            not seq1b_exp & seq2b_exp
            and (seq1b != "N" and seq2b != "N")
            and seq1b != " "
            and seq2b != " "
        ):
            dif += 1

    return dif


def _group_bedlines_by_site(bedlines: list[BedLine]) -> dict[str, list[BedLine]]:
    """Group bedlines by amplicon site while keeping BED order and first UUID label."""
    site_to_label: dict[tuple[str, int, str], str] = {}
    basename_to_lines: dict[str, list[BedLine]] = {}
    for bedline in bedlines:
        site_key = (
            bedline.chrom,
            bedline.amplicon_number,
            bedline.primer_class_str,
        )
        basename = site_to_label.setdefault(
            site_key,
            f"{bedline.amplicon_prefix}_{bedline.amplicon_number}_{bedline.primer_class_str}",
        )
        basename_to_lines.setdefault(basename, []).append(bedline)
    return basename_to_lines


def _group_lines_by_anchor(
    lines: list[BedLine], forward: bool
) -> dict[int, list[BedLine]]:
    """Sub-group primers in a site by their 3' anchor coordinate."""
    by_anchor: dict[int, list[BedLine]] = {}
    for line in lines:
        anchor = line.end if forward else line.start
        by_anchor.setdefault(anchor, []).append(line)
    return by_anchor


def _anchor_msa_index(
    anchor: int, forward: bool, ref_index_to_msa_dict: dict[int, int]
) -> int:
    if forward and check_for_end_on_gap(ref_index_to_msa_dict, anchor):
        return fix_end_on_gap(ref_index_to_msa_dict, anchor)
    return ref_index_to_msa_dict[anchor]


def _gap_slice_seq(
    array: np.ndarray,
    genome_index: int,
    msa_index: int,
    length: int,
    forward: bool,
) -> str:
    if forward:
        slice_data = array[genome_index, max(0, msa_index - length) : msa_index].copy()
        slice_data[slice_data == ""] = "-"
        return "".join(slice_data)
    slice_data = array[genome_index, msa_index : msa_index + length].copy()
    slice_data[slice_data == ""] = "-"
    return reverse_complement("".join(slice_data))


MISMATCH_TSV_HEADER = "\t".join(
    (
        "chrom",
        "genome",
        "primer",
        "mismatches",
        "best_primer",
        "primer_seq",
        "genome_seq",
    )
)


@dataclass
class MismatchCell:
    """
    One genome at one primer site. mismatches is None when the genome has a gap there.
    """

    mismatches: int | None
    best_primer: str
    primer_seq: str
    genome_seq: str


@dataclass
class PrimerMismatches:
    """
    The mismatches between each genome in an MSA and each primer site. cells[genome][primer]
    """

    chrom: str
    ref_name: str
    genomes: list[str]
    primers: list[str]
    cells: list[list[MismatchCell]]


def primer_mismatches(
    array: np.ndarray,
    seqdict: dict,
    bedfile: pathlib.Path,
    mapping: MappingType = MappingType.FIRST,
) -> PrimerMismatches:
    """
    The mismatches between the primers in a bedfile and each genome in an MSA.
    :param array: The MSA array.
    :param seqdict: The sequence dictionary.
    :param bedfile: The bedfile of primers.
    :raises: UsageError
    """
    _header, bedlines = BedLineParser.from_file(bedfile)

    # Find the mapping genome
    bed_chrom_names = {bedline.chrom for bedline in bedlines}

    # Reference genome
    primary_ref = bed_chrom_names.intersection(seqdict.keys())

    if len(primary_ref) == 0:
        # Try to fix a common issue with Jalview
        parsed_seqdict = {"_".join(k.split("/")): v for k, v in seqdict.items()}
        primary_ref = bed_chrom_names.intersection(parsed_seqdict.keys())
        seqdict = parsed_seqdict

    # handle errors if mapping is set to first
    if len(primary_ref) == 0 and mapping == MappingType.FIRST:
        raise UsageError(
            f"Primer chrom names ({', '.join(bed_chrom_names)}) not found in MSA ({', '.join(seqdict.keys())})"
        )
    # If consensus mapping ensure only one chrom in bedfile
    elif mapping == MappingType.CONSENSUS:
        if len(bed_chrom_names) > 1:
            raise UsageError(
                f"Primer chrom names ({', '.join(bed_chrom_names)}) not found in MSA ({', '.join(seqdict.keys())})"
            )
        ref_name = "Consensus"
        chrom = next(iter(bed_chrom_names), "")
    else:  # mapping == MappingType.FIRST & len(primary_ref) > 0
        # Filter the bedlines for only the reference genome
        bedlines = [bedline for bedline in bedlines if bedline.chrom in primary_ref]
        ref_name = chrom = sorted(primary_ref)[0]

    # Create mapping array
    # Find index of primary ref
    if mapping == MappingType.FIRST:
        mapping_index = [
            i for i, (k, v) in enumerate(seqdict.items()) if k in primary_ref
        ][0]
        mapping_array, array = create_mapping(array, mapping_index)
    else:
        mapping_array = np.array([x for x in range(array.shape[1])])

    ref_index_to_msa_dict = ref_index_to_msa(mapping_array)

    basename_to_line = _group_bedlines_by_site(bedlines)
    cells: list[list[MismatchCell]] = [[] for _ in range(array.shape[0])]

    # Evaluate each site, extracting a separate MSA slice per distinct 3' anchor
    for lines in basename_to_line.values():
        forward = lines[0].primer_class_str == "LEFT"
        anchor_groups = []
        for anchor, anchor_lines in _group_lines_by_anchor(lines, forward).items():
            msa_index = _anchor_msa_index(anchor, forward, ref_index_to_msa_dict)
            len_max = max(len(line.sequence) for line in anchor_lines)
            msa_data = get_primers_from_msa(array, msa_index, forward, len_max)
            anchor_groups.append((msa_index, len_max, msa_data, anchor_lines))

        for genome_index in range(array.shape[0]):
            best_score: int | None = None
            best_line: BedLine | None = None
            best_genome_seq: str | None = None
            for _msa_index, _len_max, msa_data, anchor_lines in anchor_groups:
                genome_seq = msa_data[genome_index]
                if genome_seq is None:
                    continue
                for line in anchor_lines:
                    score = (
                        0
                        if genome_seq == line.sequence
                        else calc_primer_hamming(line.sequence, genome_seq)
                    )
                    if best_score is None or score < best_score:
                        best_score = score
                        best_line = line
                        best_genome_seq = genome_seq
                        if best_score == 0:
                            break
                if best_score == 0:
                    break

            if best_line is None or best_genome_seq is None:
                msa_index0, len_max0, _, _ = anchor_groups[0]
                gap_seq = _gap_slice_seq(
                    array, genome_index, msa_index0, len_max0, forward
                )
                cells[genome_index].append(MismatchCell(None, "", "", gap_seq))
            else:
                cells[genome_index].append(
                    MismatchCell(
                        mismatches=best_score,
                        best_primer=best_line.primername,
                        primer_seq=best_line.sequence,
                        genome_seq=best_genome_seq[-len(best_line.sequence) :],
                    )
                )

    return PrimerMismatches(
        chrom=chrom,
        ref_name=ref_name,
        genomes=list(seqdict.keys()),
        primers=list(basename_to_line.keys()),
        cells=cells,
    )


def mismatch_tsv_rows(data: PrimerMismatches) -> str:
    """
    One line per genome and primer site, in MISMATCH_TSV_HEADER's columns. No header.
    """
    lines = []
    for genome, row in zip(data.genomes, data.cells, strict=True):
        for primer, cell in zip(data.primers, row, strict=True):
            mismatches = "" if cell.mismatches is None else str(cell.mismatches)
            lines.append(
                "\t".join(
                    (
                        data.chrom,
                        genome,
                        primer,
                        mismatches,
                        cell.best_primer,
                        cell.primer_seq,
                        cell.genome_seq,
                    )
                )
                + "\n"
            )
    return "".join(lines)


def mismatch_heatmap_html(
    data: PrimerMismatches, include_seqs: bool = True, offline_plots: bool = True
) -> str:
    """
    The primer mismatch heatmap as html.
    :param include_seqs: Reduces plot size by removing hovertext.
    """
    scoremap = [
        [np.nan if cell.mismatches is None else cell.mismatches for cell in row]
        for row in data.cells
    ]
    textmap = [
        [
            PlotlyText(
                primer_name=cell.best_primer or primer,
                primer_seq=cell.primer_seq,
                genome_seq=cell.genome_seq,
            ).format_str()
            for primer, cell in zip(data.primers, row, strict=True)
        ]
        for row in data.cells
    ]

    # Hovertemplate string
    if include_seqs:
        hovertemplatestr = "%{text}<br>" + "<b>Mismatches: %{z}</b><br>"
    else:
        hovertemplatestr = ""

    # Create the heatmap
    # zmin/zmax fix the colour axis so the Viridis scale is always anchored:
    # 0 mismatches (perfect match) maps to the dark-purple end,
    # 10 mismatches maps to the yellow end, regardless of actual data range.
    fig = go.Figure(
        data=go.Heatmap(
            z=scoremap,
            x=data.primers,
            y=data.genomes,
            colorscale="Viridis",
            zmin=0,
            zmax=6,
            text=textmap if include_seqs else None,  # only show text if not minimal
            hovertemplate=hovertemplatestr,
            xgap=0.1,
            ygap=0.1,
            name="Primer Mismatches",
        )
    )
    fig.update_layout(
        font=dict(family="Courier New, monospace"),
        hoverlabel=dict(font_family="Courier New, monospace"),
        title_text=f"Primer Mismatches: {data.ref_name}",
    )
    fig.update_yaxes(autorange="reversed")

    # Remove unnecessary plot elements
    fig.update_layout(
        modebar_remove=[
            "select2d",
            "lasso2d",
            "select",
            "autoScale2d",
            "zoom",
            "toImage",
        ]
    )

    return fig.to_html(
        include_plotlyjs=True if offline_plots else "cdn", full_html=True
    )


def primer_mismatch_heatmap(
    array: np.ndarray,
    seqdict: dict,
    bedfile: pathlib.Path,
    include_seqs: bool = True,
    offline_plots: bool = True,
    mapping: MappingType = MappingType.FIRST,
) -> str:
    """
    Create a heatmap of primer mismatches in an MSA.
    :param array: The MSA array.
    :param seqdict: The sequence dictionary.
    :param bedfile: The bedfile of primers.
    :param include_seqs: Reduces plot size by removing hovertext.
    :raises: UsageError
    """
    data = primer_mismatches(
        array=array, seqdict=seqdict, bedfile=bedfile, mapping=mapping
    )
    return mismatch_heatmap_html(
        data, include_seqs=include_seqs, offline_plots=offline_plots
    )


def _align_acgt_for_dct(genome_seq: str, primer_len: int) -> str | None:
    if primer_len == 0 or len(genome_seq) < primer_len:
        return None
    aligned = genome_seq[-primer_len:]
    return aligned if all(b in "ACGT" for b in aligned) else None


def primer_dct_heatmap(
    array: np.ndarray,
    seqdict: dict,
    bedfile: pathlib.Path,
    config: Config,
    include_seqs: bool = True,
    offline_plots: bool = True,
    mapping: MappingType = MappingType.FIRST,
) -> str:
    """
    Create a heatmap of primer mismatch penalty (DCT) in an MSA.
    :param array: The MSA array.
    :param seqdict: The sequence dictionary.
    :param bedfile: The bedfile of primers.
    :param config: The configuration object.
    :param include_seqs: Reduces plot size by removing hovertext.
    :raises: UsageError
    """
    # Read in the bedfile

    _header, bedlines = BedLineParser.from_file(bedfile)

    # Find the mapping genome
    bed_chrom_names = {bedline.chrom for bedline in bedlines}

    # Reference genome
    primary_ref = bed_chrom_names.intersection(seqdict.keys())

    if len(primary_ref) == 0:
        # Try to fix a common issue with Jalview
        parsed_seqdict = {"_".join(k.split("/")): v for k, v in seqdict.items()}
        primary_ref = bed_chrom_names.intersection(parsed_seqdict.keys())
        seqdict = parsed_seqdict

    # handle errors if mapping is set to first
    if len(primary_ref) == 0 and mapping == MappingType.FIRST:
        raise UsageError(
            f"Primer chrom names ({', '.join(bed_chrom_names)}) not found in MSA ({', '.join(seqdict.keys())})"
        )
    # If consensus mapping ensure only one chrom in bedfile
    elif mapping == MappingType.CONSENSUS:
        primary_ref = ["Consensus"]
        if len(bed_chrom_names) > 1:
            raise UsageError(
                f"Primer chrom names ({', '.join(bed_chrom_names)}) not found in MSA ({', '.join(seqdict.keys())})"
            )
    else:  # mapping == MappingType.FIRST & len(primary_ref) > 0
        # Filter the bedlines for only the reference genome
        bedlines = [bedline for bedline in bedlines if bedline.chrom in primary_ref]

    # Create mapping array
    # Find index of primary ref
    if mapping == MappingType.FIRST:
        mapping_index = [
            i for i, (k, v) in enumerate(seqdict.items()) if k in primary_ref
        ][0]
        mapping_array, array = create_mapping(array, mapping_index)
    else:
        mapping_array = np.array([x for x in range(array.shape[1])])

    ref_index_to_msa_dict = ref_index_to_msa(mapping_array)

    basename_to_line = _group_bedlines_by_site(bedlines)
    basename_to_index = {bn: i for i, bn in enumerate(basename_to_line.keys())}

    # Create the scoremap
    scoremap = np.empty((array.shape[0], len(basename_to_line)))
    scoremap.fill(np.nan)
    textmap = np.empty((array.shape[0], len(basename_to_line)), dtype="O")
    textmap.fill("None")
    textmap = textmap.tolist()

    # Instantiate PrimerScorer
    try:
        ps = PrimerScorer(config.primer_scorer_model)
    except ModelNotFound as e:
        raise UsageError(str(e)) from e

    # Evaluate each site, extracting a separate MSA slice per distinct 3' anchor
    for bn, lines in basename_to_line.items():
        col = basename_to_index[bn]
        forward = lines[0].primer_class_str == "LEFT"
        anchor_groups = []
        for anchor, anchor_lines in _group_lines_by_anchor(lines, forward).items():
            msa_index = _anchor_msa_index(anchor, forward, ref_index_to_msa_dict)
            len_max = max(len(line.sequence) for line in anchor_lines)
            msa_data = get_primers_from_msa(array, msa_index, forward, len_max)
            seen_exp: set[str] = set()
            expanded_pairs: list[tuple[str, str]] = []
            for line in anchor_lines:
                for exp_p in expand_ambs([line.sequence]) or [line.sequence]:
                    if exp_p not in seen_exp:
                        seen_exp.add(exp_p)
                        expanded_pairs.append((exp_p, line.primername))
            anchor_groups.append((msa_index, len_max, msa_data, expanded_pairs))

        for genome_index in range(array.shape[0]):
            best_dct: float | None = None
            best_p: str | None = None
            best_name: str | None = None
            best_genome_seq: str | None = None
            first_non_gap: tuple[str, str, str] | None = None

            for _msa_index, _len_max, msa_data, expanded_pairs in anchor_groups:
                genome_seq = msa_data[genome_index]
                if genome_seq is None:
                    continue
                if first_non_gap is None and expanded_pairs:
                    first_non_gap = (
                        expanded_pairs[0][0],
                        expanded_pairs[0][1],
                        genome_seq,
                    )
                for exp_p, primername in expanded_pairs:
                    aligned_genome = _align_acgt_for_dct(genome_seq, len(exp_p))
                    if aligned_genome is None:
                        continue
                    dct = ps.score_seq(aligned_genome, exp_p, config)
                    if dct is not None and (best_dct is None or dct > best_dct):
                        best_dct = dct
                        best_p = exp_p
                        best_name = primername
                        best_genome_seq = aligned_genome

            if (
                best_dct is not None
                and best_p is not None
                and best_name is not None
                and best_genome_seq is not None
            ):
                scoremap[genome_index, col] = best_dct
                textmap[genome_index][col] = PlotlyText(
                    primer_seq=best_p,
                    genome_seq=best_genome_seq,
                    primer_name=best_name,
                ).format_str()
            elif first_non_gap is not None:
                # No expanded primer has 0 or 1 mismatch
                scoremap[genome_index, col] = np.nan
                fallback_p, fallback_name, fallback_gseq = first_non_gap
                textmap[genome_index][col] = PlotlyText(
                    primer_seq=fallback_p,
                    genome_seq=fallback_gseq,
                    primer_name=fallback_name,
                ).format_str()
            else:
                msa_index0, len_max0, _, expanded0 = anchor_groups[0]
                gap_seq = _gap_slice_seq(
                    array, genome_index, msa_index0, len_max0, forward
                )
                textmap[genome_index][col] = PlotlyText(
                    primer_seq=expanded0[0][0],
                    genome_seq=gap_seq,
                    primer_name=bn,
                ).format_str()

    # Hovertemplate string
    if include_seqs:
        hovertemplatestr = "%{text}<br>" + "<b>DCT penalty: %{z:.3f}</b>"
    else:
        hovertemplatestr = "<b>DCT penalty: %{z:.3f}</b>"

    # Create the heatmap
    fig = go.Figure(
        data=go.Heatmap(
            z=scoremap,
            x=list(basename_to_line.keys()),
            y=[x for x in seqdict.keys()],
            colorscale="Viridis",
            text=textmap if include_seqs else None,  # only show text if not minimal
            hovertemplate=hovertemplatestr,
            xgap=0.1,
            ygap=0.1,
            name="Primer DCT Penalty",
        )
    )
    fig.update_layout(
        font=dict(family="Courier New, monospace"),
        hoverlabel=dict(font_family="Courier New, monospace"),
        title_text=f"Primer DCT Penalty: {list(primary_ref)[0]}",
        coloraxis=dict(cmax=0, cmin=-5),
    )
    fig.update_yaxes(autorange="reversed")

    # Remove unnecessary plot elements
    fig.update_layout(
        modebar_remove=[
            "select2d",
            "lasso2d",
            "select",
            "autoScale2d",
            "zoom",
            "toImage",
        ]
    )

    return fig.to_html(
        include_plotlyjs=True if offline_plots else "cdn", full_html=True
    )


def bedfile_plot_html(
    bedfile: pathlib.Path, ref_name: str, ref_seq: str, offline_plots: bool = False
) -> str:
    """
    Create a plotly heatmap from a bedfile.
    """
    # Read in the bedfile
    _header, bedlines = BedLineParser.from_file(bedfile)
    primerpairs = create_amplicons(bedlines)

    # Filter primerpairs for the reference genome
    wanted_primerspairs = [pp for pp in primerpairs if pp.chrom == ref_name]
    if len(wanted_primerspairs) == 0:
        raise ValueError(f"No primers found for {ref_name}")

    # Calculate the GC data
    ref_array = np.array(
        [list(ref_seq.upper())],
        dtype="U1",
        ndmin=2,
    )
    gc = calc_gc(ref_array)

    # Create the plot
    fig = make_subplots(
        cols=1,
        rows=2,
        shared_xaxes=True,
        row_heights=[1, 0.5],
        specs=[
            [{"secondary_y": False}],
            [{"secondary_y": False}],
        ],
    )

    # Add the GC data
    fig.add_trace(
        go.Scattergl(
            x=[x[0] for x in gc],
            y=[x[1] for x in gc],
            mode="lines",
            name="GC Prop",
            line=dict(color="#005c68", width=2),
            fill="tozeroy",
        ),
        row=2,
        col=1,
    )

    # Add the primer lines
    shapes = []
    for pp in wanted_primerspairs:
        shapes.append(
            dict(
                type="rect",
                y0=pp.pool - 0.05,
                y1=pp.pool + 0.05,
                x0=pp.amplicon_start,
                x1=pp.coverage_start,
                fillcolor="LightSalmon",
                line=dict(color="darksalmon", width=2),
                xref="x",
                yref="y",
            )
        )
        shapes.append(
            dict(
                type="rect",
                y0=pp.pool - 0.05,
                y1=pp.pool + 0.05,
                x0=pp.coverage_end,
                x1=pp.amplicon_end,
                fillcolor="LightSalmon",
                line=dict(color="darksalmon", width=2),
                xref="x",
                yref="y",
            )
        )
        # Handle circular genomes
        is_circular = pp.is_circular

        shapes.append(
            dict(
                type="line",
                y0=pp.pool,
                y1=pp.pool,
                x0=pp.coverage_start,
                x1=pp.coverage_end if not is_circular else len(ref_seq),
                line=dict(color="LightSeaGreen", width=5),
                xref="x",
                yref="y",
            )
        )
        if is_circular:
            shapes.append(
                dict(
                    type="line",
                    y0=pp.pool,
                    y1=pp.pool,
                    x0=0,
                    x1=pp.coverage_end,
                    line=dict(color="LightSeaGreen", width=5),
                    xref="x",
                    yref="y",
                )
            )

    fig.update_xaxes(
        showline=True,
        mirror=True,
        ticks="outside",
        linewidth=2,
        linecolor="black",
        tickformat=",d",
        title_font=dict(size=18, family="Arial", color="Black"),
        range=[0, len(ref_seq)],
        title="",  # Blank title for all x-axes
    )
    fig.update_yaxes(
        showline=True,
        mirror=True,
        ticks="outside",
        linewidth=2,
        linecolor="black",
        fixedrange=True,
        title_font=dict(size=18, family="Arial", color="Black"),
    )
    # Update the top plot
    pools = sorted({x.pool for x in wanted_primerspairs})
    fig.update_yaxes(
        range=[pools[0] - 0.5, pools[-1] + 0.5],
        title="pool",
        tickmode="array",
        tickvals=pools,
        row=1,
        col=1,
    )
    fig.update_yaxes(
        range=[-0.1, 1.1],
        title="GC%",
        tickmode="array",
        tickvals=[0, 0.25, 0.5, 0.75, 1],
        ticktext=[0, 25, 50, 75, 100],
        row=2,
        col=1,
    )

    # Remove unnecessary plot elements
    fig.update_layout(
        modebar_remove=[
            "select2d",
            "lasso2d",
            "select",
            "autoScale2d",
            "zoom",
            "toImage",
        ],
        height=400,
        title_text=ref_name,
        showlegend=False,
        shapes=shapes,
    )

    # Write a html version of the plot
    return fig.to_html(
        include_plotlyjs=True if offline_plots else "cdn", full_html=True
    )


def plot_primer_thermo_profile_html(
    bedfile: pathlib.Path, config: Config, offline_plots: bool = False
):
    """
    Plot primer annealing temperature profile
    """
    # Read in the bedfile
    _header, bedlines = BedLineParser.from_file(bedfile)
    fig = go.Figure()
    # Create a thermo profile for each primer
    for bedline in bedlines:
        profile = calc_annealing_profile(
            bedline.sequence,
            config.mv_conc,
            config.dv_conc,
            config.dntp_conc,
            config.dna_conc,
        )
        fig.add_trace(
            go.Scatter(
                y=list(profile.values()),
                x=list(profile.keys()),
                mode="lines",
                name="",
                line=dict(color="rgba(0, 0, 0, 0.3)", width=1),
                hovertemplate="%{y:.2f} @ %{x}°C <br>" + bedline.primername,
            ),
        )

    fig.update_xaxes(
        showline=True,
        mirror=True,
        ticks="outside",
        linewidth=2,
        linecolor="black",
        tickformat=",d",
        title_font=dict(size=18, family="Arial", color="Black"),
        title="Temperature (°C)",  # Blank title for all x-axes
    )
    fig.update_yaxes(
        showline=True,
        mirror=True,
        ticks="outside",
        linewidth=2,
        linecolor="black",
        fixedrange=True,
        title_font=dict(size=18, family="Arial", color="Black"),
        title="Percentage of Primer Annealed",
    )
    fig.update_layout(showlegend=False)
    return fig.to_html(
        include_plotlyjs=True if offline_plots else "cdn", full_html=True
    )
