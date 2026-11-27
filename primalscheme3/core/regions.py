import re

import primalbedtools.bedfiles as bf

from primalscheme3.core.classes import PrimerPair
from primalscheme3.core.config import COVERED_REGION_ATTR_STRING
from primalscheme3.core.errors import BEDFileInvalid


def does_overlap(
    new_pp: tuple[int, int, int], current_pps: list[tuple[int, int, int]]
) -> bool:
    """Checks if a new primerpair overlaps with any of the current primerpair.

    Args:
        new_pp: A tuple representing the new primerpair to check for overlap. The tuple
            contains three integers: the start min(pp.fprimer.starts) , end max(pp.rprimer.ends), and the MSA (multiple sequence
            alignment) index.
        current_pps: A list of tuples representing the current primal panels to check for
            overlap. Each tuple contains three integers: the start index, end index, and the
            MSA index.

    Returns:
        A boolean value indicating whether the new primal panel overlaps with any of the current
        primal panels.
    """
    # Check if from same msa
    for current_pp in current_pps:
        # if not from same msa
        if current_pp[2] != new_pp[2]:
            continue

        # If they overlap
        if range(max(new_pp[0], current_pp[0]), min(new_pp[1], current_pp[1]) + 1):
            return True

    return False


class Region:
    chromname: str
    start: int
    stop: int
    name: str
    score: int
    group: str | None

    def __init__(
        self,
        chromname: str,
        start: int,
        stop: int,
        name: str,
        score: int,
        group: str | None = None,
    ) -> None:
        self.chromname = str(chromname).strip()
        self.start = int(start)
        self.stop = int(stop)
        self.name = str(name).strip()
        self.score = int(score)
        if self.start >= self.stop:
            raise ValueError(f"{self.name}: Circular regions are not supported.")

        # Parse Group
        if group is not None and group != "":
            group = str(group).strip()
        else:
            group = None

        self.group = group

    def positions(self):
        return range(self.start, self.stop)

    def __hash__(self) -> int:
        return hash(
            f"{self.chromname}:{self.start}:{self.stop}:{self.name}:{self.score}"
        )

    def __eq__(self, __value: object) -> bool:
        if not isinstance(__value, Region):
            return False
        return hash(self) == hash(__value)

    def to_bed(self) -> str:
        group_str = self.group if self.group else ""
        return f"{self.chromname}\t{self.start}\t{self.stop}\t{self.name}\t{self.score}\t{group_str}\n"


class RegionParser:
    @staticmethod
    def from_list(bed_list: list[str]) -> Region:
        """
        Returns a single region object from a list representing a line of a bedfile, split by tabs
        """
        # Handle extra columns
        if len(bed_list) >= 5:
            chromname, start, stop, name, score = bed_list[:5]
        else:
            raise BEDFileInvalid(
                f"Invalid region: {' '.join(bed_list)}. Requires 5 or more columns."
            )

        try:
            start = int(start)
            stop = int(stop)
            score = int(score)
        except ValueError as e:
            raise BEDFileInvalid(
                f"Invalid region: {' '.join(bed_list)}. Start, stop, score must be integers."
            ) from e

        # Handle group column
        try:
            group = bed_list[5]
            if group == "" or not group:  # Allow empty group
                group = None
        except IndexError:
            group = None

        return Region(chromname, start, stop, name, score, group)

    @staticmethod
    def from_str(bed_str: str) -> Region:
        """
        Returns a single region object from a string representing a line of a bedfile
        """
        return RegionParser.from_list(bed_str.strip().split("\t"))


def read_region_bedfile(path) -> list[list[str]]:
    """
    Bedfiles need to be in the format:
    chrom start end name score
    """
    ## If bedfile given, parse it:
    bed_lines = []
    with open(path) as bedfile:
        for line in bedfile.readlines():
            line = line.strip()
            if not line or line.startswith("#"):  # Skip empty lines and header lines
                continue
            bed_lines.append(line.split("\t"))
    return bed_lines


def uncovered_region_positions(
    regions: list[Region],
    coverage,
    start: int,
    stop: int,
) -> list[int]:
    """
    Returns the sorted region positions within [start, stop) that are not covered
    """
    positions = set()
    for region in regions:
        for pos in range(max(region.start, start), min(region.stop, stop)):
            if not coverage[pos]:
                positions.add(pos)
    return sorted(positions)


def covered_region_names(pp: PrimerPair, regions: list[Region]) -> list[str]:
    """
    Returns the names of the regions the primer-trimmed insert of pp intersects
    """
    names: list[str] = []
    for region in regions:
        if region.chromname != pp.chrom_name:
            continue
        if pp.fprimer.end > pp.rprimer.start:
            hit = region.stop > pp.fprimer.end or region.start < pp.rprimer.start
        else:
            hit = pp.fprimer.end < region.stop and region.start < pp.rprimer.start
        name = re.sub(r"[,;=\s]", "_", region.name)
        if hit and name not in names:
            names.append(name)
    return names


def add_covered_region_attributes(
    bedlines: list[bf.BedLine],
    primerpairs: list[PrimerPair],
    regions: list[Region],
) -> None:
    """
    Sets the cr attribute on each bedline whose amplicon covers at least one region
    """
    amplicon_to_names = {
        (pp.chrom_name, pp.amplicon_number): covered_region_names(pp, regions)
        for pp in primerpairs
    }
    for bl in bedlines:
        names = amplicon_to_names.get((bl.chrom, bl.amplicon_number))
        if names:
            bl.attributes = {
                **bl.attributes,
                COVERED_REGION_ATTR_STRING: ",".join(names),
            }
