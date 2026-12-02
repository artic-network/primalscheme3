import pathlib
from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass

import primalbedtools.bedfiles as bf
from primalschemers import MisprimeDB  # type: ignore

# (ref_id, contig_id, pos, strand): pos is the primer's 3' end base
Hit = tuple[int, int, int, str]

HIT_COLUMNS = [
    "reference",
    "contig",
    "pos",
    "strand",
    "primer",
    "pool",
    "on_target",
]
PRODUCT_COLUMNS = [
    "pool",
    "reference",
    "contig",
    "forward_pos",
    "reverse_pos",
    "distance",
    "forward_primers",
    "reverse_primers",
]


@dataclass(frozen=True)
class PrimerSite:
    """A bedfile primer binding a site, and whether it is the intended one"""

    primer: str
    amplicon: tuple[str, str]
    pool: int
    on_target: bool


@dataclass
class Product:
    pool: int
    reference: str
    contig: str
    forward_pos: int
    reverse_pos: int
    forward_primers: list[str]
    reverse_primers: list[str]

    @property
    def distance(self) -> int:
        return self.reverse_pos - self.forward_pos

    def row(self) -> list[str]:
        return [
            str(self.pool),
            self.reference,
            self.contig,
            str(self.forward_pos),
            str(self.reverse_pos),
            str(self.distance),
            ",".join(self.forward_primers),
            ",".join(self.reverse_primers),
        ]


def expected_site(bedline: bf.BedLine) -> tuple[str, int, str]:
    """The bedline's intended site, as (chrom, 3' end base, strand)"""
    if bedline.strand == "+":
        return (bedline.chrom, bedline.end - 1, "+")
    return (bedline.chrom, bedline.start, "-")


def longest_amplicon(bedlines: list[bf.BedLine]) -> int:
    """The longest amplicon in the bedfile, primers included"""
    spans: dict[tuple[str, str], list[int]] = {}
    for bl in bedlines:
        span = spans.setdefault((bl.chrom, bl.amplicon_name), [bl.start, bl.end])
        span[0] = min(span[0], bl.start)
        span[1] = max(span[1], bl.end)
    return max((end - start for start, end in spans.values()), default=0)


def screen_bedlines(
    bedlines: list[bf.BedLine],
    background_paths: list[pathlib.Path],
    kmer_size: int,
    fuzzy: bool,
) -> tuple[dict[Hit, set[PrimerSite]], list[str], list[list[str]]]:
    """
    Where each primer's 3' terminal kmer binds in the backgrounds. Returns
    each site's primers, the backgrounds' names and each one's contig names
    """
    db = MisprimeDB([], [str(p) for p in background_paths], kmer_size, fuzzy, False)
    seqs = [bl.sequence.encode() for bl in bedlines]
    db.screen(seqs)

    ref_names = [pathlib.Path(p).name for p in db.ref_names()]
    contig_names = [db.contig_names(i) for i in range(len(ref_names))]

    sites: dict[Hit, set[PrimerSite]] = defaultdict(set)
    for bl, hits in zip(bedlines, db.hits(seqs), strict=True):
        expected = expected_site(bl)
        for ref_id, contig_id, pos, strand in hits:
            contig = contig_names[ref_id][contig_id]
            sites[(ref_id, contig_id, pos, strand)].add(
                PrimerSite(
                    primer=bl.primername,
                    amplicon=(bl.chrom, bl.amplicon_name),
                    pool=bl.pool,
                    on_target=(contig, pos, strand) == expected,
                )
            )
    return sites, ref_names, contig_names


def hit_rows(
    sites: dict[Hit, set[PrimerSite]],
    ref_names: list[str],
    contig_names: list[list[str]],
) -> list[list[str]]:
    rows = []
    for (ref_id, contig_id, pos, strand), primers in sorted(sites.items()):
        for site in sorted(primers, key=lambda s: (s.pool, s.primer)):
            rows.append(
                [
                    ref_names[ref_id],
                    contig_names[ref_id][contig_id],
                    str(pos),
                    strand,
                    site.primer,
                    str(site.pool),
                    str(site.on_target),
                ]
            )
    return rows


def is_intended(forward: set[PrimerSite], reverse: set[PrimerSite]) -> bool:
    """Do an amplicon's primers bind both sites on target?"""
    return any(
        f.amplicon == r.amplicon and f.on_target and r.on_target
        for f in forward
        for r in reverse
    )


def find_products(
    sites: dict[Hit, set[PrimerSite]],
    ref_names: list[str],
    contig_names: list[list[str]],
    max_size: int,
) -> list[Product]:
    """
    Every pair of sites, in the same pool, that would amplify a product
    shorter than max_size, other than the scheme's own amplicons
    """
    by_contig: dict[tuple[int, int, int], dict[str, dict[int, set[PrimerSite]]]] = (
        defaultdict(lambda: {"+": defaultdict(set), "-": defaultdict(set)})
    )
    for (ref_id, contig_id, pos, strand), primers in sites.items():
        for site in primers:
            by_contig[(site.pool, ref_id, contig_id)][strand][pos].add(site)

    products = []
    for (pool, ref_id, contig_id), strands in sorted(by_contig.items()):
        minus = sorted(strands["-"])
        for fpos, fsites in sorted(strands["+"].items()):
            lo = bisect_right(minus, fpos)
            hi = bisect_left(minus, fpos + max_size)
            for rpos in minus[lo:hi]:
                rsites = strands["-"][rpos]
                if is_intended(fsites, rsites):
                    continue
                products.append(
                    Product(
                        pool=pool,
                        reference=ref_names[ref_id],
                        contig=contig_names[ref_id][contig_id],
                        forward_pos=fpos,
                        reverse_pos=rpos,
                        forward_primers=sorted({s.primer for s in fsites}),
                        reverse_primers=sorted({s.primer for s in rsites}),
                    )
                )
    return products


def format_tsv(columns: list[str], rows: list[list[str]]) -> str:
    return "".join("\t".join(r) + "\n" for r in [columns, *rows])


def mispriming_search(
    bedfile: pathlib.Path,
    background_paths: list[pathlib.Path],
    kmer_size: int,
    fuzzy: bool,
    max_size: int | None,
    all_hits: bool,
) -> str:
    """
    Screens a bedfile's primers against the background FASTAs, returning a
    TSV of the mispriming products, or with all_hits every binding site
    """
    _headers, bedlines = bf.BedLineParser.from_file(bedfile)
    sites, ref_names, contig_names = screen_bedlines(
        bedlines, background_paths, kmer_size, fuzzy
    )
    if all_hits:
        return format_tsv(HIT_COLUMNS, hit_rows(sites, ref_names, contig_names))

    if max_size is None:
        max_size = 2 * longest_amplicon(bedlines)
    products = find_products(sites, ref_names, contig_names, max_size)
    return format_tsv(PRODUCT_COLUMNS, [p.row() for p in products])
