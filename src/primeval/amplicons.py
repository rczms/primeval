"""Pairing primer hits into PCR products and attaching the probes binding to them."""

from collections import defaultdict
from collections.abc import Mapping, Sequence
from functools import partial
from typing import Any

import pandas as pd

from primeval.hits import Hit
from primeval.parallel import parallel_map
from primeval.params import RunParameters
from primeval.sequences import (
    ContigStore,
    mismatch_visualization,
    strip_probe_suffix,
    variant_base_name,
)
from primeval.thermo import product_tm

RESULT_COLUMNS = [
    "Sequence", "Contig", "Primer1", "Primer2", "Probe",
    "Primer1Package", "Primer2Package", "ProbePackage",
    "StartPos1", "EndPos1", "StartPos2", "EndPos2", "StartPos3", "EndPos3",
    "Primer1Tm", "Primer2Tm", "ProbeTm", "Primer1dG", "Primer2dG", "ProbedG",
    "ProductSize", "ProductTm",
    "NoMismatchesLeft", "NoMismatchesRight", "NoMismatchesProbe",
    "MismatchesLeft", "MismatchesRight", "MismatchesProbe",
    "Comment", "Product",
]  # fmt: skip

PROBE_RESULT_COLUMNS = [
    "Sequence", "Contig", "Probe", "ProbePackage", "StartPos", "EndPos", "NoMismatchesProbe",
    "MismatchesProbe", "HitSequence", "Tm", "dG",
]  # fmt: skip

type Row = dict[str, Any]


def find_amplicons(
    hits: Sequence[Hit],
    oligos: Mapping[str, str],
    contigs: ContigStore,
    params: RunParameters,
    threads: int,
) -> pd.DataFrame:
    primers: defaultdict[str, list[Hit]] = defaultdict(list)
    probes: defaultdict[str, list[Hit]] = defaultdict(list)
    for hit in hits:
        (probes if hit.probe else primers)[hit.contig_id].append(hit)
    jobs = [(primers[contig_id], probes[contig_id]) for contig_id in sorted(primers)]
    pair = partial(_pair_contig, oligos, contigs, params)
    rows = [row for result in parallel_map(pair, jobs, threads) for row in result]
    return pd.DataFrame(rows, columns=RESULT_COLUMNS, dtype=object)


def _pair_contig(
    oligos: Mapping[str, str],
    contigs: ContigStore,
    params: RunParameters,
    job: tuple[list[Hit], list[Hit]],
) -> list[Row]:
    """Combine every plus strand hit with every minus strand hit close enough downstream."""
    primers, probes = job
    rows: list[Row] = []
    for left in primers:
        for right in primers:
            if left.strand != 1 or right.strand != -1:
                continue
            if not 0 < right.end - left.start <= params.max_product_size:
                continue
            if not params.cross_check and left.package != right.package:
                continue
            matching = [
                probe
                for probe in probes
                if probe.start >= left.start
                and probe.end <= right.end
                and (params.cross_check or probe.package == f"{left.package}_probes")
            ]
            rows.extend(_amplicon_rows(oligos, contigs, params, left, right, matching))
    return rows


def _amplicon_rows(
    oligos: Mapping[str, str],
    contigs: ContigStore,
    params: RunParameters,
    left: Hit,
    right: Hit,
    probes: list[Hit],
) -> list[Row]:
    """Return one row per matching probe, or a single row without probe."""
    sequence = contigs.fetch(left.contig_id, left.start, right.end)
    sample, contig = left.sample_and_contig
    row: Row = {
        **dict.fromkeys(RESULT_COLUMNS, ""),
        "Sequence": sample,
        "Contig": contig,
        "Primer1": left.name,
        "Primer2": right.name,
        "Primer1Package": left.package,
        "Primer2Package": right.package,
        "StartPos1": left.start,
        "EndPos1": left.end,
        "StartPos2": right.start,
        "EndPos2": right.end,
        "Primer1Tm": left.tm,
        "Primer2Tm": right.tm,
        "Primer1dG": left.dg,
        "Primer2dG": right.dg,
        "ProductSize": right.end - left.start + 1,
        "ProductTm": product_tm(sequence, params.primer_conditions),
        "NoMismatchesLeft": left.mismatches,
        "NoMismatchesRight": right.mismatches,
        "MismatchesLeft": mismatch_visualization(oligos[left.oligo_id], left.sequence),
        "MismatchesRight": mismatch_visualization(oligos[right.oligo_id], right.sequence),
        "Product": sequence,
    }
    if not probes:
        return [row]
    # Variants of a degenerate probe at the same position count as one.
    sites = {(probe.package, variant_base_name(probe.name), probe.start) for probe in probes}
    comment = "More than 1 probe binding to amplicon." if len(sites) > 1 else ""
    return [
        row
        | {
            "Probe": strip_probe_suffix(probe.name),
            "ProbePackage": probe.package,
            "StartPos3": probe.start,
            "EndPos3": probe.end,
            "ProbeTm": probe.tm,
            "ProbedG": probe.dg,
            "NoMismatchesProbe": probe.mismatches,
            "MismatchesProbe": mismatch_visualization(oligos[probe.oligo_id], probe.sequence),
            "Comment": comment,
        }
        for probe in probes
    ]


def probe_table(hits: Sequence[Hit], oligos: Mapping[str, str]) -> pd.DataFrame:
    """Result table of a probes-only run."""
    rows = [
        (
            *hit.sample_and_contig,
            strip_probe_suffix(hit.name),
            hit.package,
            hit.start,
            hit.end,
            hit.mismatches,
            mismatch_visualization(oligos[hit.oligo_id], hit.sequence),
            hit.sequence,
            hit.tm,
            hit.dg,
        )
        for hit in hits
        if hit.probe
    ]
    return pd.DataFrame(rows, columns=PROBE_RESULT_COLUMNS, dtype=object)
