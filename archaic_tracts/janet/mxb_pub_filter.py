import argparse
import heapq
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from cyvcf2 import VCF


@dataclass
class MSPRow:
    chrom: str
    start: int
    end: int
    calls: list[str]


@dataclass(frozen=True)
class Tract:
    hap_index: int
    chrom: str
    first_row: int
    last_row: int
    start: int
    end: int


def parse_call(value: str) -> tuple[str, int]:
    '''Return (continental_component, archaic_component).'''
    try:
        continental, archaic_text = value.rsplit(':', 1)
        archaic = int(archaic_text)
    except (ValueError, TypeError) as exc:
        raise ValueError(f'Invalid MSP ancestry call: {value!r}') from exc

    if not continental:
        raise ValueError(f'Invalid MSP ancestry call: {value!r}')
    if archaic not in (0, 1):
        raise ValueError(
            f'Archaic component must be 0 or 1, found {archaic!r} in {value!r}'
        )
    return continental, archaic


def read_msp(msp_path: Path) -> tuple[list[str], list[MSPRow]]:
    '''Read all data rows from the MSP file; no chromosome/region filtering.'''
    with msp_path.open() as handle:
        try:
            header_line = next(handle)
        except StopIteration as exc:
            raise ValueError(f'Empty MSP file: {msp_path}') from exc

        header = header_line.split()
        if header[:3] != ['#chrom', 'spos', 'epos']:
            raise ValueError(f'Unexpected MSP header in {msp_path}')

        haplotypes = header[3:]
        if not haplotypes:
            raise ValueError(f'MSP has no haplotype columns: {msp_path}')

        rows = []
        for line_number, line in enumerate(handle, start=2):
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) != len(header):
                raise ValueError(
                    f'MSP line {line_number} has {len(fields)} fields; '
                    f'expected {len(header)}'
                )

            chrom, start_text, end_text = fields[:3]
            try:
                start = int(start_text)
                end = int(end_text)
            except ValueError as exc:
                raise ValueError(
                    f'Invalid MSP coordinates on line {line_number}: '
                    f'{start_text!r}, {end_text!r}'
                ) from exc
            if end < start:
                raise ValueError(
                    f'MSP line {line_number} has end < start: {start}-{end}'
                )

            # Validate every call now. Keep the original continental component
            # untouched so output differs only where archaic 1 -> 0 is required.
            for value in fields[3:]:
                parse_call(value)

            rows.append(MSPRow(chrom, start, end, fields[3:]))

    if not rows:
        raise ValueError(f'MSP has no data rows: {msp_path}')
    return haplotypes, rows


def find_archaic_tracts(haplotypes: list[str], rows: list[MSPRow]) -> list[Tract]:
    '''Find maximal consecutive archaic=1 runs independently for each haplotype.'''
    tracts = []

    for hap_index in range(len(haplotypes)):
        tract_first = None

        for row_index, row in enumerate(rows):
            _, archaic = parse_call(row.calls[hap_index])

            # A chromosome change always breaks a tract, even if both calls are 1.
            chrom_changed = (
                tract_first is not None
                and row_index > tract_first
                and rows[row_index - 1].chrom != row.chrom
            )

            if chrom_changed:
                prev = rows[row_index - 1]
                first = rows[tract_first]
                tracts.append(
                    Tract(
                        hap_index=hap_index,
                        chrom=first.chrom,
                        first_row=tract_first,
                        last_row=row_index - 1,
                        start=first.start,
                        end=prev.end,
                    )
                )
                tract_first = None

            if archaic == 1:
                if tract_first is None:
                    tract_first = row_index
            elif tract_first is not None:
                prev = rows[row_index - 1]
                first = rows[tract_first]
                tracts.append(
                    Tract(
                        hap_index=hap_index,
                        chrom=first.chrom,
                        first_row=tract_first,
                        last_row=row_index - 1,
                        start=first.start,
                        end=prev.end,
                    )
                )
                tract_first = None

        if tract_first is not None:
            first = rows[tract_first]
            last = rows[-1]
            tracts.append(
                Tract(
                    hap_index=hap_index,
                    chrom=first.chrom,
                    first_row=tract_first,
                    last_row=len(rows) - 1,
                    start=first.start,
                    end=last.end,
                )
            )

    return tracts


def genotype_matrix(record) -> np.ndarray:
    '''Return diploid allele indices only, dropping phased/unphased metadata.'''
    return np.asarray(record.genotypes, dtype=np.int8)[:, :2]


def variant_key(record):
    '''Allele identity used to ensure the three VCF records are comparable.'''
    if len(record.ALT) != 1:
        return None
    return record.REF, record.ALT[0]


def resolve_contig(vcf: VCF, msp_chrom: str) -> str:
    '''Resolve 22 <-> chr22 naming without hard-coding a chromosome.'''
    seqnames = set(vcf.seqnames)
    candidates = [msp_chrom]
    if msp_chrom.startswith('chr'):
        candidates.append(msp_chrom[3:])
    else:
        candidates.append(f'chr{msp_chrom}')

    for candidate in candidates:
        if candidate in seqnames:
            return candidate
    raise ValueError(
        f'Could not match MSP chromosome {msp_chrom!r} to a contig in VCF. '
        f'Tried: {candidates}'
    )


def records_by_pos_stream(vcf: VCF, region: str):
    '''
    Yield one biallelic record per position without retaining the chromosome.

    If multiple biallelic records occur at the same position, keep the last one,
    matching the behavior of the original dict keyed by record.POS.
    '''
    current = None
    current_pos = None

    for record in vcf(region):
        if len(record.ALT) != 1:
            continue

        if current is None:
            current = record
            current_pos = record.POS
            continue

        if record.POS == current_pos:
            current = record
            continue

        yield current
        current = record
        current_pos = record.POS

    if current is not None:
        yield current


def shared_records_stream(
    mxb_vcf: VCF,
    arc_vcf: VCF,
    out_vcf: VCF,
    mxb_region: str,
    arc_region: str,
    out_region: str,
):
    '''Yield records present at the same position in all three VCFs.'''
    iterators = [
        iter(records_by_pos_stream(mxb_vcf, mxb_region)),
        iter(records_by_pos_stream(arc_vcf, arc_region)),
        iter(records_by_pos_stream(out_vcf, out_region)),
    ]

    current = [next(iterator, None) for iterator in iterators]

    while all(record is not None for record in current):
        positions = [record.POS for record in current]
        target = max(positions)

        for i in range(3):
            while current[i] is not None and current[i].POS < target:
                current[i] = next(iterators[i], None)

        if any(record is None for record in current):
            break

        positions = [record.POS for record in current]

        if positions[0] == positions[1] == positions[2]:
            yield current[0], current[1], current[2]

            for i in range(3):
                current[i] = next(iterators[i], None)


def count_chromosome_tract_snps(
    mxb_vcf: VCF,
    arc_vcf: VCF,
    out_vcf: VCF,
    out_indices: list[int],
    chrom_tracts: list[Tract],
    msp_to_vcf_hap: list[int],
    msp_chrom: str,
    start: int,
    end: int,
    contig_cache: dict[tuple[int, str], str],
) -> np.ndarray:
    '''
    Scan one chromosome span once and count qualifying SNPs directly in tracts.

    This avoids retaining chromosome-wide Variant dictionaries and avoids the
    qualifying-sites x haplotypes prefix-count matrix.
    '''

    def contig(vcf):
        key = (id(vcf), msp_chrom)
        if key not in contig_cache:
            contig_cache[key] = resolve_contig(vcf, msp_chrom)
        return contig_cache[key]

    mxb_region = f'{contig(mxb_vcf)}:{start}-{end}'
    arc_region = f'{contig(arc_vcf)}:{start}-{end}'
    out_region = f'{contig(out_vcf)}:{start}-{end}'

    counts = np.zeros(len(chrom_tracts), dtype=np.int32)

    # Sort tract starts once. Each entry is:
    # (start, end, flattened VCF haplotype index, tract index)
    tract_starts = sorted(
        (
            tract.start,
            tract.end,
            msp_to_vcf_hap[tract.hap_index],
            tract_index,
        )
        for tract_index, tract in enumerate(chrom_tracts)
    )

    start_pointer = 0

    # Active tract for each VCF haplotype:
    # vcf_hap_index -> (tract_index, end)
    active = {}

    # Heap entries are (end, vcf_hap_index, tract_index).
    end_heap = []

    active_haps = np.empty(0, dtype=np.int64)
    active_tract_indices = np.empty(0, dtype=np.int64)
    active_changed = False

    for mxb_record, arc_record, out_record in shared_records_stream(
        mxb_vcf,
        arc_vcf,
        out_vcf,
        mxb_region,
        arc_region,
        out_region,
    ):
        pos = mxb_record.POS

        # Remove tracts that ended before this SNP.
        while end_heap and end_heap[0][0] < pos:
            tract_end, vcf_hap, tract_index = heapq.heappop(end_heap)

            current = active.get(vcf_hap)
            if current is not None and current[0] == tract_index:
                del active[vcf_hap]
                active_changed = True

        # Add tracts that have started by this SNP position.
        while (
            start_pointer < len(tract_starts)
            and tract_starts[start_pointer][0] <= pos
        ):
            tract_start, tract_end, vcf_hap, tract_index = (
                tract_starts[start_pointer]
            )
            start_pointer += 1

            # A tract that already ended before this position never becomes active.
            if tract_end < pos:
                continue

            active[vcf_hap] = (tract_index, tract_end)
            heapq.heappush(
                end_heap,
                (tract_end, vcf_hap, tract_index),
            )
            active_changed = True

        if not active:
            continue

        # Rebuild these compact arrays only when tract boundaries change.
        if active_changed:
            active_haps = np.fromiter(
                active.keys(),
                dtype=np.int64,
                count=len(active),
            )
            active_tract_indices = np.fromiter(
                (value[0] for value in active.values()),
                dtype=np.int64,
                count=len(active),
            )
            active_changed = False

        # Do not compare genotype allele indices unless REF/ALT coding agrees.
        key = variant_key(mxb_record)
        if (
            key is None
            or variant_key(arc_record) != key
            or variant_key(out_record) != key
        ):
            continue

        out = genotype_matrix(out_record)[out_indices].reshape(-1)

        # 'Fixed' means every selected outgroup allele is called and identical.
        if out.size == 0 or np.any(out < 0) or not np.all(out == out[0]):
            continue

        fixed = int(out[0])
        if fixed not in (0, 1):
            continue

        opposite = 1 - fixed
        arc = genotype_matrix(arc_record).reshape(-1)

        # At least one archaic chromosome must carry the allele opposite to the
        # fixed outgroup allele.
        if not np.any(arc == opposite):
            continue

        # Only inspect MXB haplotypes that currently have an archaic tract.
        mxb_haps = genotype_matrix(mxb_record).reshape(-1)
        support = mxb_haps[active_haps] == opposite

        if np.any(support):
            counts[active_tract_indices[support]] += 1

    return counts


def validate_haplotype_mapping(haplotypes: list[str], mxb_vcf: VCF) -> list[int]:
    '''Map each MSP haplotype column to its flattened MXB VCF haplotype index.'''
    mxb_indices = {sample: i for i, sample in enumerate(mxb_vcf.samples)}
    mapping = []
    missing = []

    for hap_name in haplotypes:
        try:
            individual, hap_text = hap_name.rsplit('_', 1)
            hap = int(hap_text)
        except ValueError as exc:
            raise ValueError(
                f'MSP haplotype name must end in _1 or _2: {hap_name!r}'
            ) from exc

        if hap not in (1, 2):
            raise ValueError(f'MSP haplotype must end in _1 or _2: {hap_name!r}')
        if individual not in mxb_indices:
            missing.append(individual)
            mapping.append(-1)
        else:
            mapping.append(mxb_indices[individual] * 2 + hap - 1)

    if missing:
        examples = ', '.join(sorted(set(missing))[:10])
        extra = ' ...' if len(set(missing)) > 10 else ''
        raise ValueError(
            f'{len(set(missing))} MSP individuals were not found in the MXB VCF: '
            f'{examples}{extra}'
        )

    return mapping


def filter_msp(args):
    haplotypes, rows = read_msp(args.msp)
    tracts = find_archaic_tracts(haplotypes, rows)

    mxb_vcf = VCF(str(args.mxb_vcf))
    arc_vcf = VCF(str(args.arc_vcf))
    out_vcf = VCF(str(args.out_vcf))

    out_names = {name.strip() for name in args.out_samples.open() if name.strip()}
    out_indices = [
        i
        for i, sample in enumerate(out_vcf.samples)
        if sample in out_names
    ]
    if not out_indices:
        raise ValueError(
            'No requested outgroup samples were found in the outgroup VCF'
        )

    msp_to_vcf_hap = validate_haplotype_mapping(haplotypes, mxb_vcf)

    tracts_by_chrom = defaultdict(list)
    for tract in tracts:
        tracts_by_chrom[tract.chrom].append(tract)

    contig_cache = {}
    kept = 0
    removed = 0
    changed_cells = 0

    for chrom, chrom_tracts in tracts_by_chrom.items():
        chrom_start = min(tract.start for tract in chrom_tracts)
        chrom_end = max(tract.end for tract in chrom_tracts)

        print(
            f'Processing {chrom}: {len(chrom_tracts)} tracts, '
            f'{chrom_start}-{chrom_end}',
            flush=True,
        )

        tract_counts = count_chromosome_tract_snps(
            mxb_vcf=mxb_vcf,
            arc_vcf=arc_vcf,
            out_vcf=out_vcf,
            out_indices=out_indices,
            chrom_tracts=chrom_tracts,
            msp_to_vcf_hap=msp_to_vcf_hap,
            msp_chrom=chrom,
            start=chrom_start,
            end=chrom_end,
            contig_cache=contig_cache,
        )

        for tract, snp_count in zip(chrom_tracts, tract_counts):
            if snp_count >= args.min_snps:
                kept += 1
                continue

            removed += 1
            for row_index in range(tract.first_row, tract.last_row + 1):
                continental, archaic = parse_call(
                    rows[row_index].calls[tract.hap_index]
                )
                if archaic != 1:
                    raise RuntimeError(
                        'Internal error: tract contains a non-archaic call'
                    )
                rows[row_index].calls[tract.hap_index] = f'{continental}:0'
                changed_cells += 1

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w') as out:
        out.write(
            '\t'.join(['#chrom', 'spos', 'epos', *haplotypes]) + '\n'
        )
        for row in rows:
            out.write(
                '\t'.join(
                    [
                        row.chrom,
                        str(row.start),
                        str(row.end),
                        *row.calls,
                    ]
                )
                + '\n'
            )

    print(f'Input MSP: {args.msp}')
    print(f'Output MSP: {args.output}')
    print(f'MSP rows processed: {len(rows)}')
    print(f'Haplotypes: {len(haplotypes)}')
    print(f'Archaic tracts found: {len(tracts)}')
    print(f'Minimum SNPs per whole tract: {args.min_snps}')
    print(f'Tracts retained: {kept}')
    print(f'Tracts removed: {removed}')
    print(f'MSP cells changed from *:1 to *:0: {changed_cells}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--msp',
        type=Path,
        required=True,
        help='Input MSP file',
    )
    parser.add_argument(
        '--output',
        type=Path,
        required=True,
        help='Filtered output MSP',
    )
    parser.add_argument('--mxb-vcf', type=Path, required=True)
    parser.add_argument('--arc-vcf', type=Path, required=True)
    parser.add_argument('--out-vcf', type=Path, required=True)
    parser.add_argument('--out-samples', type=Path, required=True)
    parser.add_argument(
        '--min-snps',
        type=int,
        default=10,
        help=(
            'Minimum qualifying archaic SNPs required across a whole tract '
            '(default: 10)'
        ),
    )
    args = parser.parse_args()

    if args.min_snps < 1:
        parser.error('--min-snps must be >= 1')

    filter_msp(args)


if __name__ == '__main__':
    main()
