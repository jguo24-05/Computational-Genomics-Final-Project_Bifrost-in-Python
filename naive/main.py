import argparse
import csv
import json
import resource
import sys
from pathlib import Path
from time import perf_counter
import math
from graphs import (
    DBG,
    CompactedDBG,
    ColoredDBG,
    ColoredCompactedDBG
)

DATA = Path(__file__).resolve().parent.parent / 'data'

# helper functions and classes
def read_fasta(path):
    # reads fasta files
    records = []
    chunks = None
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if chunks is not None:
                    records.append(''.join(chunks).upper())
                chunks = []
            else:
                if chunks is None: #check if valid fasta file
                    raise ValueError(f'Missing FASTA header: {path}')
                chunks.append(line)
    if chunks is not None:
        records.append(''.join(chunks).upper())
    if not records or not any(records):
        raise ValueError(f'No sequences in {path}')
    return records


class FastaColoredCompactedDBG(ColoredCompactedDBG):
    # class to build colored compacted DBG from fasta files; accounts for multiple records within the same FASTA file
    def build_kmer_index(self):
        for sample_id, records in self.sequences.items(): # multi-record support
            offset = 0
            for sequence in records:
                valid_run = 0
                for end, base in enumerate(sequence):
                    valid_run = valid_run + 1 if base in 'ACGT' else 0
                    if valid_run < self.k:
                        continue
                    i = end - self.k + 1
                    kmer = sequence[i:end + 1]
                    self.kmer_index.setdefault(kmer, []).append((sample_id, offset + i))
                    self.colors.setdefault(kmer, set()).add(sample_id)
                offset += len(sequence)


def peak_rss_mib():
    # macOS reports bytes; Linux reports KiB
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / (1024 ** 2 if sys.platform == 'darwin' else 1024)


def export_graph(graph, output):
    # exports generated ccdBG as tsv
    output.mkdir(parents=True, exist_ok=True)
    with (output / 'kmers.tsv').open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['kmer', 'colors'])
        for kmer, colors in graph.colors.items():
            writer.writerow([kmer, ','.join(sorted(colors))])
    with (output / 'unitigs.tsv').open('w', newline='') as f:
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(['unitig_id', 'sequence', 'start_node', 'end_node'])
        for uid, sequence in graph.unitigs.items():
            writer.writerow([uid, sequence, *graph.unitig_endpoints[uid]])

# main function
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--k', type=int, default=31) # conventional for bifrost as well
    parser.add_argument('--enteritidis', type=Path, default=DATA / 'refseq_enteritidis.fna')
    parser.add_argument('--typhimurium', type=Path, default=DATA / 'refseq_typhimurium.fna')
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parent / 'results' / 'naive')
    parser.add_argument('--no-export', action='store_true', help='Skip large TSV files')
    args = parser.parse_args()
    if args.k < 2:
        parser.error('k must be at least 2')

    # read sequences
    sequences = {
        'enteritidis': read_fasta(args.enteritidis),
        'typhimurium': read_fasta(args.typhimurium),
    }

    # sanity check
    for sample, records in sequences.items():
        print(f'{sample}: {len(records)} records, {sum(map(len, records)):,} bases', flush=True)

    # build ccdBGs
    print(f'Building naive ccdBG (k={args.k})...', flush=True)
    before = peak_rss_mib()
    start = perf_counter()
    graph = FastaColoredCompactedDBG(args.k, sequences)
    elapsed = perf_counter() - start
    peak = peak_rss_mib()

    #　metrics for comparison with bifrost implementation
    metrics = {
        'k': args.k,
        'construction_seconds': elapsed,
        'preconstruction_peak_rss_mib': before,
        'peak_process_rss_mib': peak,
        'distinct_kmers': len(graph.edges),
        'nodes': len(graph.nodes),
        'unitigs': len(graph.unitigs),
        'unitig_kmer_count': sum(map(len, graph.unitig_kmers.values())),
        'shared_kmers': sum(len(c) == 2 for c in graph.colors.values()),
        'sample_specific_kmers': {sample: sum(c == {sample} for c in graph.colors.values()) for sample in sequences},
    }
    
    print(json.dumps(metrics, indent=2), flush=True)
    output = args.output / f'k{args.k}'
    output.mkdir(parents=True, exist_ok=True)
    (output / 'metrics.json').write_text(json.dumps(metrics, indent=2) + '\n')
    if not args.no_export:
        export_graph(graph, output)
    print(f'Results saved to {output}')


if __name__ == '__main__':
    main()


