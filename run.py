from __future__ import annotations
import argparse
from pathlib import Path
from single_molecule_dimer_qc.synthetic import generate_demo_data
from single_molecule_dimer_qc.pipeline import run_from_paths


def build_parser():
    p = argparse.ArgumentParser(description='Single-molecule receptor dimer QC companion')
    sub = p.add_subparsers(dest='command', required=True)
    g = sub.add_parser('generate-demo'); g.add_argument('--output-dir', type=Path, default=Path('data'))
    a = sub.add_parser('analyze')
    a.add_argument('--metadata', type=Path, required=True)
    a.add_argument('--channel-a', type=Path, required=True)
    a.add_argument('--channel-b', type=Path, required=True)
    a.add_argument('--functional', type=Path, required=True)
    a.add_argument('--config', type=Path, required=True)
    a.add_argument('--output-dir', type=Path, required=True)
    d = sub.add_parser('demo')
    d.add_argument('--data-dir', type=Path, default=Path('data'))
    d.add_argument('--config', type=Path, default=Path('configs/demo.yaml'))
    d.add_argument('--output-dir', type=Path, default=Path('results/demo'))
    return p


def main():
    args = build_parser().parse_args()
    if args.command == 'generate-demo':
        generate_demo_data(args.output_dir); print(f'Synthetic demo data written to {args.output_dir}'); return
    if args.command == 'analyze':
        run_from_paths(args.metadata, args.channel_a, args.channel_b, args.functional, args.config, args.output_dir); print(f'Analysis complete: {args.output_dir}'); return
    if args.command == 'demo':
        generate_demo_data(args.data_dir)
        run_from_paths(args.data_dir/'movie_metadata.csv', args.data_dir/'channel_a_tracks.csv', args.data_dir/'channel_b_tracks.csv', args.data_dir/'functional_assay.csv', args.config, args.output_dir)
        print(f'Demo complete: {args.output_dir}'); return

if __name__ == '__main__': main()
