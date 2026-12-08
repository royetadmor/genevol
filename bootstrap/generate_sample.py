#!/usr/bin/env python3
"""Generate one training sample for the WGD bootstrap ML model.

Produces a single sample directory containing:
  config.json       — sampled parameters
  features.json     — feature vector X
  delta_aics.txt    — ΔAIC distribution y (one value per line)
  (+ bootstrap working files written by parametric_bootstrap)

Usage:
  python3 generate_sample.py --sample-id 0 --n-replicates 50 \\
      --output-dir ml_output --seed 42
"""

import argparse
import json
import os
import random
import sys
from types import SimpleNamespace

SCRIPT_DIR = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from bootstrap_utils import run_binary, write_param_file, GENEVOL_BIN, SIM_BIN  # noqa: E402
from parametric_bootstrap import run_full, run_hpc                    # noqa: E402
from parameter_sampler import sample_config, generate_tree           # noqa: E402
from feature_extractor import extract_features                       # noqa: E402

# ── Simulation ─────────────────────────────────────────────────────────────────

def run_simulation(config, sample_dir):
    """Run the simulator to produce a gene count matrix. Returns the fasta path."""
    fasta_path = os.path.join(sample_dir, 'simulated.fasta')
    sim_entries = [
        ('_treePath',        config['tree_path']),
        ('_outputFasta',     fasta_path),
        ('_outputTree',      os.path.join(sample_dir, 'simulated.nwk')),
        ('_numSites',        str(config['n_sites'])),
        ('_seed',            str(config['seed'])),
        ('_rootLambda',      str(config['root_lambda'])),
        ('_minState',        '0'),
        ('_maxState',        '200'),
        ('_branchMul',       str(config['branch_mul'])),
        ('_gain',            str(config['gain'])),
        ('_loss',            str(config['loss'])),
        ('_innovation',      str(config['innovation'])),
        ('_elimination',     str(config['elimination'])),
        ('_gainFunc',        'CONST'),
        ('_lossFunc',        'CONST'),
        ('_innovationFunc',  'CONST'),
        ('_eliminationFunc', 'CONST'),
    ]
    sim_param_path = os.path.join(sample_dir, 'sim_params.txt')
    write_param_file(sim_param_path, sim_entries)
    run_binary(SIM_BIN, sim_param_path)
    return fasta_path


# ── Bootstrap param file ───────────────────────────────────────────────────────

def write_bootstrap_param_file(config, fasta_path, sample_dir):
    """Write a genEvol param file pointing to the simulated data.
    parametric_bootstrap.run_setup() will read this to fit the base model
    and build the bootstrap templates.
    """
    param_path = os.path.join(sample_dir, 'bootstrap_param.txt')
    entries = [
        ('_treePath',        config['tree_path']),
        ('_dataPath',        fasta_path),
        ('_branchMul',       str(config['branch_mul'])),
        ('_gain',            str(config['gain'])),
        ('_loss',            str(config['loss'])),
        ('_innovation',      str(config['innovation'])),
        ('_elimination',     str(config['elimination'])),
        ('_gainFunc',        'CONST'),
        ('_lossFunc',        'CONST'),
        ('_innovationFunc',  'CONST'),
        ('_eliminationFunc', 'CONST'),
        ('_minState',        '0'),
        ('_maxState',        '200'),
    ]
    write_param_file(param_path, entries)
    return param_path


# ── Save ───────────────────────────────────────────────────────────────────────

def save_sample(sample_dir, config, features, delta_aics):
    with open(os.path.join(sample_dir, 'config.json'), 'w') as f:
        json.dump(config, f, indent=2)
    with open(os.path.join(sample_dir, 'features.json'), 'w') as f:
        json.dump(features, f, indent=2)
    with open(os.path.join(sample_dir, 'delta_aics.txt'), 'w') as f:
        for v in delta_aics:
            f.write(f'{v}\n')


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description='Generate one (X, y) bootstrap training sample.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument('--sample-id',    type=int, required=True,
                        help='Sample index (also offsets the seed)')
    parser.add_argument('--n-replicates', type=int, default=100,
                        help='Bootstrap replicates per sample')
    parser.add_argument('--output-dir',   required=True,
                        help='Root directory; sample written to <output-dir>/sample_NNNN/')
    parser.add_argument('--seed',         type=int, default=42,
                        help='Base RNG seed; actual seed = seed + sample_id')
    parser.add_argument('--hpc',           action='store_true',
                        help='Run bootstrap replicates as a SLURM array job')
    parser.add_argument('--test',          action='store_true',
                        help='Pin n_species=4, n_sites=200, n_replicates=5 for fast smoke-testing')
    parser.add_argument('--tree-size-range', type=int, nargs=2, default=[4, 50],
                        metavar=('MIN', 'MAX'),
                        help='Species count range for tree generation (default: 4 50)')
    args = parser.parse_args()

    if args.test and args.n_replicates == 100:
        args.n_replicates = 5

    seed = args.seed + args.sample_id
    rng  = random.Random(seed)

    sample_dir = os.path.join(os.path.realpath(args.output_dir),
                              f'sample_{args.sample_id:04d}')
    os.makedirs(sample_dir, exist_ok=True)

    print(f'[sample {args.sample_id}]  seed={seed}  dir={sample_dir}'
          + ('  [TEST MODE]' if args.test else ''))

    # 1. Sample configuration
    config = sample_config(rng, n_species_range=args.tree_size_range)
    if args.test:
        config['n_species'] = 4
        config['n_sites']   = 200
    config.update({'sample_id': args.sample_id, 'seed': seed,
                   'n_replicates': args.n_replicates})
    print(f'  n_species={config["n_species"]}  n_sites={config["n_sites"]}  '
          f'gain={config["gain"]:.3f}  loss={config["loss"]:.3f}')

    # 2. Generate tree
    print('  generating tree...')
    tree_path, branch_mul = generate_tree(config['n_species'], rng, sample_dir)
    config['tree_path']  = tree_path
    config['branch_mul'] = branch_mul

    # 3. Simulate gene count matrix
    print('  simulating gene counts...')
    fasta_path = run_simulation(config, sample_dir)

    # 4. Write param file and run bootstrap (base fit + replicates)
    print(f'  running bootstrap ({args.n_replicates} replicates)...')
    param_path = write_bootstrap_param_file(config, fasta_path, sample_dir)

    bootstrap_args = SimpleNamespace(
        param_file=param_path,
        output_dir=sample_dir,
        seed=seed,
        n_replicates=args.n_replicates,
        keep_tmp=True,
    )
    if args.hpc:
        delta_aics = run_hpc(bootstrap_args)
    else:
        delta_aics = run_full(bootstrap_args)

    # 5. Extract features
    print('  extracting features...')
    from parametric_bootstrap import parse_ml_params
    with open(os.path.join(sample_dir, 'base_model_log.txt')) as f:
        base_log = f.read()
    ml_params = parse_ml_params(base_log)
    features = extract_features(tree_path, ml_params, fasta_path)

    # 6. Save
    save_sample(sample_dir, config, features, delta_aics)
    threshold = sorted(delta_aics)[int(len(delta_aics) * 0.95) - 1]
    print(f'  done.  ΔAIC 95th pct = {threshold:.2f}')
    return 0


if __name__ == '__main__':
    sys.exit(main())