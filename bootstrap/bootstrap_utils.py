"""Shared utilities for the bootstrap pipeline.

Covers param-file I/O, binary execution, output parsing, and path constants.
"""

import os
import re
import subprocess
import sys

SCRIPT_DIR  = os.path.dirname(os.path.realpath(__file__))
REPO_ROOT   = os.path.dirname(SCRIPT_DIR)
GENEVOL_BIN = os.path.join(REPO_ROOT, 'GenEvol', 'genEvol')
SIM_BIN     = os.path.join(REPO_ROOT, 'Simulator', 'simulator')


# ── Param file I/O ─────────────────────────────────────────────────────────────

def parse_param_file(path):
    """Return list of (key, value) pairs; blank/comment lines stored as (None, raw)."""
    entries = []
    with open(path) as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith('#'):
                entries.append((None, stripped))
                continue
            m = re.match(r'^(\S+)\s*=\s*(.+)$', stripped)
            if m:
                entries.append((m.group(1), m.group(2).strip()))
            else:
                entries.append((None, stripped))
    return entries


def entries_to_dict(entries):
    return {k: v for k, v in entries if k is not None}


def set_param(entries, key, value):
    """Update existing key in-place, or append if absent."""
    for i, (k, v) in enumerate(entries):
        if k == key:
            entries[i] = (key, str(value))
            return
    entries.append((key, str(value)))


def remove_params(entries, keys):
    keys = set(keys)
    return [(k, v) for k, v in entries if k not in keys]


def write_param_file(path, entries):
    with open(path, 'w') as f:
        for k, v in entries:
            if k is None:
                f.write(v + '\n')
            else:
                f.write(f"{k} = {v}\n")


def resolve_path(raw, base_dir):
    """Resolve a param-file path relative to base_dir if it isn't absolute."""
    if not raw or os.path.isabs(raw):
        return raw
    return os.path.realpath(os.path.join(base_dir, raw))


# ── Binary execution ───────────────────────────────────────────────────────────

def run_binary(binary, param_path, extra_args=None):
    """Run a genevol-family binary; return combined stdout+stderr. Raises on failure."""
    cmd    = [binary, f"param={param_path}"] + (extra_args or [])
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"[ERROR] {os.path.basename(binary)} failed (exit {result.returncode})",
              file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        raise RuntimeError(
            f"{os.path.basename(binary)} exited with code {result.returncode}"
        )
    return result.stdout + result.stderr


# ── Output parsers ─────────────────────────────────────────────────────────────

def parse_ml_params(stdout):
    """Extract the 'Parameter values:' block from genEvol output.
    Returns {bpp_param_name: float}."""
    params   = {}
    in_block = False
    for line in stdout.split('\n'):
        if 'Parameter values:' in line:
            in_block = True
            continue
        if in_block:
            m = re.match(r'\s+([\w.]+)\s*=\s*([\d.eE+\-]+)', line)
            if m:
                params[m.group(1)] = float(m.group(2))
            elif line.strip() == '':
                break
    return params


def build_sim_param_substitutions(ml_params, pdict):
    """Build param-file substitutions to seed the simulator with ML-fitted values.
    Handles multi-subparam functions (e.g. LINEAR) and Gamma ASRV."""
    subst = {}
    for ptype, key in [('loss',        '_loss'),
                       ('gain',        '_gain'),
                       ('innovation',  '_innovation'),
                       ('elimination', '_elimination')]:
        sub = {}
        for name, val in ml_params.items():
            m = re.match(rf'GeneCount\.{ptype}(\d+)_\d+', name)
            if m:
                sub[int(m.group(1))] = val
        if sub:
            subst[key] = ','.join(str(sub[i]) for i in sorted(sub))
    if 'Poisson.lambda' in ml_params:
        subst['_rootLambda'] = str(ml_params['Poisson.lambda'])
    if 'Gamma.alpha' in ml_params:
        rd = pdict.get('rate_distribution', '')
        m  = re.search(r'n\s*=\s*(\d+)', rd)
        if m:
            subst['rate_distribution'] = (
                f'Gamma(n={m.group(1)}, alpha={ml_params["Gamma.alpha"]})'
            )
    return subst


def parse_bootstrap_delta_aic(stdout):
    """Extract ΔAIC from a 1-WGD-capped genEvol detect run.
    Returns 0.0 if no WGD was detected."""
    if 'No WGD events detected' in stdout:
        return 0.0
    m = re.search(r'^\s*1\s+\d+\s+[\d.eE+\-]+\s+([\d.eE+\-]+)', stdout, re.MULTILINE)
    return float(m.group(1)) if m else 0.0


def count_gene_families(data_path):
    """Count gene family columns in the TSV data file (header minus species column)."""
    with open(data_path) as f:
        header = f.readline()
    return max(1, len(header.strip().split('\t')) - 1)
