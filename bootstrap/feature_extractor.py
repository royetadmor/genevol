"""Extract the feature vector X from a sample's tree, ML params, and gene count matrix.

"""

import re

import dendropy
import numpy as np


def extract_features(tree_path, ml_params, fasta_path):
    """Build feature vector X for one sample.

    Args:
        tree_path:  path to the .newick file
        ml_params:  dict returned by parse_ml_params() (BPP param names → floats)
        fasta_path: path to the gene count matrix (TSV with Organizem header)

    Returns:
        Flat dict of feature name → float, suitable for JSON serialization.
    """
    return {
        **_tree_features(tree_path),
        **_ml_features(ml_params),
        **_matrix_features(fasta_path),
    }


# ── Tree features ──────────────────────────────────────────────────────────────

def _tree_features(tree_path):
    tree = dendropy.Tree.get(path=tree_path, schema='newick')

    # Branch length stats
    branches = np.array([
        e.length for e in tree.preorder_edge_iter()
        if e.tail_node is not None and e.length is not None
    ])
    max_depth = max(
        leaf.distance_from_root() for leaf in tree.leaf_node_iter()
    )

    # Patristic distance matrix → summary stats
    pdm = tree.phylogenetic_distance_matrix()
    leaves = list(tree.leaf_node_iter())
    dists = np.array([
        pdm(l1.taxon, l2.taxon)
        for i, l1 in enumerate(leaves)
        for l2 in leaves[i + 1:]
    ])

    # Tree shape indices
    sackin = _sackin_index(tree)
    colless = _colless_index(tree)
    gamma = _gamma_statistic(tree)

    return {
        # Branch length stats
        'n_species':         len(leaves),
        'total_tree_length': float(branches.sum()),
        'avg_brlen':         float(branches.mean()),
        'brlen_variance':    float(branches.var()),
        'max_depth':         float(max_depth),
        # Patristic distance summary
        'dist_mean':         float(dists.mean()),
        'dist_variance':     float(dists.var()),
        'dist_skewness':     float(_skewness(dists)),
        'dist_min':          float(dists.min()),
        'dist_max':          float(dists.max()),
        'dist_median':       float(np.median(dists)),
        # Tree shape
        'sackin_index':      float(sackin),
        'colless_index':     float(colless),
        'gamma_statistic':   float(gamma),
    }


def _sackin_index(tree):
    """Sum of the number of ancestors for each leaf (unnormalized)."""
    return sum(
        len(list(leaf.ancestor_iter(inclusive=False)))
        for leaf in tree.leaf_node_iter()
    )


def _colless_index(tree):
    """Sum of |left_leaves - right_leaves| over all internal nodes."""
    total = 0
    for node in tree.preorder_node_iter():
        children = list(node.child_nodes())
        if len(children) == 2:
            total += abs(
                children[0].num_child_nodes() - children[1].num_child_nodes()
            )
    return total


def _gamma_statistic(tree):
    """Pybus-Harvey gamma: > 0 means tips accumulate toward the present."""
    depths = sorted(n.distance_from_root() for n in tree.preorder_node_iter()
                    if n is not tree.seed_node)
    n = len(depths)
    if n < 2:
        return 0.0
    intervals = np.diff([0.0] + depths)
    g_sum = sum((i + 1) * intervals[i] for i in range(n - 1))
    T = sum((i + 2) * intervals[i] for i in range(n - 1))
    mean_T = T / (n - 1)
    var_T = T ** 2 / (12 * (n - 1))
    return (g_sum / (n - 1) - mean_T / 2) / (mean_T * (var_T ** 0.5)) if var_T > 0 else 0.0


def _skewness(arr):
    mu = arr.mean()
    sigma = arr.std()
    if sigma == 0:
        return 0.0
    return float(np.mean(((arr - mu) / sigma) ** 3))


# ── ML parameter features ──────────────────────────────────────────────────────

def _ml_features(ml_params):
    features = {}
    for rate_type, feat_key in [
        ('gain',        'ml_gain'),
        ('loss',        'ml_loss'),
        ('innovation',  'ml_innovation'),
        ('elimination', 'ml_elimination'),
    ]:
        for name, val in ml_params.items():
            if re.match(rf'GeneCount\.{rate_type}0_1', name):
                features[feat_key] = val
                break
    if 'Poisson.lambda' in ml_params:
        features['ml_root_lambda'] = ml_params['Poisson.lambda']

    # Interaction features
    if 'ml_gain' in features and 'ml_loss' in features:
        features['ml_gain_minus_loss'] = features['ml_gain'] - features['ml_loss']
    if 'ml_innovation' in features and 'ml_elimination' in features:
        features['ml_innovation_minus_elimination'] = (
            features['ml_innovation'] - features['ml_elimination']
        )

    return features


# ── Gene count matrix features ─────────────────────────────────────────────────

def _matrix_features(fasta_path):
    with open(fasta_path) as f:
        header = f.readline()
        n_families = max(0, len(header.strip().split('\t')) - 1)
        counts = []
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) > 1:
                counts.extend(int(x) for x in parts[1:])

    if not counts:
        return {'n_gene_families': n_families}

    arr = np.array(counts, dtype=float)
    return {
        'n_gene_families': n_families,
        'mean_count':      float(arr.mean()),
        'var_count':       float(arr.var()),
        'max_count':       float(arr.max()),
        'fraction_zeros':  float((arr == 0).mean()),
    }