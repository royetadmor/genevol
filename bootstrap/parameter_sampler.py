"""Samples a random configuration and generate a tree.

Returns the values needed for the rest of the pipeline; does not run any
external binaries.
"""

from dendropy.simulate import treesim
import os

# ── Sampling ranges ────────────────────────────────────────────────────────────

N_SITES_OPTIONS   = [100, 200, 500, 700, 1000]
N_SPECIES_RANGE   = (4, 50)
GAIN_RANGE        = (0.1, 20.0)
LOSS_RANGE        = (0.1, 20.0)
INNOVATION_MIN    = 0.001
ELIMINATION_MIN   = 0.001
ROOT_LAMBDA_RANGE = (0.5, 5.0)
BRANCH_LEN_RANGE      = (0.5, 5.0)
EXTINCTION_FRAC_RANGE = (0.0, 0.5)


# ── Config sampling ────────────────────────────────────────────────────────────

def sample_config(rng):
    """Draw one random configuration. Enforces gain > innovation, loss > elimination."""
    gain = rng.uniform(*GAIN_RANGE)
    loss = rng.uniform(*LOSS_RANGE)
    return {
        'n_species':   rng.randint(*N_SPECIES_RANGE),
        'n_sites':     rng.choice(N_SITES_OPTIONS),
        'gain':        gain,
        'loss':        loss,
        'innovation':  rng.uniform(INNOVATION_MIN, gain),
        'elimination': rng.uniform(ELIMINATION_MIN, loss),
        'root_lambda': rng.uniform(*ROOT_LAMBDA_RANGE),
    }


# ── Tree generation ────────────────────────────────────────────────────────────

def generate_tree(n_species, rng, work_dir):
    """Generate a random Yule tree with n_species leaves.

    Topology is drawn from a pure-birth process; branch lengths are replaced
    with uniform random values from BRANCH_LEN_RANGE. Writes tree.newick to
    work_dir.

    Returns:
        (newick_path, branch_mul)
        where branch_mul = 1.0 / total_length normalizes total tree length to 1.
    """
    epsilon     = rng.uniform(*EXTINCTION_FRAC_RANGE)
    tree = treesim.birth_death_tree(
        birth_rate=1.0,
        death_rate=epsilon,
        num_extant_tips=n_species,
        rng=rng,
    )

    total_length = 0.0
    for edge in tree.preorder_edge_iter():
        if edge.tail_node is not None:
            bl = rng.uniform(*BRANCH_LEN_RANGE)
            edge.length = bl
            total_length += bl

    newick_str  = tree.as_string(schema='newick').strip()
    newick_path = os.path.join(work_dir, 'tree.newick')
    with open(newick_path, 'w') as f:
        f.write(newick_str + '\n')

    return newick_path, 1.0 / total_length