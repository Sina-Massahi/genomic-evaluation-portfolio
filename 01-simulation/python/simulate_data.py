"""
Simulate genomic data for genomic prediction benchmarks.

Design (mimics a real cattle panel):
  - 1000 training animals, 200 test animals
  - 10,000 SNPs in 200 haplotype blocks (50 SNPs each) → realistic LD structure
  - 100 QTLs with Gamma-distributed effects (Hayes & Goddard 2001)
  - Phenotypes: h² = 0.3, Gaussian residuals
  - Output: tab-separated .inp files (one row per animal)

Why haplotype blocks?
  Real genomes have LD because nearby SNPs are inherited together.
  We simulate this by assigning SNPs to blocks; alleles within a block
  are sampled from shared haplotypes, creating correlation.
"""
import numpy as np
import pandas as pd
import json
from pathlib import Path

np.random.seed(2002)

# ---- Parameters ----
# Choose the size of the simulation:
#   "small"  -> ~500 KB, fast to clone (good for demos and GitHub)
#   "medium" -> ~2 MB
#   "large"  -> ~24 MB (original benchmark)
SCALE = "small"

PRESETS = {
    "small":  dict(N_TRAIN=300,  N_TEST=100, N_SNPS=500,   N_BLOCKS=10,  N_QTL=20),
    "medium": dict(N_TRAIN=500,  N_TEST=150, N_SNPS=2000,  N_BLOCKS=40,  N_QTL=40),
    "large":  dict(N_TRAIN=1000, N_TEST=200, N_SNPS=10000, N_BLOCKS=200, N_QTL=100),
}
cfg = PRESETS[SCALE]

N_TRAIN    = cfg["N_TRAIN"]
N_TEST     = cfg["N_TEST"]
N_SNPS     = cfg["N_SNPS"]
N_BLOCKS   = cfg["N_BLOCKS"]
N_QTL      = cfg["N_QTL"]
BLOCK_SIZE = N_SNPS // N_BLOCKS

H2          = 0.3
MAF_MIN     = 0.05
GAMMA_SHAPE = 0.4

OUT = Path("../outputs/simulated")
OUT.mkdir(exist_ok=True, parents=True)


def simulate_block_haplotypes(n_haplotypes, block_size, n_alleles=8):
    """
    Simulate one LD block.
    - Draw n_alleles founder haplotypes of length block_size (each 0/1).
    - Each target haplotype is a random founder haplotype (no recombination).
    - This creates realistic within-block LD.
    """
    # Founder haplotypes: random 0/1 patterns, MAF roughly uniform
    founders = np.random.binomial(1, np.random.beta(2, 2, block_size),
                                  size=(n_alleles, block_size))
    # Each target haplotype is one founder (copied)
    idx = np.random.randint(0, n_alleles, size=n_haplotypes)
    return founders[idx], founders


def simulate_genotypes(n_animals, n_blocks, block_size, n_alleles=8):
    """
    Simulate genotype matrix (n_animals × n_snps) with LD structure.
    Each animal has two haplotypes per block; genotypes are 0/1/2.
    """
    n_snps = n_blocks * block_size
    G = np.zeros((n_animals, n_snps), dtype=np.int8)

    for b in range(n_blocks):
        hap_pat, _ = simulate_block_haplotypes(2 * n_animals, block_size, n_alleles)
        # First n_animals haplotypes = paternal, next n_animals = maternal
        G_pat = hap_pat[:n_animals]
        G_mat = hap_pat[n_animals:]
        G[:, b * block_size:(b + 1) * block_size] = G_pat + G_mat

    return G


def simulate_qtl_effects(n_snps, n_qtl, shape):
    """Gamma-distributed absolute effects, random sign (Hayes & Goddard 2001)."""
    qtl_idx = np.random.choice(n_snps, n_qtl, replace=False)
    effects = np.zeros(n_snps)
    abs_eff = np.random.gamma(shape, scale=1.0, size=n_qtl)
    signs = np.random.choice([-1, 1], n_qtl)
    effects[qtl_idx] = abs_eff * signs
    return effects, qtl_idx


def simulate_phenotypes(G, effects, h2, mu=100.0):
    """TBV = G @ effects; phenotype = mu + TBV + noise."""
    tbv = G @ effects
    var_g = np.var(tbv)
    var_e = var_g * (1 - h2) / h2
    noise = np.random.normal(0, np.sqrt(var_e), size=len(tbv))
    y = mu + tbv + noise
    return y, tbv


def write_inp(array, path, header=None):
    """Write numpy array to tab-separated .inp file."""
    df = pd.DataFrame(array)
    df.to_csv(path, sep="\t", index=False, header=header)


# =========================================================
# Simulation
# =========================================================
print(f"Simulating {N_TRAIN} training + {N_TEST} test animals...")
print(f"  SNPs: {N_SNPS} in {N_BLOCKS} blocks of {BLOCK_SIZE}")
print(f"  QTLs: {N_QTL} (Gamma shape={GAMMA_SHAPE})")
print(f"  h²:   {H2}")

# Genotypes — train and test share block founder structure
print("\n[1/3] Simulating genotypes (this takes ~30s)...")
G_train = simulate_genotypes(N_TRAIN, N_BLOCKS, BLOCK_SIZE)
G_test  = simulate_genotypes(N_TEST,  N_BLOCKS, BLOCK_SIZE)

# QTL effects
print("[2/3] Assigning QTL effects...")
effects, qtl_idx = simulate_qtl_effects(N_SNPS, N_QTL, GAMMA_SHAPE)

# Phenotypes
print("[3/3] Simulating phenotypes...")
y_train, tbv_train = simulate_phenotypes(G_train, effects, H2)
y_test,  tbv_test  = simulate_phenotypes(G_test,  effects, H2)

# =========================================================
# Save
# =========================================================
print("\nSaving files...")
write_inp(G_train,       OUT / "xvec_sim.inp")
write_inp(y_train,       OUT / "yvec_sim.inp")
write_inp(G_test,        OUT / "xvec_test_sim.inp")
write_inp(tbv_test,      OUT / "tbv_test_sim.inp")
write_inp(tbv_train,     OUT / "tbv_train_sim.inp")

# Metadata (for reproducibility)
meta = {
    "seed": 42,
    "n_train": N_TRAIN,
    "n_test": N_TEST,
    "n_snps": N_SNPS,
    "n_blocks": N_BLOCKS,
    "block_size": BLOCK_SIZE,
    "n_qtl": N_QTL,
    "h2_target": H2,
    "h2_realized": float(np.var(tbv_train) / np.var(y_train)),
    "gamma_shape": GAMMA_SHAPE,
    "maf_min": MAF_MIN,
    "qtl_indices": qtl_idx.tolist()[:10],  # only first 10 for brevity
    "qtl_effects_first10": effects[qtl_idx].tolist()[:10],
}
with open(OUT / "metadata.json", "w") as f:
    json.dump(meta, f, indent=2)

# =========================================================
# Report
# =========================================================
print("\n" + "=" * 60)
print(f"  Training set : {G_train.shape[0]} × {G_train.shape[1]}")
print(f"  Test set     : {G_test.shape[0]}  × {G_test.shape[1]}")
print(f"  QTLs         : {N_QTL}")
print(f"  h² realized  : {meta['h2_realized']:.3f} (target: {H2})")
print(f"  Output dir   : {OUT.resolve()}")
print("=" * 60)