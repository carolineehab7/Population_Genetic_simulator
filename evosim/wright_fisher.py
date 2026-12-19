import numpy as np

def simulate_wright_fisher(N, p0, generations, replicates=1, seed=None):
    # N: no of diploid individuals
    # p0: starting frequency of the allele (between 0 and 1)
    # generations: numnber of generations to simulate
    # replicates: number of independent runs to do
    # seed: random seed. The same seed always gives the same result.
    if N < 1:
        raise ValueError("N must be at least 1")
    if not 0 <= p0 <= 1:
        raise ValueError("p0 must be between 0 and 1")
    if generations < 1:
        raise ValueError("generations must be at least 1")
    if replicates < 1:
        raise ValueError("replicates must be at least 1")

    
    rng = np.random.default_rng(seed)
    freqs = np.zeros((replicates, generations + 1))
    freqs[:, 0] = p0

    for i in range(1, generations + 1):
        # Number of copies of the allele in the new generation:
        # k ~ Binomial(2N, p) where p is last generation's frequency.
        copies = rng.binomial(2 * N, freqs[:, i - 1])
        freqs[:, i] = copies / (2 * N)

    return freqs

def outcome(frequency): 
    if frequency == 1:
        return "fixed"
    if frequency == 0:
        return "lost"
    return "still segregating"

def fixation_generation(trajectory):
    for g, p in enumerate(trajectory):
        if p == 0 or p == 1:
            return g
    return None
