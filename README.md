# Population_Genetic_simulator

### evosim — a simple evolutionary simulator

`evosim` simulates how allele frequencies change over generations. It covers:

- **Part 1:** one population of fixed size with genetic drift only (Wright–Fisher model)
- **Part 2:** population histories read from a standard [demes](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html) file (size changes, splits, merges, migration, pulses)
- **Part 3:** several alleles that appear at a chosen time and place, with mutation and selection

It can be used from the terminal, from Python, or through a graphical window.
Every run is reproducible: the same `--seed` always gives the same result.

---
## Team members
| Name | ID |
|------|--------|
| Caroline Ehab | 4230163 |
| Ghazzl Hossam | 1220266 |
| Khadija Ali | 4230337 |
| Mohamed Mostafa | 4230197 |

---
## Hosting on Codeberg
https://codeberg.org/carolineelbaiady/Population_Genetic_simulator.git

---
## 1. Installation

You need **Python 3.9 or newer**. Install directly from this repository with pip:

```bash
pip install git+https://github.com/carolineehab7/Population_Genetic_simulator
```

pip also installs the dependencies: `numpy`, `matplotlib`, `pyyaml` and `demes`.
The graphical window uses Tkinter, which comes with Python.

To run the tests or change the code, clone the repository instead:

```bash
git clone https://github.com/carolineehab7/Population_Genetic_simulator
cd Population_Genetic_simulator
pip install -e ".[test]"
```

> If the `evosim` command is not found, use `python -m evosim` instead.

---

## 2. Quick start


```bash
#To try it from the terminal
# Part 1: one population of 50 individuals, allele starts at 30%
evosim wf --N 50 --p0 0.3 --generations 300 --replicates 3 --seed 42

# Parts 2 and 3: a demography with three alleles
evosim demes examples/split_migration.yaml --alleles examples/alleles.yaml --seed 1

#To use the GUI
python -m evosim.gui
```

The terminal commands print a summary and show a plot of allele frequency over time. The GUI displays the results inside its window.
Add `--out plot.png` to save the plot instead, or `--no-plot` to only print the results.
Clone the repository and run the example commands from the repository folder, which contains the `examples/` directory.

---

## 3. Part 1 – Fixed population size

```bash
evosim wf --N 50 --p0 0.3 --generations 300 --replicates 3 --seed 42
```

| Option | Meaning | Default |
|--------|---------|---------|
| `--N` | population size (diploid individuals, so 2N gene copies) | 100 |
| `--p0` | starting allele frequency (0 to 1) | 0.5 |
| `--generations` | maximum number of generations (once an allele is fixed or lost, it stays that way) | 200 |
| `--replicates` | number of independent runs | 5 |
| `--seed` | random seed (same seed = same result) | random |
| `--out FILE` | save the plot to a file | show it |
| `--no-plot` | only print the results | |

Output:

```
Wright-Fisher: N=50, p0=0.3, 300 generations, seed=42
  replicate 1: final frequency 0.000 -> lost (in generation 87)
  replicate 2: final frequency 0.000 -> lost (in generation 27)
  replicate 3: final frequency 1.000 -> fixed (in generation 128)
```

For each replicate the program reports whether the allele was **fixed** (frequency 1),
**lost** (frequency 0) or is **still segregating**, and in which generation it was fixed or lost.

---

## 4. Part 2 – Demography from a demes file

```bash
evosim demes examples/split_migration.yaml --seed 1
```

| Option | Meaning | Default |
|--------|---------|---------|
| `demes_file` | path to a demes YAML file | required |
| `--alleles FILE` | alleles file (in Part 3) | one neutral allele `A` at 0.5 |
| `--replicates` | number of independent runs (a whole number, at least 1) | 1 |
| `--burn-in` | extra generations simulated before the oldest event (0 or more) | 100 |
| `--seed`, `--out`, `--no-plot` | same as part 1 | |

**Supported:** times in generations or years (converted with `generation_time`), constant,
exponential and linear size changes, several populations, splits, merges/admixture,
continuous migration (with start and end times) and pulses.

**Time:** demes counts time backwards ("generations ago", 0 = today). The simulation starts
`burn-in` generations before the oldest event and runs forward to today. In the plots and
output, generation 0 is the start of the simulation.

**Example files** (in `examples/`):

| File | What it describes |
|------|-------------------|
| `constant.yaml` | one population, always 500 individuals |
| `growth.yaml` | 1000 individuals, crash to 50 at 200 generations ago, then exponential growth to 2000 |
| `split_migration.yaml` | a population splits into A and B 300 generations ago; A and B exchange migrants; a 20% pulse from A into B 50 generations ago |
| `merge.yaml` | two populations X and Y merge 50/50 into one, 100 generations ago |
| `years.yaml` | a split with times written in years (25 years per generation) |

**Limitations:**
- Time moves in whole generations: an event at time T affects the first generation after T.
- Two pulses at exactly the same time both take migrants from the previous generation.
- A newly created population starts sending migrants from its second generation.

---

## 5. Part 3 – Alleles, mutation and selection

Alleles are described in a YAML file. Allele 0 is always the **wild type**; you only list the others.

```yaml
# examples/alleles.yaml
alleles:
  - name: neutral
    frequency: 0.3                    # no start_time: present from the start everywhere
  - name: beneficial
    start_time: 250                   # appears 250 generations ago...
    population: A                     # ...in population A
    frequency: 0.05
    selection: 0.02
  - name: deleterious
    start_time: 250
    population: B
    frequency: 0.2
    selection: -0.01
    mutation_from_wild_type: 1.0e-4   # wild type -> this allele
    mutation_to_wild_type: 1.0e-5     # this allele -> wild type
```

| Field | Meaning | Default |
|-------|---------|---------|
| `name` | name of the allele | required |
| `frequency` | frequency when it appears | 0 |
| `start_time` | when it appears, in generations ago | present from the start |
| `population` | where it appears | every population at the start |
| `selection` | selection coefficient *s*: > 0 beneficial, 0 neutral, < 0 deleterious | 0 |
| `mutation_from_wild_type` | mutation rate *u* from the wild type to this allele | 0 |
| `mutation_to_wild_type` | mutation rate *v* from this allele back to the wild type | 0 |

Example:

```bash
evosim demes examples/split_migration.yaml --alleles examples/alleles.yaml --seed 1 --no-plot
```
```
  replicate 1:
    ancestral (last generation 100): neutral=0.456 (still segregating), beneficial=0.000 (never present), deleterious=0.000 (never present)
    A (last generation 400): neutral=0.217 (still segregating), beneficial=0.590 (still segregating), deleterious=0.000 (lost)
    B (last generation 400): neutral=0.425 (still segregating), beneficial=0.158 (still segregating), deleterious=0.003 (still segregating)
```

The beneficial allele rises in A and reaches B by migration; the deleterious allele is pushed
down by selection. "Never present" means the allele was never observed at a positive frequency in that population during the simulation.

Wrong inputs give a clear error, for example an unknown population name, a misspelled
field, a frequency above 1, or `--replicates 0`.

---

## 6. Graphical interface

```bash
python -m evosim.gui
```

- **Fixed size** tab: choose N, generations, replicates and seed, and the starting frequency with a slider.
- **Demography** tab: pick a demes file and an optional alleles file with **Browse**, and set replicates, burn-in and seed.
- Press **Run simulation**: the plot, three summary numbers and a results table appear on the right.
  **Save plot...** saves the plot as PNG or PDF. Wrong values show a pop-up message.

The window uses the same functions as the terminal commands, so the same settings and seed give the same results.

<img width="956" height="555" alt="Screenshot 2026-12-22 210704" src="https://github.com/user-attachments/assets/d48eb98a-abe0-49a0-9dff-386b357940e3" />
<img width="953" height="551" alt="Screenshot 2026-12-22 210717" src="https://github.com/user-attachments/assets/89056bc9-65d6-4aeb-8546-506d97617501" />



---

## 7. Using evosim from Python

```python
from evosim import simulate_wright_fisher, outcome, simulate, Allele

# Part 1: array of shape (replicates, generations + 1)
freqs = simulate_wright_fisher(N=100, p0=0.5, generations=200, replicates=5, seed=1)
print([outcome(f) for f in freqs[:, -1]])

# Parts 2 and 3
alleles = [Allele("good", frequency=0.01, start_time=200, population="A", selection=0.02)]
result = simulate("examples/split_migration.yaml", alleles, replicates=3, seed=1)
run = result["runs"][0]                 # first replicate
print(run["A"]["freq"][-1])             # final frequencies in A (wild type first)
```

## 8. Equations

**Notation:** a population has $N$ diploid individuals, so $2N$ gene copies.
$p_i$ is the frequency of allele $i$ (allele $0$ is the wild type).

Steps 1–3 and the population-size formulas follow the demes specification and software (Gower et al. 2022).
Steps 5–7 are standard population-genetics models (Hartl & Clark 2007); for more than two alleles,
drift uses the K-allele Wright–Fisher model with multinomial sampling (Ewens 2004).
Step 4 is a design choice of this program: a new allele takes its share proportionally from the
alleles already present, so the frequencies always add up to 1.

Every generation, each population goes through these 7 steps, in this order:

**1. Parents.** A new population takes its gene pool from its ancestors, with ancestry proportions $w_a$
(one ancestor means a split, several mean a merge):

$$p_i = \sum_a w_a \, p_i^{(a)}$$

**2–3. Pulse and continuous migration.** If a fraction $m_k$ of the parents come from population $k$:

$$p_i' = \Big(1 - \sum_k m_k\Big)\, p_i + \sum_k m_k \, p_i^{(k)}$$

**4. New allele.** When allele $j$ appears with frequency $f$, all other alleles shrink to make room:

$$p_i' = p_i\,(1 - f) \quad (i \neq j), \qquad p_j' = p_j\,(1 - f) + f$$

**5. Mutation.** With $u_i$ the rate from the wild type to allele $i$, and $v_i$ the rate back:
Mutation involving an allele with a specified start time is disabled until that allele is introduced.

$$p_i' = p_i\,(1 - v_i) + p_0\,u_i \qquad\qquad p_0' = p_0\Big(1 - \sum_i u_i\Big) + \sum_i p_i\,v_i$$

**6. Selection.** Allele $i$ has fitness $w_i = 1 + s_i$ (the wild type has $s_0 = 0$):

$$p_i' = \frac{p_i\,w_i}{\sum_j p_j\,w_j}$$

**7. Genetic drift (Wright–Fisher sampling).** The next generation's $2N$ gene copies are drawn at random:

$$(k_0, k_1, \dots) \sim \text{Multinomial}(2N;\ p_0, p_1, \dots), \qquad p_i' = \frac{k_i}{2N}$$

With only two alleles (Part 1), this is $k \sim \text{Binomial}(2N, p)$.

**Population size.** In an epoch that starts at time $t_0$ with size $N_0$ and ends at time $t_1$ with size $N_1$
(times in generations ago):

| Size change | Formula |
|-------------|---------|
| constant | $N(t) = N_0$ |
| exponential | $N(t) = N_0 \, e^{\,r (t_0 - t)}$, with $r = \ln(N_1 / N_0) / (t_0 - t_1)$ |
| linear | $N(t) = N_0 + (N_1 - N_0)\,(t_0 - t) / (t_0 - t_1)$ |

Sizes are rounded to whole numbers.

**Useful results.** Under drift alone, the expected frequency does not change, $E[p'] = p$, and its
variance is $p(1-p)/2N$. In a finite, isolated population under drift alone, an allele's probability of eventual fixation equals its initial frequency (Kimura 1962; Hartl & Clark 2007).

---

## 9. Choice of selection coefficients

- **Beneficial allele, $s = +0.02$.** Strong positive selection in humans, such as lactase persistence
  in Europeans, has been estimated at roughly $+0.01$ to $+0.15$ (Bersaglieri et al. 2004; Gerbault et al. 2011).
- **Deleterious allele, $s = -0.01$.** Most new mutations in genes are harmful, ranging from weakly
  deleterious (around $-0.001$) to strongly deleterious (below $-0.01$) (Eyre-Walker & Keightley 2007).
- **Neutral allele, $s = 0$.** As in the neutral theory (Kimura 1983).

The mutation rates in the example ($10^{-4}$ and $10^{-5}$) are much higher than the human rate of
about $1.2 \times 10^{-8}$ per base per generation (Kong et al. 2012). We use larger values so the
effect of mutation is visible in a short simulation.

When $|s|$ is much smaller than $1/(2N)$, genetic drift generally dominates selection and the allele behaves approximately like a neutral one.

---

## 10. Reproducibility and tests

All randomness comes from one random generator, `numpy.random.default_rng(seed)`, so the same seed
and inputs always give the same output.

To run the tests (after `pip install -e ".[test]"`):

```bash
pytest
```

All **55 tests** should pass:

| Test file | What it checks |
|-----------|----------------|
| `test_wright_fisher.py` | Part 1: output shape, reproducibility, fixation and loss, drift keeps the mean frequency |
| `test_demography.py` | Part 2: population sizes, splits, merges, pulses, migration, years to generations, clear errors |
| `test_alleles.py` | Part 3: the equations, beneficial > neutral > deleterious, mutation, reading the alleles file |
| `test_simulation_and_cli.py` | alleles appear at the right time and place, the terminal commands |
| `test_input_and_event_regressions.py` | invalid replicates and burn-in values, exact timing of a new allele |
| `test_gui.py` | the functions behind the window's Run buttons (skipped if Tkinter is missing) |

---

## 11. Project structure

```
Population_Genetic_simulator/
├── evosim/
│   ├── wright_fisher.py   Part 1: fixed-size Wright-Fisher model
│   ├── demography.py      reads demes files: which populations exist, and their sizes
│   ├── simulator.py       Parts 2-3: the generation-by-generation loop
│   ├── alleles.py         alleles file and the equations (introduce, mutate, select, sample)
│   ├── plotting.py        plots
│   ├── cli.py             the evosim terminal command
│   ├── gui.py             the graphical window
│   ├── __main__.py        makes "python -m evosim" work
│   └── __init__.py        the package's public functions
├── examples/              example demes files and alleles file
├── tests/                 automatic tests (pytest)
└── pyproject.toml         packaging (pip install)
```

---

## 12. References

1. Bersaglieri, T. et al. (2004). Genetic signatures of strong recent positive selection at the lactase gene. *American Journal of Human Genetics*, 74, 1111–1120.
2. Eyre-Walker, A. & Keightley, P. D. (2007). The distribution of fitness effects of new mutations. *Nature Reviews Genetics*, 8, 610–618.
3. Gerbault, P. et al. (2011). Evolution of lactase persistence: an example of human niche construction. *Philosophical Transactions of the Royal Society B*, 366, 863–877.
4. Gower, G. et al. (2022). Demes: a standard format for demographic models. *Genetics*, 222(3), iyac131.
5. Hartl, D. L. & Clark, A. G. (2007). *Principles of Population Genetics* (4th ed.). Sinauer.
6. Kimura, M. (1983). *The Neutral Theory of Molecular Evolution*. Cambridge University Press.
7. Kong, A. et al. (2012). Rate of de novo mutations and the importance of father's age to disease risk. *Nature*, 488, 471–475.
8. Ewens, W. J. (2004). *Mathematical Population Genetics I: Theoretical Introduction* (2nd ed.). Springer.
9. Kimura, M. (1962). On the probability of fixation of mutant genes in a population. *Genetics*, 47(6), 713–719.
