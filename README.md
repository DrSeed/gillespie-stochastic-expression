# Gillespie Simulation of Bursty Transcription

> Two genes, both averaging 20 mRNAs per cell. One is steady. The other is silent in some cells and roaring in others. Bulk RNA-seq can't tell them apart.

## Demo Output

![Demo](figures/demo.png)

Produced by stochastic simulation in `demo.py`: single-cell traces, snapshot distributions across 300 cells, and simulated against theoretical noise (Fano factor) for four promoters with the same mean.

## Why This Exists

Gene expression happens one molecule at a time, so it is noisy. Most of that noise doesn't come from transcription itself but from promoters switching ON and OFF, which produces *bursts*. The telegraph model captures this with four rates, and the Gillespie algorithm simulates it exactly. This repo implements both and checks the simulation against the model's analytical mean and Fano factor.

## The Model

| Reaction | Rate | Meaning |
|----------|------|---------|
| OFF -> ON | k_on | Burst frequency |
| ON -> OFF | k_off | Burst duration (1/k_off) |
| ON -> ON + mRNA | k_tx | Transcription while active |
| mRNA -> nothing | gamma x mRNA | Degradation |

Burst size is about k_tx / k_off. A constitutive promoter (always ON) gives Poisson noise, with a Fano factor of 1.

```python
from gillespie import telegraph_ssa, theory
times, mrna, state = telegraph_ssa(k_on=1, k_off=50, k_tx=1000, gamma=1, t_end=10, rng=np.random.default_rng())
```

## When NOT to Use This

- **Large systems or long times.** Exact SSA is slow when molecule counts are high. Use tau-leaping or the chemical Langevin equation.
- **Inferring bursting from scRNA-seq.** Capture inefficiency and cell-size or cell-cycle effects add noise too. Use dedicated inference tools that model them.
- **Genes with feedback or cell-cycle-linked expression** need extra reactions this model doesn't have.

## The Uncomfortable Truth

Zeros in single-cell data aren't always dropouts. A gene with big, rare bursts is genuinely off in many cells at any given moment. Impute those zeros away and you erase the biology.

## Further Reading

- Gillespie D. T. "Exact stochastic simulation of coupled chemical reactions." The Journal of Physical Chemistry (1977).
- Peccoud J. & Ycart B. "Markovian modeling of gene-product synthesis." Theoretical Population Biology (1995).
- Raj A. et al. "Stochastic mRNA synthesis in mammalian cells." PLoS Biology (2006).
