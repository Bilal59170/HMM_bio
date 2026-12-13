# Particle filters for demographic inference from genomes

Code for the project of "Sequential Monte Carlo" course of ENSAE and Datascience Masters course. We infer local genealogical trees along the genome with particle filters. We follow the Markov jump particle filter framework of the paper below.

**Code:**
- `pf_genomics_smc.ipynb`: generates synthetic data with a known dynamics of the population $N_e.$ Runs the Bootstrap and Auxiliary particle filters with library [`particles`](https://github.com/nchopin/particles), and compares the inferred trees with the true ones.
- `requirements.txt`: Python dependencies to install with `pip install -r requirements.txt` before opening the notebook.

**Reference:** Henderson D, Zhu S(Joe), Cole CB, Lunter G (2021) Demographic inference from multiple whole genomes using a particle filter for continuous Markov jump processes. PLoS ONE 16(3): e0247647. https://doi.org/10.1371/journal.pone.0247647

