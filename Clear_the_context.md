# SMC Project: Make things more clear

- [SMC Project: Make things more clear](#smc-project-make-things-more-clear)
  - [Understanding the sequential coalescent with recombination model](#understanding-the-sequential-coalescent-with-recombination-model)
    - [Vocabulary \& Position of the problem](#vocabulary--position-of-the-problem)
    - [Observations (y\_j)\_j: present-day DNA variants](#observations-y_j_j-present-day-dna-variants)
    - [Latent variable x, sequence of tree (and more)](#latent-variable-x-sequence-of-tree-and-more)
    - [Recombination](#recombination)
      - [Recombination and the exit rate](#recombination-and-the-exit-rate)
    - [Coalescence](#coalescence)
    - [Markov jump process from Poisson and Cox processes](#markov-jump-process-from-poisson-and-cox-processes)
        - [Main idea](#main-idea)
        - [Poisson process, uniform rate lambda](#poisson-process-uniform-rate-lambda)
        - [Poisson process, non-uniform rate lambda(s)](#poisson-process-non-uniform-rate-lambdas)
        - [Cox process with marks: equations (8) and (9)](#cox-process-with-marks-equations-8-and-9)
    - [Structure of pi\_x(x)](#structure-of-pi_xx)
      - [What x and x\_s are (Appendix)](#what-x-and-x_s-are-appendix)
      - [Joint model](#joint-model)
  - [The smoothing problem](#the-smoothing-problem)
  - [Filters: course \& qualitative explanation](#filters-course--qualitative-explanation)
    - [Global algorithm, FK and Filters](#global-algorithm-fk-and-filters)
    - [Purpose of Filtering and why consider different approaches](#purpose-of-filtering-and-why-consider-different-approaches)
      - [Purpose of filtering](#purpose-of-filtering)
      - [Why consider different approaches](#why-consider-different-approaches)
    - [Bootstrap vs Guided (qualitative)](#bootstrap-vs-guided-qualitative)
      - [Algorithms](#algorithms)
      - [Discussion](#discussion)
    - [Auxiliary particle filter (APF)](#auxiliary-particle-filter-apf)
      - [Resampling uses the past, auxiliary function the future](#resampling-uses-the-past-auxiliary-function-the-future)
      - [The ideal auxiliary function, and idea of flat weights](#the-ideal-auxiliary-function-and-idea-of-flat-weights)
      - [THe algorithm](#the-algorithm)
  - ["Methods" section of the paper](#methods-section-of-the-paper)
    - [Particle filter (algo 1)](#particle-filter-algo-1)
    - [CMJP (algo 2)](#cmjp-algo-2)
    - [Using Lookahead likelihood to improve the filter (empty)](#using-lookahead-likelihood-to-improve-the-filter-empty)
    - [Choice of waypoints (empty)](#choice-of-waypoints-empty)
    - [EM and Variationnal Bayes for MLE (empty)](#em-and-variationnal-bayes-for-mle-empty)
  - [Other parts](#other-parts)
    - [Misc](#misc)
    - [Marginal likelihood (remark in paper, not used in algo)](#marginal-likelihood-remark-in-paper-not-used-in-algo)
      - [The concept](#the-concept)
      - [Link with L\_t in the course](#link-with-l_t-in-the-course)
      - [What the paper does](#what-the-paper-does)


## Understanding the sequential coalescent with recombination model

### Vocabulary & Position of the problem
We would like to construct genealogical trees froms DNA sequences. 

- **DNA is a sequence of bases**—A, C, G and T. At a given position (*locus*), different chromosome copies may carry different bases. These alternatives are called **alleles**.
- Each person has **two copies of each autosomal chromosome**, one inherited from each parent. Thus, four diploid individuals provide **$S=8$ haploid sequences** (chromosome copies).
- We compare these copies at the **same genomic position**, not at different dates. We observe present-day alleles, **not the ancient mutation events directly**.


### Observations (y_j)_j: present-day DNA variants


$$
y=\{(s_j,A_j)\}_{j=1}^{k},
$$

Symbol & Meaning:
- **$|y|=k$** is the **number of observed variant sites**, not a site itself. Their genomic positions are $s_1,\ldots,s_k$.
- **$S$** is the **number of sampled DNA sequences (chromosome copies)** studied.
- **$A_j\in\{0,1\}^{S}$** gives the alleles across those $S$ copies at variant site $s_j$.

Some remarks:
- $s_j \in [1, L)$ with $L$ the length of the DNA, but $(s_j) \subsetneq [1, L).$ The variant site are observed and taken, we don't have a variant at each position. 
- One can picture the allele data as an **$S\times k$ matrix**: rows are chromosome copies, columns are variant sites.
- It's binary because some sites are **biallelic site**, i.e. there are only two alternatives (A and G e.g). -0 and 1 label the two alleles. For example,

$$
(A,G,A,A)\quad\longrightarrow\quad A_j=(0,1,0,0).
$$

These labels are site-specific: **1 does not always mean G**.

Thus, the intuitive observation **$Y_s$** is the allele pattern across sampled copies at genomic position $s$; the paper records these patterns as **$A_j$** at variant positions **$s_j$**. Observed stretches without variants also provide information.
### Latent variable x, sequence of tree (and more)

**Nodes / Leafs / Branches**
- **Leafs:** The leafs are the $\mathcal{S}$ observed DNA sequences.  
- **Nodes:** An internal node represents a common ancestor of the sampled DNA copies—more precisely, a coalescence event, where two ancestral lineages merge when traced backward. **Its numerical value is its age**, usually measured in generations before the present. 
- **Branch:** a branch’s length represents the elapsed evolutionary time between its child and parent nodes: $$branch_{length}=t_{parent}−t_{child}.$$
For example: 
```
             Ancestor, age 100
               /          \
              /            Ancestor, age 40
             /                /      \
          A, age 0         B, age 0  C, age 0
```

**Link with mutations: some example**
Imagine tracing each copy backward through its ancestors. When two ancestral paths reach the same ancestral DNA copy, they join. This is a **coalescence event**, represented by an internal node.

Here is an illustrative tree: 
```
                      R  (1,000 generations ago)
                     / \
                    /   \
     P (200 generations) Q (400 generations)
             / \               / \
            /   \             /   \
           1     2           3     4
                    Present: u = 0
```
- Copies 1 and 2 share an ancestral copy 200 generations ago.
- Copies 3 and 4 share one 400 generations ago.
- All four share an ancestral copy 1,000 generations ago.

Suppose at a variant site we observe
$$A_j=(1,1,0,0).$$
One possible explanation is a mutation on the branch between $R$ and $P$: copies 1 and 2 inherited that change, while copies 3 and 4 did not. Mutations occur along branches; internal nodes represent shared ancestry, not mutations. 

However, several tree can explain a given observation. Here, for example this other tree:

```
                     R (1,000 generations ago)
                    / \
                   /   \
 P (200 generations)     \
          / \             \
         1   2             ├── 3
                           └── 4

Present: u = 0
```

-> Hence it's needed to observe several locuses to get more accurate trees. 

**Trees and position $s$ in DNA sequence**
- We observe several DNA sequences, and each position $s$ has a hidden local tree describing their ancestry.
- A tree exists even at positions with no observed variation. If $A_s$ records the DNA variant in each sampled copy, a variable position might look like $(0,1,0,1)$; an invariant position might be $(0,0,0,0)$.
- We do not have one tree per mutation as the same tree can apply across a stretch of DNA. The 2 key concepts are 
	- **Mutations**: occur on branches and provide evidence about the underlying tree. 
	- **Recombination**: can change the underlying tree as we move along the genome. 
Hence, a local tree explain the mutations while the change of tree along the locuses explains the recombination. 

Here is some scheme of the tree. 
```
Genomic position → ──────────────────────────────

Local genealogy:   [ Tree A       ][ Tree B       ]
Observed mutations:    *    *          *   *   *
```
-> Let's remark that a given tree, e.g tree A, spans locuses with mutations ( $*$ symbol) and without mutation (no $*$)




### Recombination

For one autosomal chromosome pair, the father has copies \(f_1,f_2\) and the mother has \(m_1,m_2\). Each passes **one** copy to the child, which may contain segments from both of their own copies:

```text
Father:  f₁  A A A A A A      Mother:  m₁  C C C C C C
         f₂  B B B B B B               m₂  D D D D D D
Child:   c_f A A A B B B               c_m C C D D D D
```

Thus $$c_f=\operatorname{mix}(f_1,f_2) \quad c_m=\operatorname{mix}(m_1,m_2).$$ **Recombination** is the exchange of segments that can produce these patchwork copies; it is not a fusion of the parents’ chromosomes.


#### Recombination and the exit rate

Recombination change the ancester while going through the DNA. For example, going through $c_f,$ we switch from $A$ to $B.$ Therefore, **a recombination can change the ancestry we trace** as we move along the genome, so the **local tree can change**. Take the example of 3 DNA sequences. Instead of grouping copies 1 and 2 together in the first tree, we group copies 1 and 3 together in the second. 

An **exit rate** tells us how quickly a Markov process leaves its current state. Intuitively, the more recombination, the quicker a tree changes for another. Here, the state is the local tree \(x_s\), and the process moves along genomic position \(s\), not evolutionary time. Thus, \(\rho(s)B(x_s)\) is the rate of a recombination event on the current tree per nucleotide of genomic distance.

The units are:

$$
\underbrace{\rho(s)}_{\text{per nucleotide per generation}}
\times
\underbrace{B(x_s)}_{\text{total branch length in generations}} =
\underbrace{\rho(s)B(x_s)}_{\text{per nucleotide}}.
$$

Over a very short genomic distance \(\Delta s\), the probability of a recombination event is approximately

$$
\Pr\!\left(
\text{recombination event in } [s,s+\Delta s)
\mid x_s
\right)
\approx
\rho(s)B(x_s)\,\Delta s.
$$

A tree with more total branch length offers more ancestral opportunities for recombination. 

### Coalescence

Look at the genealogy **backwards in time**. Any two people (or, more precisely, two copies of a gene) have a most recent common ancestor. Going back from the present, their two ancestral lineages eventually **merge** into one. That merger is a **coalescence**, and the time at which it happens is the **coalescence time**.

```
present:   A     B     C
           |     |     |
           |_____|     |     <- A and B coalesce (recent)
              |        |
              |________|     <- AB and C coalesce (older)
                  |
              common ancestor of all three
```

A genealogical tree is a sequence of such mergers. In the paper, "evolutionary time" $u$ is the number of generations before the present.

**What is $N_e$?**

$N_e$ is the **effective population size**. It is the size of an idealised population (random mating, constant size, no selection) that would show the same amount of genetic drift as the real population. It is usually smaller than the census size. For example, humans have an $N_e$ of roughly $10{,}000$ even though billions of people are alive today. The number reflects the population's long-term history, including bottlenecks.

For a diploid species, a population of size $N_e$ has $2N_e$ gene copies at each locus.

**Why is the coalescence rate $C(u) = 1/(2N_e(u))$?**

Take two gene copies in the same generation. Each one descends from a copy in the previous generation. The chance that they pick the **same** parent copy is $1/(2N_e)$.That chance is the probability that the two lineages coalesce in one generation, so it is the **pairwise coalescence rate per generation**.
- With $b$ lineages (ancêtre/lignée en français) present, there are many possible pairs. The rate at which a specific lineage merges with any of the other $b-1$ is therefore about $(b-1)\,C$.
- A small population has a high $C$, because lineages find each other quickly.
- A large population has a low $C$, because lineages stay apart for a long time.

For constant $N_e$, two lineages take on average $2N_e$ generations to coalesce. With $N_e = 10{,}000$ that is about $20{,}000$ generations, or $C = 5\times 10^{-5}$.

**Why does $C$ depend on $u$?**

Population size changes over time (expansions, bottlenecks), so $N_e(u)$ is a function of the generation $u$ in the past. This is why the paper's inference of demography amounts to estimating the function $C(u)$. Once you have it, you recover $
N_e(u) = \frac{1}{2C(u)}.$

### Markov jump process from Poisson and Cox processes

##### Main idea
A Markov jump process stays in a state, here a tree, for a random length of the genome. Then it jumps to a new state. The density of a whole path is built from two pieces:

- Staying: the probability of no jump during a stretch, which is $\exp{-\text{rate}\times\text{length}}$.
- Jumping: the density that a jump happens at a given place, which is the rate at that place.

For example, for a constant rate $q$ the waiting time until the next jump has density $q,e^{-qt}$. The formula for $\pi_x(x)$ is this idea repeated for every jump.
##### Poisson process, uniform rate lambda
A Poisson process with rate $\lambda>0$ on an interval $[0,L)$ is a random set of points (events) such that:

1. Independent increments: the numbers of events in disjoint intervals are independent.
2. Poisson counts: the number of events in an interval of length $\ell$ follows a Poisson law,
$$
P(N=k) = e^{-\lambda \ell}\,\frac{(\lambda \ell)^k}{k!}
$$
3. No simultaneous events: events occur one at a time.


Using that given $N=k,$ the positions are i.i.d. uniform, with density $1/\ell$ each, we can deduce the probability of ocurrence of sequence $(s_1 , \dots , s_k):$

$$
p(s_1,\dots,s_k) = \underbrace{e^{-\lambda \ell}\frac{(\lambda \ell)^k}{k!}}_{\text{count proba}} \cdot \underbrace{\ell^{-k}}_{\text{positions proba}} = \frac{1}{k!}\,e^{-\lambda \ell}\,\lambda^k.
$$

##### Poisson process, non-uniform rate lambda(s)
Here, $\lambda(\cdot)$ is not constant over $[1, L).$ Hence, the mean value and count probability are respectively
$$
\Lambda = \int_1^L \lambda(s)\,ds, \qquad P(N=k) = e^{-\Lambda}\,\frac{\Lambda^k}{k!}.
$$

We just replace $\ell L$ by $\Lambda.$ The same way as before we have th probability of ocurrence. Given $N=k$ are i.i.d. with density $\lambda(s)/\Lambda,$

$$
p(s_1,\dots,s_k) = e^{-\Lambda}\frac{\Lambda^k}{k!}\dot \quad \prod_{i=1}^k \frac{\lambda(s_i)}{\Lambda} = \frac{1}{k!}\,e^{-\Lambda}\prod_{i=1}^k \lambda(s_i)
$$

The $\Lambda^k$ cancels, and $\lambda \to \lambda(s_i)$ because each point sits at a specific location.

##### Cox process with marks: equations (8) and (9)

**Setup.** Each event is a pair $(\tilde s_i, m_i)$: a locus $\tilde s_i \in [1,L)$ and a label (mark) $m_i \in M$, where $M$ is a discrete set. In the paper, $m$ is the allele pattern $A \in \{0,1\}^S \setminus \{(0,\dots,0)\}$ observed in the $S$ samples.
$$
y = \big((\tilde s_1, m_1), \dots, (\tilde s_k, m_k)\big), \qquad |y| = k
$$
**Rate per mark.** Given the hidden state $X_s = x_s$, each mark $m$ has its own rate:
$$
r(s, m \mid x_s)
$$
**Eq. (9), total rate.** This is the intensity of "an event of any type":
$$
r(x_s) \coloneqq \sum_{m \in M} r(s, m \mid x_s)
$$
For mutations:
$$
r(s, A \mid x_s) = P(A \mid x_s, \mu(s)), \qquad r(x_s) = \sum_{A \neq (0,\dots,0)} P(A \mid x_s, \mu(s)) = \mu(s)\,B(x_s)
$$
**Eq. (8), density of $y$ given the path $x$.**
$$
r(y \mid x)
= \frac{1}{|y|!}\,
\underbrace{\exp\left\{-\int_1^L r(x_s)\,ds\right\}}_{\text{no event of any type elsewhere}}\;
\underbrace{\prod_{i=1}^{|y|} r(\tilde s_i, m_i \mid x_{\tilde s_i})}_{\text{event of type } m_i \text{ at } \tilde s_i}
$$
Difference with the classic Poisson process

|             | Classic Poisson                | Marked (paper)                                                                        |
| ----------- | ------------------------------ | ------------------------------------------------------------------------------------- |
| Event       | position $s_i$ only            | position and label $(\tilde s_i, m_i)$                                                |
| Exponential | $\exp\{-\int \lambda(s)\,ds\}$ | $\exp\{-\int r(x_s)\,ds\}$, **total** rate over all $m$ (eq. 9)                       |
| Product     | $\prod_i \lambda(s_i)$         | $\prod_i r(\tilde s_i, m_i \mid x_{\tilde s_i})$, rate of the **observed** label only |

- **Exponential:** it uses the sum over all labels, because "no event" means no event of any type, including labels that are never observed.
- **Product:** it uses only the rate of the observed label $m_i$, because an event with a specific label $m_i$ happened there.
- **Reduction:** with a single label, $|M|=1$, the formulas reduce to the classic Poisson case.


### Structure of pi_x(x)

$$
\pi_x(x) =
\underbrace{\exp\left\{-\int_1^L \rho(s)\,B(x_s)\,ds\right\}}_{\text{Block 1: no other recombination}}
\prod_{j=1}^{|x|}
\Big[
\underbrace{\rho(s_j)}_{\text{2a}}\;
\underbrace{\exp\left\{-\int_{\nu_j}^{\tau_j} b_u(x_{s_j})\,C(u)\,du\right\}}_{\text{2b}}\;
\underbrace{C(\tau_j)}_{\text{2c}}
\Big]
\underbrace{(ds)^{|x|}(du)^{2|x|}}_{\text{Block 3: measure}}
$$

**Principle.** A Markov jump process is described by "survive, then jump". The density of a path is the product of the survival probabilities and the jump rates:

$$
q\,e^{-qt} = \underbrace{e^{-qt}}_{\text{survive}}\cdot\underbrace{q}_{\text{jump}}
$$

#### What x and x_s are (Appendix)

- **$x$ is more than a sequence of trees.** It also records the number of recombinations $|x|$, their loci $s_j$, and their recombination and coalescence times $\nu_j$ and $\tau_j$. These are exactly the coordinates in Block 3. The implementation keeps them to compute the sufficient statistics for inferring the coalescence and recombination rates.
- **Some recombinations do not change the tree.** $|x|$ counts them anyway. A "jump" of the process is therefore not always a visible change of local tree.
- **$x_s$ includes non-local branches.** The state is the local genealogy plus the non-local branches used by SCRM. $b_u(x_s)$ and $B(x_s)$ are computed on this full object.
- **Exact versus pruned.** The formula is exact for the CwR process if all non-local branches are kept. SCRM prunes some of them, and the formula is then applied to the pruned $x$, so it describes the approximate process actually simulated.
- **Infinite root branch.** At a recombination point $s_j$, $x_{s_j}$ is the genealogy just to the **left** of $s_j$. It includes an infinite branch above the root, so $b_u(x_{s_j}) = 1$ for $u > \text{root}(x_{s_j})$.
- **$B$ stops at the root.** $B(x_s)=\int_0^{\text{root}(x_s)} b_u(x_s)\,du$ is finite and does not include the infinite branch.

**Block 1: no recombination elsewhere (survival along the genome)**

$$
\exp\left\{-\int_1^L \rho(s)\,B(x_s)\,ds\right\}
$$

- $\rho(s)B(x_s)$ is the exit rate of the state $x_s$. A longer tree has more branch length that can be hit, so it changes more often.
- $x_s$ is piecewise constant, so the integral is a sum over segments: $\sum_{\text{states}} \rho\,B(\text{state})\times\text{segment length}$.
- $B$ is the total length of the finite branches, including the non-local branches kept in the state. The infinite root branch is excluded.

**Block 2: one factor per recombination $j=1,\dots,|x|$**

| Factor | Meaning | Type |
|---|---|---|
| $\rho(s_j)$ | Recombination at locus $s_j$, at time $\nu_j$ on the tree | jump rate |
| $\exp\{-\int_{\nu_j}^{\tau_j} b_u(x_{s_j})\,C(u)\,du\}$ | The detached lineage joins no branch between $\nu_j$ and $\tau_j$ | survival |
| $C(\tau_j)$ | It joins a given branch exactly at $\tau_j$ | jump rate |

- **2a.** My reading is that $\nu_j$ is uniform on the total branch length, with density $1/B$. This cancels the factor $B$ of the exit rate, so only $\rho(s_j)$ remains.
- **2b.** At evolutionary time $u$ there are $b_u(x_{s_j})$ branches to join, each at rate $C(u)=1/2N_e(u)$. Here $x_{s_j}$ is the genealogy **just to the left** of $s_j$.
- **Above the root.** For $u$ above the root, $b_u=1$ because of the infinite branch. The detached lineage can therefore still coalesce at $\tau_j >\text{root}(x_{s_j})$, at rate $C(u)$. In that case the lineage joins the branch above the root, and the root of the tree moves up.
- **2c.** There is no factor $b_{\tau_j}$. I read this as the choice of branch being discrete and part of the state. **The Appendix does not address this point**, so it remains an interpretation.
- **2b and 2c together** form the waiting-time density of the coalescence: survive until $\tau_j$, then coalesce.
- **No visible change.** Some of these events leave the local tree unchanged, for example a recombination on a non-local branch. They are still counted in $|x|$ and still contribute their factor.

**Block 3: reference measure**

$$
(ds)^{|x|}(du)^{2|x|}
$$

- $\pi_x$ is a **density**. Each recombination has three continuous coordinates $(s_j,\nu_j,\tau_j)$, which are encoded in $x$. This gives $|x|$ factors $ds$ and $2|x|$ factors $du$.
- The dimension depends on $|x|$, so the path space is a union of spaces of different dimensions.


#### Joint model

$$
\pi(x,y) = \pi_x(x)\; r(y\mid x), \qquad \pi(x\mid y)\propto \pi_x(x)\; r(y\mid x)
$$


## The smoothing problem

For a hidden state $X_s,$ the $n_p$​ particles $X_s^{(1)},…,X_s^{(n_p)}$​ are candidate realizations used to approximate its distribution. Here, we are interested in a ==smoothing problem== because we want to infer trees across the genome, not only the tree at the current position: 
$$p(X_{0:s} | Y_{0:s}).$$
Smoothing estimates $p(X_u | Y_{0:s})$ for $u < s$ at (biological) time $s.$ The particles of the earlier tree $X_y$ are updated using observations collected **after** that position. For example, a mutation observed at position 200 can help us infer the tree at position 100, because the two positions may share the same tree—or closely related genealogies.

**Some comparison with the robot case:**

| Robot tracking                                                                                             | Genomic inference                                                             |
| ---------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------- |
| Index $t$: clock time                                                                                      | Index $s$: position along the DNA                                             |
| Hidden state $X_t$​: robot position                                                                        | Hidden state $X_s$: local genealogical tree                                   |
| Observation $Y_t$: sensor reading                                                                          | Observation $Y_s$: genetic data at that position                              |
| Motion model                                                                                               | Model of how recombination changes the genealogy                              |
| Smoothing at time $t$: recover the whole trajectory of the robot $X_{0:t}$ observing the sensors $Y_{0:t}$ | Smoothing at time $s$: recover all the tree up until the genome of index $s$. |

## Filters: course & qualitative explanation
### Global algorithm, FK and Filters
Typical algorithm: 
$$
\begin{array}{rl}
\hline
& \textbf{Algorithm 1:} \text{Generic PF algorithm} \\
& \text{Operations involving index } n \text{ must be performed} \\
& \text{for } n=1,\ldots,N. \\
\hline
1: & X_0^n\sim \mathbb{M}_0(dx_0) \\
2: & w_0^n\gets G_0(X_0^n) \\
3: & W_0^n\gets w_0^n\big/\sum_{m=1}^{N}w_0^m \\
4: & \textbf{for } t=1 \textbf{ to } T \textbf{ do} \\
5: & \quad A_t^{1:N}\sim\operatorname{resample}(W_{t-1}^{1:N}) \\
6: & \quad X_t^n\sim M_t(X_{t-1}^{A_t^n},dx_t) \\
7: & \quad w_t^n\gets G_t(X_{t-1}^{A_t^n},X_t^n) \\
8: & \quad W_t^n\gets w_t^n\big/\sum_{m=1}^{N}w_t^m \\
9: & \textbf{end for} \\
\hline
\end{array}
$$

The algorithm depends on four type of quantities: $\mathbb{M}_0, M_t, G_t, G_0.$ $\mathbb{M}_0, M_t$ are chosen by the user, while $G_t, G_0$ are determined by the Feynman-Kac model (cf some detail below)
FK Bootstrap model:
$$
\begin{align*}
  \mathbb{M}_0 &= \mathbb{P}_0, \quad M_t(x_{t-1}, dx_t) = P_t(x_{t-1}, dx_t), \\
  G_t(x_{t-1}, x_t) &= f_t(y_t | x_t), \quad G_0(x_0) = f_0(y_0 | x_0)
\end{align*}
$$
FK guided model:
$$
\begin{align*}
  \mathbb{M}_0(dx_0)G_0(x_0) &= \mathbb{P}_0(dx_0)f_0(y_0 | x_0), \\
  M_t(x_{t-1}, dx_t)G_t(x_{t-1}, x_t) &= P_t(x_{t-1}, dx_t)f_t(y_t | x_t).
\end{align*}
$$
FK Auxiliary model:
$$
\begin{align*}
  \mathbb{M}_0(dx_0)G_0(x_0) &= \mathbb{P}_0(dx_0)f_0(y_0 | x_0)\eta_0(x_0), \\
  M_t(x_{t-1}, dx_t)G_t(x_{t-1}, x_t) &= P_t(x_{t-1}, dx_t)f_t(y_t | x_t)\frac{\eta_{t}(x_t)}{\eta_{t-1}(x_{t-1})}.
\end{align*}
$$
### Purpose of Filtering and why consider different approaches

#### Purpose of filtering
Intuitively, we aim at approximating the smoothing distribution
$$
\mathbb{P}(X_{0:t}\in dx_{0:t} \mid Y_{0:t}=y_{0:t}).
$$
**Target of a Feynman–Kac model.** Given the proposals and the potentials, the FK model defines
$$
\mathbb{M}_t(dx_{0:t}) = \mathbb{M}_0(dx_0)\prod_{s=1}^{t} M_s(x_{s-1},dx_s),
$$
$$
\mathbb{Q}_t(dx_{0:t}) = \frac{1}{L_t}\, G_0(x_0)\prod_{s=1}^{t} G_s(x_{s-1},x_s)\;\mathbb{M}_t(dx_{0:t}),
\qquad
L_t = \mathbb{E}_{\mathbb{M}_t}\left[ G_0(X_0)\prod_{s=1}^{t} G_s(X_{s-1},X_s) \right].
$$
Depending on the FK model:
- **Bootstrap and guided:** the target is the smoothing distribution
$$
\mathbb{Q}_t(dx_{0:t}) = \mathbb{P}(X_{0:t}\in dx_{0:t} \mid Y_{0:t}=y_{0:t}),
\qquad
L_t = p(y_{0:t}).
$$
- **Auxiliary:** the $\eta$ factors telescope, so the target is tilted by $\eta_t$
$$
\mathbb{Q}_t(dx_{0:t}) \propto \mathbb{P}(X_{0:t}\in dx_{0:t} \mid Y_{0:t}=y_{0:t})\;\eta_t(x_t),
\qquad
L_t = p(y_{0:t})\;\mathbb{E}\left[\eta_t(X_t) \mid Y_{0:t}=y_{0:t}\right].
$$

**What we know and what we don't**

| Quantity                               | Status                                                                                                                         |
| -------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------ |
| $y_{0:T}$                              | Observed                                                                                                                       |
| $\mathbb{P}_0$, $P_t$ (prior dynamics) | Given by the model. We must be able to **sample** from them (here, SCRM simulates trees), and sometimes evaluate their density |
| $f_t(y_t \mid x_t)$                    | Given by the model, can be **evaluated** pointwise                                                                             |
| $\mathbb{M}_0$, $M_t$                  | **Chosen by us**, must be easy to sample from                                                                                  |
| $G_0$, $G_t$                           | **Computed** from the above, using the FK equations                                                                            |
| $\mathbb{Q}_t$, $L_t$                  | **Unknown**. This is what the particles approximate: $\mathbb{Q}_t \approx \sum_n W_t^n \delta_{X_t^n}$                        |

So $\mathbb{M}_0$ and $M_t$ are not "information": they are tools we choose. The information is in $\mathbb{P}_0$, $P_t$, $f_t$ and $y$.

**How to get the potentials.** You aren't supposed to work out all four. The system is underdetermined on purpose, and the free choice is exactly what the guided filter lets you design.
1. **You choose the proposals** $\mathbb{M}_0$ and $M_t$. These are design choices.
2. **The potentials then follow** from the two equations:
$$
G_0(x_0) = f_0(y_0 \mid x_0)\,\frac{d\mathbb{P}_0}{d\mathbb{M}_0}(x_0),
\qquad
G_t(x_{t-1},x_t) = f_t(y_t \mid x_t)\,\frac{dP_t(x_{t-1},\cdot)}{dM_t(x_{t-1},\cdot)}(x_t).
$$
With densities, these become
$$
G_0 = f_0\,\frac{p_0}{m_0},
\qquad
G_t = f_t\,\frac{p_t(x_t \mid x_{t-1})}{m_t(x_t \mid x_{t-1})}.
$$
The two equations only make sure that
$$
\mathbb{M}_t(dx_{0:t})\, G_0(x_0)\prod_{s=1}^{t} G_s(x_{s-1},x_s) = \mathbb{P}_t(dx_{0:t})\prod_{s=0}^{t} f_s(y_s \mid x_s).
$$

#### Why consider different approaches
What we see above means that every valid choice targets **the same** $\mathbb{Q}_t$ and the same $L_t = p(y_{0:t})$. ==With an infinite number of particles, all the filters retrieve the distribution that we aant. But for a finite number of particles $N$ the variance of the estimates is different depending on the filter.==

**Requirements on the choice of $M_t$**

- **Support:** $M_t(x_{t-1},\cdot)$ must give positive probability wherever $P_t(x_{t-1},dx_t)\,f_t(y_t \mid x_t)$ does. Otherwise the Radon–Nikodym derivative doesn't exist.
- **Practical:** you need to be able to **sample** from $M_t$ and **evaluate** $G_t$ pointwise.

**Some possible choices**

| Choice of $M_t$ | Resulting $G_t$ |
|---|---|
| $P_t$ | $f_t(y_t \mid x_t)$: the **bootstrap** filter, a special case of guided |
| $\propto P_t(x_{t-1},dx_t)\, f_t(y_t \mid x_t)$ (optimal) | $p(y_t \mid x_{t-1})$, which doesn't depend on $x_t$ |
| An approximation of the optimal one (e.g. from a Gaussian or linearised model) | $f_t \cdot p_t / m_t$ |

So the bootstrap filter is just one solution of the guided equations: the one where you pick $M_t = P_t$.

### Bootstrap vs Guided (qualitative)

#### Algorithms 
Algorithm for the bootstrap

$$
\begin{array}{rl}
\hline
& \textbf{Algorithm 10.4: Bootstrap filter} \\
\hline
& \text{Operations involving index } n \text{ must be performed} \\
& \textbf{for } n=1,\ldots,N \textbf{ do} \\
& \quad X_0^n\sim P_0(dx_0) \\
& \quad w_0^n\gets f_0(y_0\mid X_0^n) \\
& \quad W_0^n\gets w_0^n\big/\sum_{m=1}^N w_0^m \\
& \textbf{for } t=1 \textbf{ to } T \textbf{ do} \\
& \quad \textbf{if } \operatorname{ESS}(W_{t-1}^{1:N})<\operatorname{ESS}_{\min} \textbf{ then} \\
& \quad\quad A_t^{1:N}\sim\operatorname{resample}(W_{t-1}^{1:N}) \\
& \quad\quad \widetilde{w}_{t-1}^n\gets 1 \\
& \quad \textbf{else} \\
& \quad\quad A_t^n\gets n \\
& \quad\quad \widetilde{w}_{t-1}^n\gets w_{t-1}^n \\
& \quad \textbf{end if} \\
& \quad X_t^n\sim P_t(X_{t-1}^{A_t^n},dx_t) \\
& \quad w_t^n\gets \widetilde{w}_{t-1}^n f_t(y_t\mid X_t^n) \\
& \quad W_t^n\gets w_t^n\big/\sum_{m=1}^N w_t^m \\
& \textbf{end for} \\
\hline
\end{array}
$$

Algorithm for the guided
$$
\begin{array}{rl}
\hline
& \textbf{Algorithm 10.5:} \text{Guided particle filter (GPF)} \\
& \text{Operations involving index } n \text{ must be performed} \\
& \text{for } n=1,\ldots,N. \\
\hline
1: & X_0^n\sim M_0(dx_0) \\
2: & w_0^n\gets G_0(X_0^n)
\qquad \triangleright\ \text{where } G_0(x_0):=
\dfrac{P_0(dx_0)f_0(y_0\mid x_0)}{M_0(dx_0)} \\
3: & W_0^n\gets w_0^n\big/\sum_{m=1}^{N}w_0^m \\
4: & \textbf{for } t=1 \textbf{ to } T \textbf{ do} \\
5: & \quad \textbf{if } \operatorname{ESS}(W_{t-1}^{1:N})<\operatorname{ESS}_{\min}
\textbf{ then} \\
6: & \quad\quad A_{t-1}^{1:N}\gets
\operatorname{resample}(W_{t-1}^{1:N}) \\
7: & \quad\quad \widehat{w}_{t-1}^n\gets 1 \\
8: & \quad \textbf{else} \\
9: & \quad\quad A_{t-1}^n\gets n \\
10: & \quad\quad \widehat{w}_{t-1}^n\gets w_{t-1}^n \\
11: & \quad \textbf{end if} \\
12: & \quad X_t^n\sim M_t(X_{t-1}^{A_{t-1}^n},dx_t) \\
13: & \quad w_t^n\gets \widehat{w}_{t-1}^n
G_t(X_{t-1}^{A_{t-1}^n},X_t^n) \\
& \qquad\triangleright\ \text{where } G_t(x_{t-1},x_t):=
\dfrac{f_t(y_t\mid x_t)P_t(x_{t-1},dx_t)}
{M_t(x_{t-1},dx_t)} \\
14: & \quad W_t^n\gets w_t^n\big/\sum_{m=1}^{N}w_t^m \\
15: & \textbf{end for} \\
\hline
\end{array}
$$

#### Discussion
The two filters differ in **when the observation $y_t$ is used**:
- The **bootstrap** filter moves particles first and only uses $y_t$ afterwards, to score them.
- The **guided** filter uses $y_t$ while it moves them.

**Bootstrap: move blindly, then judge**

- **Move:** $X_t^n \sim P_t(X_{t-1}^{A_t^n}, dx_t)$. Particles follow the prior dynamics and ignore $y_t$.
- **Weight:** $G_t = f_t(y_t \mid X_t^n)$. Afterwards, each particle is scored by how well it explains $y_t$.

It's like shooting with your eyes closed and then checking which shots hit the target.

**When it fails:** when $f_t(y_t\mid \cdot)$ is much more **concentrated** than $P_t(x_{t-1},\cdot)$. That happens when the observation is very informative or the dynamics are very noisy. Then:
- most particles land where $f_t$ is nearly zero, so their weights are close to 0;
- a handful of particles carry almost all the weight, so the ESS collapses;
- after resampling, you end up with many copies of the same few particles, so the approximation of $\mathbb{Q}_t$ is poor.

The same failure happens when $y_t$ is an **outlier** with respect to the prior: almost no particle lands near it.

**Guided: aim using $y_t$, then correct**

- **Move:** $X_t^n \sim M_t(X_{t-1}^{A_t^n}, dx_t)$, where $M_t$ already takes $y_t$ into account. It aims at the region where $P_t f_t$ is large.
- **Weight:** $G_t = f_t \cdot \dfrac{dP_t}{dM_t}$. This corrects for the fact that particles were not drawn from $P_t$.

Because particles are already placed in the right region, the potentials $G_t$ are much **flatter** across particles. Flat weights mean a high ESS, less resampling, and more diversity among particles.

**The ideal case** is the optimal proposal $M_t(x_{t-1},dx_t) \propto P_t(x_{t-1},dx_t)\, f_t(y_t\mid x_t)$. Then $G_t(x_{t-1},x_t) = p(y_t \mid x_{t-1})$ no longer depends on the new $X_t$. The move step adds no weight variance at all.

**Why bootstrap could be interesting**

The bootstrap filter isn't simply worse. It has real advantages:
- **Simplicity:** you only need to **simulate** from $P_t$, not evaluate its density.
- **No design choice:** you don't have to build an $M_t$, and a poorly chosen $M_t$ can be *worse* than $P_t$, especially if its tails are lighter.
- **It works well when each $y_t$ is weakly informative** compared with the dynamics.

The last point applies to your paper. Each mutation carries little information about the tree, so the bootstrap-style approach is reasonable step by step. The real problem there is that the relevant information is spread **far ahead** along the genome. That's why the authors don't build a guided proposal: they add a lookahead, which corresponds to the auxiliary FK model in your notes.

### Auxiliary particle filter (APF)

The auxiliary particle filter is a variant of the guided filter that **looks ahead before resampling**. It multiplies the potentials by a user-chosen function $\eta_t(x_t) \approx p(y_{t+1}\mid x_t)$, so particles are selected for how well they explain the past **and** how promising they are for the next observations. The target is unchanged in the end, because the $\eta$ factors telescope. Only the variance changes.

#### Resampling uses the past, auxiliary function the future

**What resampling uses.** In the bootstrap and guided filters, the resampling weights at time $t$ are

$$
W_t^n \propto G_t(X_{t-1}^{A_t^n}, X_t^n),
$$

which depend only on $y_{0:t}$. So resampling looks **backward**: it keeps the particles that explained the past well. It never sees $y_{t+1}$.

**The implicit bet.** Resampling assumes that "a particle that explained the past well will explain the future well". In a Markov model, this is only partly true. Given the current state, the future does not depend on the past:

$$
p(y_{t+1:T} \mid x_{0:t}, y_{0:t}) = p(y_{t+1:T} \mid x_t).
$$

So a particle's future success is predicted by $p(y_{t+1:T}\mid x_t)$, a function of its **current state** $x_t$. Its past score does not measure this.

**Two kinds of waste.** Because resampling ignores the future, it makes two kinds of mistakes:

- **Good past, bad future.** The particle is duplicated at time $t$. At $t+1$, all its copies get tiny weights. Those slots in the $N$ particles were wasted.
- **Mediocre past, good future.** The particle is killed at time $t$, before $y_{t+1}$ can show that it was promising. Resampling is irreversible, so this region of the state space is lost for good.

**What $\eta_t$ changes.** In the auxiliary FK model, the weight becomes

$$
w_t^n = G_t(X_{t-1}^{A_t^n}, X_t^n)\,\frac{\eta_t(X_t^n)}{\eta_{t-1}(X_{t-1}^{A_t^n})}.
$$

The resampling decision at $t+1$ therefore uses

$$
\text{resampling weight} \;\propto\; \underbrace{\text{fit to } y_{0:t}}_{\text{bootstrap/guided}} \;\times\; \underbrace{\eta_t(x_t) \approx p(y_{t+1}\mid x_t)}_{\text{prediction of the future}}.
$$

Information about $y_{t+1}$ is moved to **before** the irreversible selection step.

**Why the variance drops.** Take the bootstrap case. The next weight of a particle is $f_{t+1}(y_{t+1}\mid X_{t+1})$, with $X_{t+1} \sim P_{t+1}(x_t, \cdot)$. By the law of total variance, its variability has two sources:

$$
\operatorname{Var}\big(f_{t+1}\big)
= \underbrace{\operatorname{Var}\Big(\mathbb{E}\big[f_{t+1} \mid x_t\big]\Big)}_{\text{between ancestors}}
+ \underbrace{\mathbb{E}\Big[\operatorname{Var}\big(f_{t+1} \mid x_t\big)\Big]}_{\text{randomness of the move}},
\qquad
\mathbb{E}\big[f_{t+1} \mid x_t\big] = p(y_{t+1}\mid x_t).
$$

- The **between-ancestors** part comes from some ancestors being much better placed than others for $y_{t+1}$.
- With $\eta_t(x_t) = p(y_{t+1}\mid x_t)$, this part is already used when choosing the ancestors. At $t+1$, the potential is divided by $\eta_t$, so it is removed from the next weights:

$$
\tilde G_{t+1} = G_{t+1}\,\frac{\eta_{t+1}(x_{t+1})}{\eta_t(x_t)}.
$$

- Only the **randomness of the move** remains. The weights are flatter, the ESS stays higher, and fewer particles are wasted. Since resampling is triggered less often, path degeneracy is also reduced.

**Summary.**

| | Bootstrap / guided | Auxiliary |
|---|---|---|
| Resampling at $t$ uses | $y_{0:t}$ | $y_{0:t}$ and a prediction of $y_{t+1}$ (or more) via $\eta_t$ |
| Selection criterion | Past fit | Past fit $\times$ future promise |
| Source of next-step weight variance | Between ancestors + move | Mostly the move |
| Target at time $t$ | $p(x_{0:t}\mid y_{0:t})$ | $\propto p(x_{0:t}\mid y_{0:t})\,\eta_t(x_t)$, corrected by $1/\eta_t$ |

**In the paper.** A single mutation says little about the tree, and the evidence against a wrong tree often appears only far ahead along the genome. Without lookahead, wrong trees are duplicated at a waypoint and penalised only later, after diversity has been lost. The lookahead likelihood $\tilde p(\text{future } y \mid x_{s_j})$ plays the role of $\eta$ at each waypoint. Particles that fit upcoming mutations are favoured **before** resampling.

#### The ideal auxiliary function, and idea of flat weights

**Why $p(y_{t+1:T}\mid x_t)$ is optimal.** Take

$$
\eta_t(x_t) = p(y_{t+1:T}\mid x_t).
$$

The auxiliary target then becomes the full smoothing distribution:

$$
\mathbb{Q}_t(dx_{0:t}) \propto p(x_{0:t}\mid y_{0:t})\,p(y_{t+1:T}\mid x_t) = p(x_{0:t}\mid y_{0:T}).
$$

At every step, the particles already account for **all** the data, past and future. No later observation can reveal a particle as bad, so resampling never selects the wrong particles.

**Why it flattens the weights.** This $\eta$ satisfies a backward recursion:

$$
\eta_{t-1}(x_{t-1}) = \int P_t(x_{t-1},dx_t)\,f_t(y_t\mid x_t)\,\eta_t(x_t).
$$

So the auxiliary potential has mean 1 for **every** ancestor:

$$
\mathbb{E}\left[ f_t(y_t\mid X_t)\,\frac{\eta_t(X_t)}{\eta_{t-1}(x_{t-1})} \,\middle|\, x_{t-1} \right] = 1.
$$

- The **between-ancestors** variance disappears completely. Only the randomness of the move remains.
- If you also use the matching proposal $M_t(x_{t-1},dx_t) = p(x_t\mid x_{t-1}, y_{t:T})\,dx_t$, then $G_t \equiv 1$. All weights are equal, the ESS stays at $N$, and no resampling is ever needed.
- Intuition: a weight measures **surprise**. Here, $\eta_{t-1}$ already predicted $y_t$ exactly, so no particle is surprised.

**Why it can't be computed.** $p(y_{t+1:T}\mid x_t)$ integrates over **all future paths** $x_{t+1:T}$:

$$
p(y_{t+1:T}\mid x_t) = \int \prod_{s=t+1}^{T} f_s(y_s\mid x_s)\,P_s(x_{s-1},dx_s).
$$

This is as hard as the original problem (it's the backward pass of a smoother). In the paper, it would mean summing over every possible sequence of trees and recombinations along the rest of the genome, which is intractable.

**Practical approximations.** Any positive $\eta_t$ keeps the algorithm correct. A good one only lowers the variance. Two common simplifications, often combined:

- **Short window:** look only at the next few observations, $\eta_t(x_t) \approx p(y_{t+1:t+h}\mid x_t)$.
- **Simplified model:** compute that window likelihood under a cheaper model, e.g. ignore recombination so the current tree $x_t$ is assumed to persist.

The paper's **lookahead likelihood** $\tilde p(\text{future } y \mid x_{s_j})$ follows this idea. It uses a window of upcoming mutations and a simplified likelihood (see the Appendix for its exact form), evaluated at each waypoint.

#### THe algorithm

$$
\begin{array}{rl}
\hline
& \textbf{Algorithm 10.6:} \text{Auxiliary particle filter (APF)} \\
& \text{Operations involving index } n \text{ must be performed} \\
& \text{for } n=1,\ldots,N. \\
\hline
1: & X_0^n\sim M_0(dx_0) \\
2: & w_0^n\gets G_0(X_0^n)
\qquad \triangleright\ \text{where } G_0(x_0):=
\dfrac{P_0(dx_0)f_0(y_0\mid x_0)}{M_0(dx_0)} \\
3: & W_0^n\gets w_0^n\big/\sum_{m=1}^{N}w_0^m \\
4: & \widetilde{w}_0^n\gets w_0^n\eta_0(X_0^n) \\
5: & \widetilde{W}_0^n\gets \widetilde{w}_0^n\big/\sum_{m=1}^{N}\widetilde{w}_0^m \\
6: & \textbf{for } t=1 \textbf{ to } T \textbf{ do} \\
7: & \quad \textbf{if } \operatorname{ESS}(W_{t-1}^{1:N})<\operatorname{ESS}_{\min}
\textbf{ then} \\
8: & \quad\quad A_{t-1}^{1:N}\gets
\operatorname{resample}(\widetilde{W}_{t-1}^{1:N}) \\
9: & \quad\quad \widehat{w}_{t-1}^n\gets
W_{t-1}^{A_{t-1}^n}\big/\widetilde{W}_{t-1}^{A_{t-1}^n} \\
10: & \quad \textbf{else} \\
11: & \quad\quad A_{t-1}^n\gets n \\
12: & \quad\quad \widehat{w}_{t-1}^n\gets w_{t-1}^n \\
13: & \quad \textbf{end if} \\
14: & \quad X_t^n\sim M_t(X_{t-1}^{A_{t-1}^n},dx_t) \\
15: & \quad w_t^n\gets \widehat{w}_{t-1}^n
G_t(X_{t-1}^{A_{t-1}^n},X_t^n) \\
& \qquad\triangleright\ \text{where } G_t(x_{t-1},x_t):=
\dfrac{f_t(y_t\mid x_t)P_t(x_{t-1},dx_t)}
{M_t(x_{t-1},dx_t)} \\
16: & \quad W_t^n\gets w_t^n\big/\sum_{m=1}^{N}w_t^m \\
17: & \quad \widetilde{w}_t^n\gets w_t^n\eta_t(X_t^n) \\
18: & \quad \widetilde{W}_t^n\gets
\widetilde{w}_t^n\big/\sum_{m=1}^{N}\widetilde{w}_t^m \\
19: & \textbf{end for} \\
\hline
\end{array}
$$



## "Methods" section of the paper
### Particle filter (algo 1)
Here is the particle filter algorithm used in the paper. It is simply a guided filter: 

$$
\begin{array}{rl}
\hline
& \textbf{Algorithm 1: Particle filter} \\
\hline
& \textbf{Input: } y_{1:L} \\
& \textbf{Output: } \text{Particles } \{(x_{1:L}^{(i)},w_L^{(i)})\}_{i=1}^N \text{ approximating } p(x_{1:L}\mid y_{1:L}) \\
\hline
1: & w_0^{(i)}\gets 1/N,\ x_0^{(i)}\gets \empty \quad (i=1,\ldots,N) \\
2: & \textbf{for } s=0 \textbf{ to } L-1 \textbf{ do} \\
3: & \quad \textit{Loop invariant: } \{(x_{1:s}^{(i)},w_s^{(i)})\}_{i=1}^N \sim p(x_{1:s}\mid y_{1:s}) \\
4: & \quad \textbf{if } \operatorname{ESS}<N/2 \textbf{ then} \\
5: & \quad\quad \text{Resample, with replacement, } \{x_{1:s}^{(i)}\} \text{ proportional to } \{w_s^{(i)}\} \\
6: & \quad\quad w_s^{(i)}\gets N^{-1} \quad (i=1,\ldots,N) \\
7: & \quad \textbf{end if} \\
8: & \quad \textbf{for } i=1 \textbf{ to } N \textbf{ do} \\
9: & \quad\quad \text{Sample } x_{s+1}^{(i)}\sim q(x_{s+1}\mid x_s^{(i)}) \\
10: & \quad\quad w_{s+1}^{(i)}\gets w_s^{(i)}
\dfrac{p(x_{s+1}^{(i)}\mid x_s^{(i)})}{q(x_{s+1}^{(i)}\mid x_s^{(i)})}
g(y_{s+1}\mid x_{s+1}^{(i)}) \\
11: & \quad \textbf{end for} \\
12: & \textbf{end for} \\
\hline
\end{array}
$$

Algorithm 1 is the **generic guided PF of the course** written in "Typical algorithm, FK, and Filters"** of this document. It uses **adaptive resampling**. When the proposal equals the prior transition ($q = p$), the potential reduces to the likelihood and you get exactly the **bootstrap filter**. This case is given in **equation 6**. 

**Index shift.**
The paper's loci start at $s=1$ and the first particles come from $x_0 = \varnothing$. The course's time starts at $t=0$:
$$
\text{course } X_t \;\longleftrightarrow\; \text{paper } x_{t+1}, \qquad \text{course } y_t \;\longleftrightarrow\; \text{paper } y_{t+1}, \qquad T = L-1.
$$


**The FK model behind Algorithm 1**

The state-space model is:

| Name        | Course              | Paper equivalent           |
| ----------- | ------------------- | -------------------------- |
| Prior       | $P_0(dx_0)$         | $p(x_0)\,dx_0$             |
| transitions | $P_t(x_{t-1},dx_t)$ | $p(x_t\mid x_{t-1})\,dx_t$ |
| likelihood  | $f_t(y_t\mid x_t)$  | $g(y_t\mid x_t)$           |


Algorithm 1 moves particles with $q$, so the FK components are:

| FK component         | Algorithm 1 (general $q$)                                        | Bootstrap case ($q=p$)     |
| -------------------- | ---------------------------------------------------------------- | -------------------------- |
| $\mathbb{M}_0(dx_0)$ | $q(x_0)\,dx_0$ (the paper's $q(x_1\mid\varnothing)$)             | $p(x_0)\,dx_0$             |
| $M_t(x_{t-1},dx_t)$  | $q(x_t\mid x_{t-1})\,dx_t$                                       | $p(x_t\mid x_{t-1})\,dx_t$ |
| $G_0(x_0)$           | $\dfrac{p(x_0)}{q(x_0)}\,g(y_0\mid x_0)$                         | $g(y_0\mid x_0)$           |
| $G_t(x_{t-1},x_t)$   | $\dfrac{p(x_t\mid x_{t-1})}{q(x_t\mid x_{t-1})}\,g(y_t\mid x_t)$ | $g(y_t\mid x_t)$           |

This is the **guided FK** definition from the course, because
$$
M_t(x_{t-1},dx_t)\,G_t(x_{t-1},x_t) = P_t(x_{t-1},dx_t)\,f_t(y_t\mid x_t).
$$
In measure terms, $$G_t = f_t \cdot \dfrac{dP_t(x_{t-1},\cdot)}{dM_t(x_{t-1},\cdot)}.$$The ratio $p/q$ is a Radon–Nikodym derivative. Algorithm 2 makes this explicit. Since $\mathbb{M}_t \prod G_s = \mathbb{P}_t \prod f_s$, the guided model has the same $\mathbb{Q}_t$ and $L_t$ as the bootstrap model:
$$
\mathbb{Q}_t(dx_{0:t}) = \mathbb{P}(X_{0:t}\in dx_{0:t}\mid Y_{0:t}=y_{0:t}), \qquad L_t = p(y_{0:t}).
$$
That is the paper's loop invariant: the particles approximate $p(x_{1:s}\mid y_{1:s})$.

**Algorithm 1 rewritten as the course's generic PF**
The only structural change from the course is **adaptive resampling**. When the filter doesn't resample, each particle keeps its own ancestor ($A_t^n = n$) and **carries its weight forward**. If you resample at every step, $\hat w = 1$ always and you recover the course's algorithm exactly, with $w_t^n = G_t$.

**Marginal likelihood ( just a remark, cf part at the end of the doc)**
The paper remarks that we can estimate de marginal likelihood $p(y_{0:T})$ by the reset value of the weights from $1/N$ to $\frac1N\sum_i w_s^{(i)}$ and estimates $p(y_{0:T})$ by $\sum_i w_L^{(i)}$. It is **not used in the algorithm** as the authors don't need the marginal likelihood. It doesn't change the output of the algorithm as the particles have all the same weight after reset anyway. it's just the scale of p(y) that is lost. Some details are given in the Marginal likelihood part of the markdown file. 
 
**Link to Algorithm 2 (Markov jump processes)**
Algorithm 2 is the same FK filter, but one "time step" is now one interval between waypoints, $[s_j, s_{j+1})$:
- $X_j$ is the **whole path segment** $x_{s_j:s_{j+1}}$;
- $M_j = \xi,$ the proposal process on that segment;
- $G_j = \dfrac{d\pi}{d\xi}(\text{segment}) \times \dfrac{d\pi(y\mid x)}{d\lambda}(\text{segment})$.

There are no densities with respect to a fixed reference measure on a path space, so the paper uses Radon–Nikodym derivatives instead of $p/q$ and $g$. Formally, it's the same guided FK construction.
### CMJP (algo 2)
$$
\begin{array}{rl}
\hline
& \textbf{Algorithm 2: Particle filter for Markov jump processes} \\
\hline
& \textbf{Require: } y_{1:L}\in\mathcal{Y};\ \text{waypoints } 1=s_0<s_1<\cdots<s_K=L \\
& \textbf{Ensure: } \text{particles } \{(x_{1:L}^{(i)},w_L^{(i)})\}_{i=1}^N \text{ approximating } \pi(X\mid Y=y_{1:L}) \\
\hline
1: & w_{s_0}^{(i)}\gets N^{-1},\ x_{1:1}^{(i)}\gets\varnothing \quad (i=1,\ldots,N) \\
2: & \textbf{for } j=0 \textbf{ to } K-1 \textbf{ do} \\
3: & \quad \textit{Loop invariant: } \{(x_{1:s_j}^{(i)},w_{s_j}^{(i)})\}_{i=1}^N \approx \pi(X_{1:s_j}\mid Y_{1:s_j}=y_{1:s_j}) \\
4: & \quad \textbf{if } \operatorname{ESS}(\{w_{s_j}^{(i)}\})<N/2 \textbf{ then} \\
5: & \quad\quad \text{Resample } \{x_{1:s_j}^{(i)}\} \text{ with probabilities} \propto \{w_{s_j}^{(i)}\} \\
6: & \quad\quad w_{s_j}^{(i)}\gets N^{-1} \quad (i=1,\ldots,N) \\
7: & \quad \textbf{end if} \\
8: & \quad \textbf{for } i=1 \textbf{ to } N \textbf{ do} \\
9: & \quad\quad \text{Sample } x_{s_j:s_{j+1}}^{(i)}\sim\xi_{s_j:s_{j+1}}\bigl(X_{s_j:s_{j+1}}\mid X_{s_j}=x_{s_j}^{(i)}\bigr) \\
10: & \quad\quad w_{s_{j+1}}^{(i)}\gets w_{s_j}^{(i)}
\dfrac{d\pi_{s_j:s_{j+1}}\bigl(X_{s_j:s_{j+1}}\mid X_{s_j}=x_{s_j}^{(i)}\bigr)} 
{d\xi_{s_j:s_{j+1}}\bigl(X_{s_j:s_{j+1}}\mid X_{s_j}=x_{s_j}^{(i)}\bigr)}
\dfrac{d\pi_{s_j:s_{j+1}}\bigl(Y_{s_j:s_{j+1}}\mid X_{s_j:s_{j+1}}=x_{s_j:s_{j+1}}^{(i)}\bigr)}
{d\lambda_{s_j:s_{j+1}}\bigl(y_{s_j:s_{j+1}}\bigr)} \\
11: & \quad \textbf{end for} \\
12: & \textbf{end for} \\
\hline
\end{array}
$$

**Algorithm 1 vs. Algorithm 2: recap**

Key differences
1. **Time:** Algorithm 1 moves one locus at a time. Algorithm 2 moves one **interval between waypoints** at a time, and you choose the waypoints.
2. **State per step:** Algorithm 1 samples one tree. Algorithm 2 samples a **path segment**, which can contain any number of jumps (recombinations).
3. **Observations per step:** Algorithm 1 has exactly one observation per step. Algorithm 2 has **0, 1 or several** mutations per interval, and an interval with no mutations still changes the weights.
4. **Weights:** the densities $p/q$ and $g$ become **Radon–Nikodym derivatives** $d\pi/d\xi$ and $d\pi/d\lambda$, because there's no fixed Lebesgue measure on path spaces.
5. **Resampling:** Algorithm 1 can resample at any locus. Algorithm 2 can only resample **at waypoints**.

The structure doesn't change: both are the course's generic PF on a guided FK model, with adaptive resampling. Both reduce to the bootstrap filter when the proposal equals the prior.

Correspondence table
Indices: course time $t$ corresponds to $s+1$ in Algorithm 1 and to interval $j$ in Algorithm 2.

| Course notation | Algorithm 1 equivalent | Algorithm 2 equivalent |
|---|---|---|
| Time $t = 0,\dots,T$ | Locus $s+1$, with $s=0,\dots,L-1$ | Interval $[s_j,s_{j+1})$, with $j=0,\dots,K-1$ |
| State $X_t$ | One tree $x_{s+1}$ | Path segment $x_{s_j:s_{j+1}}$ |
| Observation $y_t$ | $y_{s+1}$ (exactly one) | $y_{s_j:s_{j+1}}$ (0, 1 or several events) |
| Initial law $\mathbb{P}_0$ | $p(x_1)$, i.e. $p(\cdot\mid x_0=\varnothing)$ | Unconditional $\pi$ on $[s_0,s_1)$ |
| Prior kernel $P_t(x_{t-1},dx_t)$ | $p(x_{s+1}\mid x_s)$ | $\pi_{s_j:s_{j+1}}(\cdot\mid X_{s_j}=x_{s_j})$ |
| Proposal $\mathbb{M}_0$, $M_t(x_{t-1},dx_t)$ | $q(x_{s+1}\mid x_s)$ | $\xi_{s_j:s_{j+1}}(\cdot\mid X_{s_j}=x_{s_j})$ |
| Likelihood $f_t(y_t\mid x_t)$ | $g(y_{s+1}\mid x_{s+1})$ | $\dfrac{d\pi}{d\lambda}(y_{s_j:s_{j+1}}\mid x_{s_j:s_{j+1}})$ (the Cox density, eq. 8, on the interval) |
| Change-of-measure factor $\dfrac{dP_t}{dM_t}$ | $\dfrac{p(x_{s+1}\mid x_s)}{q(x_{s+1}\mid x_s)}$ | $\dfrac{d\pi}{d\xi}(x_{s_j:s_{j+1}}\mid x_{s_j})$ |
| Potential $G_t(x_{t-1},x_t)$ | $\dfrac{p}{q}\,g$ | $\dfrac{d\pi}{d\xi}\cdot\dfrac{d\pi}{d\lambda}$ |
| Reference measures | Implicit | Observations: $\lambda=(ds)^{\lvert y\rvert}$. Paths: $(ds)^{\lvert x\rvert}(du)^{2\lvert x\rvert}$ |
| Resampling $A_t^n$ | Line 5, if ESS $<N/2$, at any locus | Line 5, if ESS $<N/2$, only at waypoints $s_j$ |
| Weights $w_t^n$ | $w_{s+1}^{(i)}$ (line 10) | $w_{s_{j+1}}^{(i)}$ (line 10) |
| Target $\mathbb{Q}_t(dx_{0:t})$ | $p(x_{1:s}\mid y_{1:s})$ | $\pi(X_{1:s_j}\mid Y_{1:s_j}=y_{1:s_j})$ |
| Normalising constant $L_t$ | $p(y_{1:s})$ (optional remark) | $\pi_\theta(y_{1:s_j})$, a density w.r.t. $\lambda$ (optional remark) |
| Bootstrap case ($M_t = P_t$) | $q=p$, so $G_t = g$ (eq. 6) | $\xi=\pi$, so $G_t = \dfrac{d\pi}{d\lambda}$ |
### Using Lookahead likelihood to improve the filter (empty)

$$
\begin{array}{rl}
\hline
& \textbf{Algorithm 3: Markov-jump particle filter with lookahead} \\
\hline
& \textbf{Require: } y_{1:L}\in\mathcal{Y};\ \text{waypoints } 1=s_0<s_1<\cdots<s_K=L \\
& \textbf{Ensure: } \text{particles } \{(x_{1:L}^{(i)},w_L^{(i)})\}_{i=1}^N \text{ approximating } \pi(X\mid Y_{1:L}=y_{1:L}) \\
\hline
1: & w_1^{(i)}\gets 1/N,\ v_1^{(i)}\gets 1/N,\ x_{1:1}^{(i)}\gets\varnothing \quad (i=1,\ldots,N) \\
2: & \textbf{for } j=0 \textbf{ to } K-1 \textbf{ do} \\
3: & \quad \textit{Loop invariant: } \{(x_{1:s_j}^{(i)},w_{s_j}^{(i)})\}_{i=1}^N \approx \pi^{1:s_j}(X_{1:s_j}\mid Y_{1:s_j}=y_{1:s_j}) \\
4: & \quad \textit{Loop invariant: } \{(x_{1:s_j}^{(i)},v_{s_j}^{(i)})\}_{i=1}^N \approx \pi^{1:s_j}(X_{1:s_j}\mid Y_{1:s_j}=y_{1:L}) \\
5: & \quad \textbf{if } \operatorname{ESS}(\{v_{s_j}^{(i)}\})<N/2 \textbf{ then} \\
6: & \quad\quad \text{Resample } \{x_{1:s_j}^{(i)}\} \text{ with probabilities} \propto \{v_{s_j}^{(i)}\} \\
7: & \quad\quad w_{s_j}^{(i)}\gets N^{-1}w_{s_j}^{(i)}/v_{s_j}^{(i)} \quad (i=1,\ldots,N) \\
8: & \quad\quad v_{s_j}^{(i)}\gets N^{-1} \quad (i=1,\ldots,N) \\
9: & \quad \textbf{end if} \\
10: & \quad \textbf{for } i=1 \textbf{ to } N \textbf{ do} \\
11: & \quad\quad \text{Sample } x_{s_j:s_{j+1}}^{(i)}\sim\xi_x\bigl(X_{s_j:s_{j+1}}\mid X_{s_j}=x_{s_j}^{(i)}\bigr) \\
12: & \quad\quad w_{s_{j+1}}^{(i)}\gets w_{s_j}^{(i)}
\dfrac{d\pi_x}{d\xi_x}\bigl(x_{s_j:s_{j+1}}^{(i)}\mid X_{s_j}=x_{s_j}^{(i)}\bigr)
\dfrac{d\pi}{d\lambda}\bigl(y_{s_j:s_{j+1}}\mid X_{s_j:s_{j+1}}=x_{s_j:s_{j+1}}^{(i)}\bigr) \\
12: & \quad\quad v_{s_{j+1}}^{(i)}\gets v_{s_j}^{(i)}
\dfrac{d\pi_x}{d\xi_x}\bigl(x_{s_j:s_{j+1}}^{(i)}\mid X_{s_j}=x_{s_j}^{(i)}\bigr)
\dfrac{d\tilde{\pi}^{s_{j+1}}}{d\tilde{\pi}^{s_j}}\bigl(y_{s_j:L}\mid X_{s_j:s_{j+1}}=x_{s_j:s_{j+1}}^{(i)}\bigr) \\
13: & \quad \textbf{end for} \\
14: & \textbf{end for} \\
\hline
\end{array}
$$


### Choice of waypoints (empty) 

### EM and Variationnal Bayes for MLE (empty)
## Other parts 
### Misc
- "Particle filters": Algo of smoothing for discrete process
- "Continuous time & space Markov process": Adaptation of the algo to continuous time. 
	- Use of the RN theorem
	- Choice of the waypoints is important. Not necessarily the one observed.
- "Lookahead likelihood": For less variance, consider a kind of Auxiliary Particle Filter. 
	- Uses future information: $\tilde{p}(y_{i+1}|x_i)$
	- Uses a simplified likelihood of the observations $y$ knowing $x.$ See Apendix for details
- Choosing waypoints 
	- strategy to avoid having the $ESS$ to be too low. 
- Figure 1: ?? 
- Parameters inference :
	- $\pi_x(x)$ is seen as a continuous Markov Jump process of parameter $\theta.$
	- $\theta$ can be written as a fraction of 2 $\mathbb{E}.$ This quantity can be approximated by an EM algorithm. 
	- An improvement (in which sense?) can be made with a Variation Bayes method, where $\theta_{VB}$ is sampled from a $\Gamma$ law. 

### Marginal likelihood (remark in paper, not used in algo)
#### The concept

**Vocabulary.** The *marginal likelihood* is also called the *evidence* or the *normalising constant*. It is the probability (density) of the observed data once the hidden states have been integrated out:

- **marginal**: we average over all possible hidden paths $x_{0:T}$ instead of fixing one;
- **likelihood**: we read it as a function of the parameters $\theta$, i.e. "how well does $\theta$ explain the data?".

**Formula.** For a state-space model with initial law $\mathbb{P}_0$, kernels $P_t$ and observation densities $f_t$:

$$
p_\theta(y_{0:T}) = \int_{\mathcal{X}^{T+1}} \prod_{t=0}^{T} f_t(y_t \mid x_t) \; \mathbb{P}_0(dx_0) \prod_{t=1}^{T} P_t(x_{t-1}, dx_t).
$$

It is the denominator in Bayes' formula:

$$
\mathbb{P}(X_{0:T} \in dx_{0:T} \mid Y_{0:T} = y_{0:T}) = \frac{1}{p_\theta(y_{0:T})} \prod_{t=0}^{T} f_t(y_t \mid x_t) \; \mathbb{P}_T(dx_{0:T}).
$$

#### Link with L_t in the course

In a Feynman–Kac model, $L_t$ is the constant that makes $\mathbb{Q}_t$ a probability measure:

$$
L_t = \mathbb{E}_{\mathbb{M}_t}\left[ G_0(X_0) \prod_{s=1}^{t} G_s(X_{s-1}, X_s) \right].
$$

- **Bootstrap FK** ($M_t = P_t$, $G_t = f_t$): $L_t$ is exactly the integral above, so $L_t = p_\theta(y_{0:t})$.
- **Guided FK**: since $M_t G_t = P_t f_t$, the integrand is the same, so again $L_t = p_\theta(y_{0:t})$.

The ratios are the one-step predictive densities:

$$
\ell_t = \frac{L_t}{L_{t-1}} = p_\theta(y_t \mid y_{0:t-1}), \qquad L_T = \prod_{t=0}^{T} \ell_t \quad (\ell_0 = L_0).
$$

**Particle estimate.** At each step, $\ell_t$ is approximated by the mean of the unnormalised weights:

$$
\ell_t^N = \frac{1}{N} \sum_{n=1}^{N} w_t^n, \qquad L_T^N = \prod_{t=0}^{T} \ell_t^N.
$$

#### What the paper does

**The quantity.** The paper writes it $P(Y = y)$, or $\pi_\theta(y_{1:L})$ in the Markov jump process section. Because mutation loci are continuous, it is a *density* with respect to $\lambda(dy) = (ds)^{|y|}$.

**The approximation.** When particles are resampled, the weights are reset to the mean weight instead of $N^{-1}$:

$$
w_s^{(i)} \leftarrow \frac{1}{N} \sum_{j=1}^{N} w_s^{(j)} \quad \text{instead of} \quad w_s^{(i)} \leftarrow \frac{1}{N}.
$$

Then the marginal likelihood is estimated by the total final weight:

$$
\pi_\theta(y_{1:L}) \approx \sum_{i=1}^{N} w_L^{(i)}.
$$

**Why it matches $L_T^N$.**

- The weights start at $1/N$, so the total weight is $1$.
- Each reweighting multiplies the total weight by the mean potential $\ell_t^N$.
- Resetting each weight to the mean keeps the total weight unchanged.

So, at the end, $\sum_i w_L^{(i)} = \prod_t \ell_t^N = L_T^N$.

**Remarks.**

- This is a side remark in the text: line 6 of the algorithm box still resets the weights to $N^{-1}$.
- The authors warn that the estimate has high variance.
- They do not use it for inference: $\theta$ is estimated from the sampled genealogies with SEM or Variational Bayes.