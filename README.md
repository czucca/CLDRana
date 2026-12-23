<img src="man/figures/logo.png" align="right" height="139" />

# CLDRana

Tools in R for the analysis of **causal loop diagrams (CLDs)**, the qualitative
models used in system dynamics. CLDRana imports CLDs from three sources —
signed edge-list data frames, `igraph` objects, and `network` objects — into a
common validated data object (class `cldrana`), and builds its analyses on top
of it. The package runs on base R with **no required dependencies**;
`igraph` and `network` are optional (import layer), `ggplot2` and `ggraph`
optional (visualization).

Development follows a four-component roadmap. Components 1 (loops) is
implemented; components 2–4 are specified and under development.

---

## Component 1 — Loops *(implemented)*

Enumeration and classification of feedback loops.

- **`import_cld(x, polarity)`** — imports a CLD from an edge-list data frame
  (columns `from`, `to`, `sign`), an `igraph` object, or a `network` object.
  Polarity is read from the `sign` edge attribute, falling back to `weight`;
  when both exist and disagree a warning is issued and `sign` wins
  (`polarity = "auto" | "sign" | "weight"`). Validates node names, polarity
  values and duplicated links; produces the `cldrana` data object.
- **`cld_loops(x, min_length, max_length)`** — enumerates every simple
  directed feedback loop, reports the node names of each loop (one row per
  loop, with the variable names of that loop in the `nodes` column), its
  length, and its polarity: *reinforcing* when the product of edge signs is
  positive, *balancing* when negative. Length bounds guard against the
  exponential growth of the loop set in dense diagrams.
- **`cld_loop_summary(x)`** — counts loops classified by length (2, 3, 4, ...)
  and polarity, with totals.

The mathematics (formal definitions, the strongly-connected-component
characterization of loop structure, complexity results, and the explicit
distinction from centrality measures) is documented in the methods note
`docs/loop-participation.pdf` of the package sources.

```r
edg <- data.frame(
  from = c("Population", "Births", "Population", "Deaths"),
  to   = c("Births", "Population", "Deaths", "Population"),
  sign = c("+", "+", "+", "-")
)
cld  <- CLDRana::import_cld(edg)
CLDRana::cld_loops(cld)         # one row per loop: node names, length, R/B polarity
CLDRana::cld_loop_summary(cld)  # counts by length x polarity
```

> Convention: the code snippets in this README call functions with the
> `CLDRana::` prefix, so they run whether or not the package is attached.
> As a user you are of course free to `library(CLDRana)` and call functions
> bare — the package works both ways.

## Component 2 — Leverage points *(participation implemented; centralities, CUG tests and triangulation next)*

Identification of strategically important variables, following the
statistically validated approach of Zucca et al. (2023, *Health & Place*).

- **`cld_loop_participation(x, min_length, max_length, share)`**
  *(implemented)* — for each variable, how many loops it belongs to, split
  into `n_reinforcing` (growth engines) and `n_balancing` (regulators), plus
  its share of all loops. This is the node-level "how many times a node is
  inside a loop" signal, and the reinforcing/balancing distinction is kept:
  the two counts are reported separately, never merged. It reuses the loop
  enumeration engine of component 1 (one enumeration, two consumers) but
  belongs, conceptually, to the leverage-point analysis.
- **`cld_cug_participation(x, max_length, min_length, max_loops, statistic,
  nsim, alpha, seed)`** *(implemented)* — the standalone CUG validation of
  loop participation, deliberately **outside** the `cld_leverage()`
  triangulation: participation is an *alternative* evidence family to the
  centrality measures, not a complementary one. The test compares the
  concentration of loop membership (max count, or its share of all loops)
  against random digraphs of the same size and density. Loop enumeration is
  bounded on both sides — `max_length` defines which loops count,
  `max_loops` is a censoring budget that guarantees the Monte-Carlo
  terminates — and censoring is reported, never hidden.
- **`cld_centrality(x)`** *(planned)* — degree, betweenness and eigenvector
  centrality (sign-aware, with a convergence check).
- **`cld_cug_test(x, measure)`** *(planned)* — conditional uniform graph (CUG)
  tests: each centrality measure is compared against random networks of the
  same size and density, so only measures that discriminate the diagram from
  chance are used.
- **`cld_leverage(x)`** *(planned)* — triangulates the *validated* centrality
  measures and the participation counts (per polarity), and reports the
  variables that rank highest consistently across them. No composite score is
  baked: the families are presented side by side.

## Component 3 — Fuzzy CLDs *(FCLD core implemented; FCP/community detection layer planned)*

Support for qualitative information and computational analysis, based on the
authors' published work.

- **`cld_fuzzy(x, damping, walks, walk_length, seed)`** *(implemented)* —
  converts a `cldrana` diagram into a **Fuzzy Causal Loop Diagram (FCLD)**:
  a modified random walk (Algorithm 1 of Zucca, Dortmans, Bocsárdi & Kaymak,
  IPMU 2026) learns, from the diagram's own structure, an importance weight in
  [-1, 1] for every causal relationship (magnitude = topological importance,
  sign = polarity). Returns the diagram as class `fcldrana` with the `weights`
  matrix.
- **`cld_fuzzy_stability(f, runs, seed)`** *(implemented)* — the paper's
  validation: per-edge mean/sd/CV over independent runs, median CV (below 10%
  indicates stable weights), and median pairwise Pearson correlation of the
  weight vectors.
- **`cld_fuzzy_centrality(f)`** *(implemented)* — weighted strength degrees,
  weighted betweenness (causal distance = inverse importance) and weighted
  eigenvector centrality: the FCLD-side evidence for leverage-point analysis,
  same shape as `cld_centrality()`.
- **`cld_fcp(x, algorithm, alpha_range, runs, training, seed)`**
  *(implemented)* — the customizable Flow Capacity Pre-processing of Bucci
  Cintra, Zucca & Kaymak (FUZZ-IEEE 2025, Algorithm 1) on top of the FCLD:
  the weight magnitudes are the flow, the flow-directed interaction index
  (`cld_flow_interaction()`) is blended with the adjacency as
  `F = alpha * A + (1 - alpha) * I^D`, and the mixing parameter alpha is
  tuned on a training set by maximizing directed modularity
  (`cld_modularity()`, Leicht & Newman 2008). Detection algorithms:
  `"louvain"` (default — a directed, weighted local-moving Louvain
  implemented in the package, since igraph's Louvain/Leiden are
  undirected-only) and `"girvan_newman"` (igraph's directed hierarchical
  method).
- **`cld_fcp_benchmark(n, tau1, tau2, mu, ...)`** *(implemented)* — the
  paper's modified LFR benchmark: directed graphs with planted
  ground-truth communities (mixing parameter `mu`) and max-flow edge
  weights (`w_ij = maxflow(i, j)`, Edmonds–Karp in base R), returned
  directly consumable by `cld_fcp()`.
- Limitation (documented): modularity is the only quality function — NMI-
  and kappa-based alternatives presuppose ground-truth communities and are
  deferred.

## Component 4 — Visualization *(implemented)*

Base-R-philosophy rendering of the full diagram and of its sub-components,
using the optional `ggplot2` + `ggraph` stack (the `network`-style Kumu
aesthetic from Zucca et al. 2023: labelled nodes, curved polarity-labelled
arrows, loops drawn as circles):

- **`cld_plot(x, layout, coords, ...)`** — the entire CLD: spring
  (force-directed), circular, or user-supplied coordinates; curved arrows
  labelled + / -; polarity colour coding.
- **`cld_plot_loops(x, loops, include_rest, ...)`** — the loop-centric view:
  every selected loop is laid out **as a circle** (its variables evenly
  spaced on the ring), dashed rings coloured by loop polarity (blue =
  reinforcing, orange = balancing), variables shared across loops drawn
  once, and non-loop variables faded onto an outer ring.

---

## Disclaimer

CLDRana is research software for the **structural analysis of qualitative
causal loop diagrams**. Its outputs are descriptive indicators of system
structure, and their interpretation has limits that users must keep in mind:

- **No causal proof.** Loops, participation counts, centrality measures and
  leverage-factor rankings characterize the *diagram as a network*. They do
  not demonstrate empirical causal effects, and they are not a substitute for
  domain expertise, stakeholder validation, or system dynamics simulation.
- **Leverage points are heuristic.** The triangulated leverage factors depend
  on which centrality measures pass the CUG validation. On small or sparse
  diagrams, measures may legitimately fail validation (random graphs of the
  same size are indistinguishable from the observed one), and the analysis
  then rests on loop participation alone. Always inspect the validation table
  and the per-family ranks before drawing conclusions.
- **FCLD weights are estimates.** Weights returned by `cld_fuzzy()` are
  inferred from the diagram's topology by a stochastic random-walk procedure.
  They represent *structural importance* inferred by the algorithm — not
  elicited causal strengths and not empirical magnitudes. Assess their
  stability with `cld_fuzzy_stability()` before interpreting them, and report
  the algorithm parameters used.
- **Signed measures depend on conventions.** The signed options
  (`signed`, `beta`) encode interpretive choices (e.g., which links may be
  traversed, how ties to well-connected variables are weighted). Choose and
  report them deliberately.
- **Stochastic reproducibility.** Functions with random components
  (`cld_fuzzy`, `cld_cug_test`, `cld_leverage`) are reproducible only when a
  `seed` is set; results without a seed may vary across runs.

CLDRana is provided "as is", without warranty of any kind. The authors accept
no liability for decisions made on the basis of the package's outputs.

## Installation

```r
# install.packages("devtools")
devtools::install_github("czucca/CLDRana")
```

## References

### Package methodology

- Zucca, C., et al. (2023). Outdoor nature-based play in early learning and
  childcare centres: Identifying the determinants of implementation using
  causal loop diagrams and social network analysis. *Health & Place*, 79,
  102955. — the leverage-point methodology (CUG validation + triangulation)
- Zucca, C., Dortmans, J., Bocsárdi, A. G., & Kaymak, U. (2026). Fuzzy causal
  loop diagrams: Structure-informed diagrams enabling qualitative information
  for computational analysis of systems. *IPMU 2026*, CCIS 3021, 281–294. —
  the FCLD construction and its validation
- Bucci Cintra, F., Zucca, C., & Kaymak, U. (2025). An analysis of
  customizable fuzzy flow capacity pre-processing for community detection.
  *IEEE FUZZ 2025*. — the FCP layer (planned component)
- Park, K., et al. (2026). The role of feedback loops in dynamical symptom
  networks. *Scientific Reports*, 16, 11273. — node-level loop participation
  in application

### Algorithms used

- **Loop enumeration** — Johnson, D. B. (1975). Finding all the elementary
  circuits of a directed graph. *SIAM Journal on Computing*, 4(1), 77–84.
- **Centrality measures** — Freeman, L. C. (1977). A set of measures of
  centrality based on betweenness. *Sociometry*, 40(1), 35–41; Freeman, L. C.
  (1978). Centrality in social networks conceptual clarification. *Social
  Networks*, 1(3), 215–239; Bonacich, P. (1987). Power and centrality: A
  family of measures. *American Journal of Sociology*, 92(5), 1170–1182
  (eigenvector centrality).
- **Betweenness computation** — Brandes, U. (2001). A faster algorithm for
  betweenness centrality. *Journal of Mathematical Sociology*, 25(2), 163–177
  (shortest-path counting, which our directed implementation follows).
- **Directed modularity & community detection** — Leicht, E. A., & Newman,
  M. E. J. (2008). Community structure in directed networks. *Physical
  Review Letters*, 100(11), 118703; Blondel, V. D., Guillaume, J.-L.,
  Lambiotte, R., & Lefebvre, E. (2008). Fast unfolding of communities in
  large networks. *Journal of Statistical Mechanics*, 2008(10), P10008
  (Louvain, reimplemented in directed weighted form); Girvan, M., &
  Newman, M. E. J. (2002). Community structure in social and biological
  networks. *PNAS*, 99(12), 7821–7826 (Girvan–Newman).
- **Benchmark generator** — Lancichinetti, A., Fortunato, S., & Radicchi,
  F. (2008). Benchmark graphs for testing community detection algorithms.
  *Physical Review E*, 78(4), 046110 (modified LFR, directed + max-flow
  weights).
- **Weighted shortest paths** — Dijkstra, E. W. (1959). A note on two problems
  in connexion with graphs. *Numerische Mathematik*, 1(1), 269–271.
- **Random walks and transition matrices (FCLD)** — Masuda, N., Porter, M.
  A., & Lambiotte, R. (2017). Random walks and diffusion on networks.
  *Physics Reports*, 716–717, 1–58; Page, L., Brin, S., Motwani, R., &
  Winograd, T. (1999). The PageRank citation ranking: Bringing order to the
  web. Technical Report, Stanford InfoLab; Langville, A. N., & Meyer, C. D.
  (2005). Deeper inside PageRank. *Internet Mathematics*, 1(3), 335–380.
- **Fuzzy cognitive maps (weight interpretation)** — Kosko, B. (1986). Fuzzy
  cognitive maps. *International Journal of Man-Machine Studies*, 24(1),
  65–75.
- **Conditional uniform graph tests** — Butts, C. T. (2008). Social network
  analysis: A methodological introduction. *Asian Journal of Social
  Psychology*, 11(1), 13–41.
