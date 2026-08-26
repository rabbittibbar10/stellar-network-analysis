# stellar-network-analysis

**Graphs Among the Stars: Network-Theoretic Approaches to Structure, Classification, and Discovery in the Night Sky**

Code and data for an Honours project in the Department of Mathematics, University of Cape Town. Stars are treated as vertices and joined whenever their angular separation on the celestial sphere falls below a threshold $r$. Two questions are asked of the resulting networks:

1. **How many colours does the night sky need?** — the chromatic number of a catalogue-scale stellar proximity graph.
2. **Can geometry rebuild the constellations?** — whether graph clustering recovers Ptolemy's zodiac from star positions alone.

Both projects use the same construction. No asterism lines, constellation labels, or cultural information enter any graph; they are built from coordinates only, and the traditional groupings are used solely as ground truth for scoring.

---

## Project I — The chromatic number of the night sky

Built on a parsed Yale Bright Star Catalogue, filtered of non-stellar objects to **9,096 stars** (`ybs9096`), at a threshold of $r = 5^\circ$.

**Result: $\chi(G) = 35$, proven exactly.** A maximum clique of size 35 gives the lower bound; the degeneracy $d(G) = 34$ gives a matching upper bound via Szekeres–Wilf, so $35 = \omega(G) \le \chi(G) \le d(G)+1 = 35$. The bounds coincide because the densest core is nearly complete: the 34-core holds 38 stars, 35 of them mutually adjacent. The colouring bottleneck sits in **Orion**, near Orion's Belt and Sword (RA ≈ 84°, Dec ≈ −4°). Six greedy heuristics were run as an independent check; `largest_first`, `smallest_last` and DSATUR each reached 35 colours.

The result is stable across the threshold, and χ rises with $r$ by construction rather than as an empirical finding:

| Radius | $d(G)$ | $\omega(G)$ | $\chi(G)$ |
|---:|---:|---:|---:|
| 4° | 25 | 26 | 26 |
| 5° | 34 | 35 | 35 |
| 6° | 41 | 42 | 42 |

At the sparse end, the induced subgraphs of Indus, Hydrus and Crater need only 7 colours each.

**Network structure.** The 5° graph has 91,566 edges, maximum degree 69, and mean degree 20.13. Its degree distribution is unimodal and neither log-log nor semi-log linear at any connected threshold, so the network is **a random geometric graph — not scale-free, not exponential**. This matches the binomial prediction $\deg(v) \sim \text{Bin}(N-1, \tfrac{1}{2}(1-\cos r))$. Against 100 simulated uniform random skies, clustering is almost entirely a product of the construction (0.5967 vs 0.5865 ± 0.0013), while mean degree runs **16% higher** (20.13 vs 17.30 ± 0.06), reflecting the uneven spread of stars across the sky.

**Robustness** (Appendix A). With no hub structure there is no single point of failure: the graph survives removal of its 834 highest-degree vertices and only fragments on the 835th. Removing the ten highest-betweenness vertices costs exactly those ten stars.

## Project II — Reconstructing the zodiac

Built on a digitised Ptolemaic catalogue (Almagest, c. 150 AD, via pbarbier.com), parsed from sign/degree/minute longitude into decimal degrees. Two sets: **`ptol288`** (the twelve zodiac constellations) and **`ptol1004`** (the full catalogue). Clusters are scored against Ptolemy's own assignments using the Adjusted Rand Index, with homogeneity and completeness to separate merging failures from fragmenting ones.

| Method | ARI | Notes |
|---|---:|---|
| Fixed-radius proximity | 0.635 | peak at $r = 6^\circ$ |
| Louvain community detection | 0.635 | at low resolution this *is* the fixed-radius method |
| Mutual $k$NN | 0.605 | peak at $k = 4$ |
| Plain $k$NN | ~0.55 | peak at $k = 2$ |
| Relative neighbourhood graph | 0.278 | homogeneity 0.980, completeness 0.555 |
| RNG with generous base radius (8.5°) | 0.689 | best single-graph result |
| Full-catalogue graph, restricted to zodiac band | 0.631 | built across all 1,004 stars |
| **Warren constellations** (twelve 30° boxes) | **0.846** | 86% coverage at $r = 7^\circ$ |

**A ceiling around 0.63–0.69.** That the zodiac-only graph and the full-sky graph land within 0.004 of each other suggests the ceiling is a property of the zodiac's spatial arrangement, not an artefact of testing it in isolation.

**Where the methods fail, they fail traceably.** Capricornus and Aquarius are merged by *every* method tested — only 5.8% of local connections in that region cross the boundary, and there is no physical gap to find. In the other direction, the RNG almost never merges constellations but shatters them, splitting the zodiac into 106 components, over half of them isolated stars. Against the 88 IAU constellations, Louvain tuned to 88 communities reaches 61.06% average purity, with large sparse constellations fragmenting badly (Puppis across 9 communities; Hercules, Cygnus, Pegasus and Perseus across 8 each).

**On the Warren constellations.** Partitioning the ecliptic band into twelve boxes before building any graph raises the score well past the single-graph ceiling, but the comparison is not like-for-like: a twelve-box grid already imposes roughly the right number of divisions in roughly the right places, and stars outside each box's largest component are discarded rather than classified.

---

## Method notes

- **Coordinates.** RA/Dec are converted from sexagesimal to decimal degrees, then embedded as Cartesian unit vectors $(\cos\delta\cos\alpha,\ \cos\delta\sin\alpha,\ \sin\delta)$. This removes both polar convergence and the 360°→0° wraparound discontinuity in RA.
- **Neighbour search.** Pairwise separation is $\Theta(N^2)$, which is a bottleneck when the graph is rebuilt 40 times in a threshold sweep. Stars are indexed in a $k$-d tree (`scipy.spatial.cKDTree`) instead. The angular threshold is converted to a chord length, $d = 2\sin(r/2)$, which is strictly increasing on $[0,\pi]$ — so querying at that Euclidean radius returns *exactly* the angular edge set, with no approximation.
- **Threshold choice.** A 40-point sweep from 0.2° to 10° shows the graph first becoming connected at 4°. 5° is the smallest threshold above that at which almost no star is left with a single neighbour (1 of 9,096, down from 10 at 4°).

## Repository structure

```
stellar-network-analysis/
├── data/          # parsed Yale Bright Star and Ptolemaic catalogues
├── notebooks/     # analysis notebooks
├── LICENSE
└── README.md
```

## Getting started

```bash
git clone https://github.com/rabbittibbar10/stellar-network-analysis.git
cd stellar-network-analysis

python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install numpy pandas scipy networkx matplotlib astropy
```

Then open the notebooks in `notebooks/`. Project I builds the `ybs9096` proximity graph and the chromatic analysis; Project II builds the Ptolemaic graphs and scores them.

## Limitations

- **Projection only.** Every network here is built from angular separation, so two stars joined by an edge may lie hundreds of light years apart. The Yale catalogue records distances for many stars, so a genuine 3D construction is the obvious next step.
- **Self-selected coverage.** The Warren constellations are scored on the stars the method chose to keep, and the discarded ones are the hardest cases. The 0.846 would not survive being forced to classify every star.
- **A perceptual assumption.** The magnitude-dependent reach used in the RNG construction imports an assumption about human vision into an analysis that is otherwise purely geometric.
- **No threshold-independent χ.** Increasing $r$ can only add edges, and at $r = 180^\circ$ the graph is complete with $\chi = 9096$. Any chromatic number reported here is meaningful only relative to its stated threshold.

## Citation

> Warren, C. (2026). *Graphs Among the Stars: Network-Theoretic Approaches to Structure, Classification, and Discovery in the Night Sky.* Honours project, Department of Mathematics, University of Cape Town.

Primary sources: the Yale Bright Star Catalogue; Ptolemy's *Almagest* star list (Barbier digitisation, after Flamsteed's identifications). Prior graph-theoretic work on constellation asterisms: Sandamali & Lanel (2020).

## License

MIT. See [LICENSE](LICENSE).
