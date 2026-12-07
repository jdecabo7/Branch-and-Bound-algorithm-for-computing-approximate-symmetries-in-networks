# Branch and Bound algorithm for computing approximate symmetries in networks

This repository contains a Julia implementation of a branch and bound algorithm that computes the **ε-automorphism curve** |Aut_ε(G)| and the **ε-orbits** of a network G up to a maximum tolerance ε_max.

The energy of a permutation π of the vertex set is

$$\alpha(\pi)=\frac{1}{n(n-1)}\sum_{i,j}\left(A_{ij}-A_{\pi(i)\pi(j)}\right)^2 ,$$

and |Aut_ε(G)| is the number of permutations with α(π) ≤ ε. Exhaustive enumeration requires visiting all n! permutations. The branch and bound algorithm builds each permutation vertex by vertex instead, and discards a partial permutation as soon as a lower bound on its energy exceeds ε_max. The bounds are based on the degree (strength) sequence and on the adjacency between the vertices already relabeled. The search is parallelized across threads.

The algorithm supports **simple, directed, weighted, and directed weighted** networks.

## Repository structure

| File | Description |
|------|-------------|
| `BranchBound.jl` | Core of the algorithm. `BranchAndBound(A, eps_max, weighted, directed)` takes an adjacency matrix and returns the energy values, the ε-automorphism curve up to `eps_max`, and the ε-orbits at each energy value. |
| `compute_aut.jl` | `compute_aut(...)` reads an edge list, builds the adjacency matrix, runs the branch and bound algorithm, and writes the ε-automorphism curve and the ε-orbits to disk. |
| `BB.jl` | Example script that sets the input and output paths and the network parameters, then calls `compute_aut`. This is the file to edit to analyze a new network. |

## Requirements

- Julia ≥ 1.9
- Packages: `CSV`, `DataFrames`, `Graphs`, `Combinatorics`

```julia
using Pkg
Pkg.add(["CSV", "DataFrames", "Graphs", "Combinatorics"])
```

## Input format

The network is given as a comma-separated edge list with a header:

```
source,target
0,1
0,2
1,3
```

For weighted networks, add a `weight` column:

```
source,target,weight
0,1,0.73
0,2,1.20
1,3,0.45
```

- Vertices must be labeled with consecutive integers, either `1, …, n` or `0, …, n−1`. In the second case, set `zero_idx = true`.
- The number of vertices is taken as the largest label, so isolated vertices must not be the highest-labeled ones.
- For undirected networks, each edge only needs to appear once.
- Self-loops are not supported.

## Usage

1. Edit the parameters in `BB.jl`:

```julia
in_dir  = "Networks/brain/edges.csv"   # path to the edge list
out_dir = "Networks/brain"             # output directory (created if it does not exist)

zero_idx = true     # vertices labeled from 0
weighted = false
directed = false

mis     = 3         # maximum number of mismatches (unweighted networks)
eps_max = 0.101     # maximum tolerance (weighted networks)
```

For unweighted networks the tolerance is set through the number of mismatches *c*, with ε_max = 4c / (n(n−1)) for undirected networks and ε_max = 2c / (n(n−1)) for directed ones. For weighted networks, `eps_max` is used directly.

2. Run it with as many threads as available:

```bash
julia -t auto BB.jl
```

## Output

Two files are written to `out_dir`:

- **`aut_eps.csv`**: the ε-automorphism curve, with columns `eps` (energy value) and `aut` (number of permutations with energy ≤ `eps`).
- **`orb.csv`**: the ε-orbits. A new block is written only when the partition into orbits changes:

```
epsilon=0.0
1
2,5
3,4
epsilon=0.0727
1,2,5
3,4
```

Each line after `epsilon=…` is one orbit, listed by its vertex labels (1-indexed).

## Citation

If you use this code, please cite:

> *[Authors], [Title], [Journal/arXiv] ([Year]).*

## License

[MIT](LICENSE)
