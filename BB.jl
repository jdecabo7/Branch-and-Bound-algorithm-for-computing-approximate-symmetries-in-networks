using DelimitedFiles

include("compute_aut.jl")

in_dir  = "Networks/brain/edges.csv"   # path to the edge list
out_dir = "Networks/brain"             # output directory (created if it does not exist)

zero_idx = true     # vertices labeled from 0
weighted = false
directed = false

mis     = 3         # maximum number of mismatches (unweighted networks)
eps_max = 0.101     # maximum tolerance (weighted networks)

compute_aut(in_dir, out_dir, zero_idx, weighted, directed, eps_max, mis)


