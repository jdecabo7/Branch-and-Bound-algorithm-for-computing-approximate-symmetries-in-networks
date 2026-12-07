using DelimitedFiles

include("compute_aut.jl")

in_dir = "Networks/brain/edges.csv" # Dirección del .csv
out_dir = "Networks/brain" # Dirección de salida de la curva eps-aut y las órbitas

# Datos de la red
zero_idx = true
weighted = false
directed = false

mis = 3 # Número de mismatches para los casos unweighted
eps_max = 0.101 # eps max para el caso weighted

compute_aut(in_dir, out_dir, zero_idx, weighted, directed, eps_max, mis)


