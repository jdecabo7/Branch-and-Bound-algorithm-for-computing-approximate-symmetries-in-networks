# Branch and Bound algorithm for computing approximate symmetries in networks

Here we present the Branch and Bound algorithm (implemented in Julia) for computing the epsilon-automorphism curve and the epsilon orbits (up to a certain epsilon) for any graph G. 


The repository consists on three different codes: 

- BranchBound.jl: Is where the essential part of the algorithm lies. Here we can find the function BranchAndBound() that, given an adjacency matrix, a maximum epsilon and if the network is directed or weighted, we obtain the epsilon-automorphism curve up to the epsilon max, together with a matrix to build up the epsilon-orbits. The function parallelizes the branches into different threads.

- compute_aut.jl: Contains the function compute_aut(), that, given the direction of the edge list, the direction for the output, the maximum epsilon/number of mismatches and if the network is zero indexed, weighted or directed, gives back the epsilon-automorphism curve and the epsilon-orbits up the maximum tolerance.

- BB.jl: Is the code to run compute_aut.jl, and so the one that can be used to evaluate the approximate symmetries of a given network. 
