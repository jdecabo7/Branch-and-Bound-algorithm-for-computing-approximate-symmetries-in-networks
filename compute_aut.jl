using CSV 
using DataFrames

# Incluimos el código del Branch & Bound

include("BranchBound.jl")

function compute_aut(in_dir::String, out_dir::String, zero_idx::Bool, weighted::Bool, directed::Bool, eps_max::Float64, mis::Int)
    # Creamos el directorio si no existe.
    mkpath(out_dir)

    data = CSV.read(in_dir, DataFrame) 

    # El .csv tiene que tener las columnas source, target (y weight si aplica).
    rename!(data, Symbol.(strip.(string.(names(data)))))


    sources = collect(data.source)
    targets = collect(data.target)
    
    if weighted 
        weights = collect(Float64.(data.weight))
    end

    if zero_idx
        sources = sources .+ 1
        targets = targets .+ 1
    end

    n = maximum(vcat(sources, targets))

    # Construimos la matriz de adyacencia
    A = zeros(Float64, n, n)
    for k in eachindex(sources)
        i, j = sources[k], targets[k]
        A[i, j] = weighted ? weights[k] : 1.0
        if directed == false
            A[j, i] = weighted ? weights[k] : 1.0
        end
    end

    m = count(!iszero, A)
    if directed == false
        m = m ÷ 2
    end

    if weighted == false
        eps_max = directed ? 2 * mis / (n * (n-1)) : 4 * mis / (n * (n-1))
    end
    

    println("n=$n, m=$m")

    # Si 

    # Llamamos al Branch & Bound

    eps_bins, aut_eps, orb = BranchAndBound(A, eps_max, weighted, directed)

    # Sólo guardamos la aut_eps y orb hasta eps_max

    mask = eps_bins .<= eps_max

    # Guardamos la curva aut_eps
    CSV.write(joinpath(out_dir, "aut_eps.csv"), DataFrame(eps = eps_bins[mask], aut = aut_eps[mask]))

    # Guardamos las órbitas 

    open(joinpath(out_dir, "orb.csv"), "w") do io
        prev = nothing # partición de la energía anterior
        for i in findall(mask)
            current = Set(Set.(orb[i]))
            if current != prev
                println(io, "epsilon=$(eps_bins[i])")
                for orbit in orb[i]
                    println(io, join(orbit, ","))
                end
            prev = current
            end
        end
    end
end

