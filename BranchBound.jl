using Combinatorics
using Graphs
using Random
using Statistics
using DelimitedFiles
using CSV
using DataFrames
using Base.Threads

#=
    Este código implementa un algoritmo para calcular la distribución de energías hasta un máximo epsilon. Sabiendo qué permutaciones caen en cada uno de los posibles bins hasta esa cota, podemos obtener la curva de eps-aut y
    las órbitas. 
    El código está diseñado para cualquier tipo de red compleja (simple, dirigida, ponderada, etc.), pero debe indicarse el tipo de red al llamar a la función. 
=#

# =====================================================================================================================================================================
# FUNCIÓN PARA COMPUTAR LAS ÓRBITAS
# =====================================================================================================================================================================

#=
   La idea de estas funciones es la siguiente: al computar la distribución de energías, obtenemos una matriz a la que llamamos first_eps en la que cada entrada ij indica cuál es la energía mínima a la que pueden permutarse los nodos
   i y j. A partir de esta matriz, podemos construir un grafo en el que los nodos son los nodos de la red y las aristas indican que dos nodos pueden permutarse a una energía menor o igual a epsilon. Las componentes conexas de este grafo
   nos dan las órbitas a la tolerancia epsilon. 
=#


function orbits(first_eps::Matrix{Float64}, eps_vec::Vector{Float64})
    orbits = Vector{Vector{Vector{Int}}}(undef, length(eps_vec))
    n = size(first_eps, 1)
    for (k, ϵ) in enumerate(eps_vec)
        # Para cada eps-tol construimos un grafo: las componentes conexas son las órbitas a esa tolerancia.
        g = SimpleGraph(n) 
        for j in 1:n
            for i in 1:j-1
                if first_eps[i, j] <= ϵ
                    add_edge!(g, i, j) # Añadimos una arista entre los nodos i y j si su energía mínima es menor o igual a epsilon.
                end
            end
        end
        orbits[k] = connected_components(g) # Las componentes conexas del grafo nos dan las órbitas a la tolerancia epsilon.
    end
    return orbits
end

# =====================================================================================================================================================================
# FUNCIONES PARA PODAR POR GRADO/STRENGTH
# =====================================================================================================================================================================

#=
    La idea del algoritmo Branch and Bound es podar permutaciones que tengan energía mayor a epsilon sin comprobarlas exhaustivamente. Para ello, hacemos uso de dos propiedades del grafo: su distribución de grado/strength, y su matriz de adyacencia. 
    En este apartado presentamos las funciones para la poda por grado/strength. La justificación de las cotas está en el artículo.
=#

# =====================================================================================================================================================================
# FUNCION PARA PODAR POR STRENGTH
# =====================================================================================================================================================================

@inline function ordered_strength_row(sorted_rows::Vector{Vector{Float64}}, k::Int, v::Int)::Float64
    # Al reetiquetar el nodo k como v, la energía mínima añadida es la suma de los cuadrados de las diferencias entre las filas k y v de la matriz de adyacencia.
    a = sorted_rows[k]
    b = sorted_rows[v]
    s = 0.0
    @inbounds for idx in eachindex(a)
        d = a[idx] - b[idx]
        s += d*d
    end
    return s
end


# =====================================================================================================================================================================
# FUNCIONES PARA PODAR POR GRADO/STRENGTH RESTANTE
# =====================================================================================================================================================================

# Para unweighted se hace con el grado (para directed es sólo el in- o out-degree):

@inline function degree_left(degree_ord::Vector{Int}, used::BitVector, global_cand::Vector{Int}, k::Int, n::Int)::Int
    bound_k = 0
    j_idx = 1
    # Recorremos todos los nodos que quedan por permutar
    for i in k:n
        # Avanzamos hasta encontrar el siguiente nodo que pueda ser permutado pq aun no hay sido usado.
        while j_idx <= n && used[global_cand[j_idx]]
            j_idx += 1
        end
        j_idx > n && break # Si no quedan nodos por permutar, salimos del bucle.
        # Como los nodos que quedan por permutar están ordenados por grado, estamos minimizando la resta entre ambos vectores. Por lo tanto, obtenemos la cota inferior.
        bound_k += abs(degree_ord[i] - degree_ord[j_idx])
        j_idx += 1
    end
    return bound_k
end

# Para weighted se hace con el strength: 

@inline function strength_left(strength_ord::Vector{Float64}, used::BitVector, global_cand::Vector{Int}, k::Int, n::Int)::Float64
    bound_s = 0.0
    j_idx = 1

    # Recorremos todos los nodos que quedan por permutar
    for i in k:n
        # Avanzamos hasta encontrar el siguiente nodo que pueda ser permutado pq aun no hay sido usado.
        while j_idx <= n && used[global_cand[j_idx]]
            j_idx += 1
        end
        j_idx > n && break # Si no quedan nodos por permutar, salimos del bucle.

        # Como los nodos que quedan por permutar están ordenados por strength, estamos minimizando la resta entre ambos vectores. Por lo tanto, obtenemos la cota inferior.
        bound_s += (abs(strength_ord[i] - strength_ord[j_idx]))^2 / n
        j_idx += 1
    end
    return bound_s
end

# =====================================================================================================================================================================
# FUNCIÓN RECURSIVA PARA EJECUTAR LA PODA
# =====================================================================================================================================================================


# =====================================================================================================================================================================


# SIMPLE GRAPHS: 

function recursive_simple!(Aw::Matrix{Int8}, degree_ord::Vector{Int}, node_cand::Vector{Vector{Int}}, cost_max::Int, n::Int, pi_vec::Vector{Int}, used::BitVector, k::Int, hist::Vector{Int}, perm_complete::Base.RefValue{Int}, perm_prunned::Base.RefValue{Int},
    first_eps::Matrix{Float64}, partial_adjacency_cost::Int, partial_degree_cost::Int, global_cand::Vector{Int})

    # Si el coste acumulado por grado más el coste mínimo de lo que queda por permutar es mayor que el cost_max, descartamos la rama sin probar ningún candidato. 

    if partial_degree_cost + degree_left(degree_ord, used, global_cand, k, n) > cost_max
        perm_prunned[] += 1
        return # Reasignamos el nodo k - 1.
    end

    # Si ya hemos asignado todos los nodos, guardamos la permutación y su energía.
    if k > n
        perm_complete[] += 1
        bin_idx = (partial_adjacency_cost ÷ 4) + 1
        hist[bin_idx] += 1

        @inbounds for i in 1:n
            j = pi_vec[i]
            if partial_adjacency_cost/(n * (n-1)) < first_eps[i, j]
                first_eps[i, j] = partial_adjacency_cost/(n * (n-1))
            end
        end
        return # Volvemos a evaluar el nodo k-1, en este caso n.
    end

    # Recorremos los candidatos minimizando la diferencia de grado para k. 

    @inbounds for v in node_cand[k]
        used[v] && continue # Si el nodo v ya ha sido usado, pasamos al siguiente candidato.
        # Calculamos el coste incremental por haber asignado la etiqueta v al nodo k. 
        cost_k = abs(degree_ord[k] - degree_ord[v])
        new_partial_degree_cost = partial_degree_cost + cost_k
        if new_partial_degree_cost > cost_max
            perm_prunned[] += 1
            break # Si el coste acumulado por grado supera el cost_max, descartamos la rama sin probar ningún candidato, pues todos tendrán un coste mayor. Volvemos a evaluar el nodo k-1. 
        end

        # Calculamos el coste incremental por haber asignado la etiqueta v al nodo k.
        cost_A = 0
        broke = false
        @inbounds for i in 1:k-1
            if Aw[k, i] != Aw[v, pi_vec[i]]
                cost_A += 2
                if partial_adjacency_cost + cost_A > cost_max
                    broke = true
                    break # No tiene sentido seguir comparando si ya superamos el coste máximo. Probamos otro candidato v para el nodo k.
                end
            end
        end

        new_partial_adjacency_cost = partial_adjacency_cost + cost_A
        if broke
            perm_prunned[] += 1
            continue # Probamos otro candidato v para el nodo k.
        end

        # Si hemos llegado hasta aquí, significa que la permutación construida hasta el nodo k es válida, así que asignamos la etiqueta v al nodo k y seguimos con el siguiente nodo.
        pi_vec[k] = v
        used[v] = true

        # Llamada recursiva para el siguiente nodo.
        recursive_simple!(Aw, degree_ord, node_cand, cost_max, n, pi_vec, used, k + 1, hist, perm_complete, perm_prunned, first_eps, new_partial_adjacency_cost, new_partial_degree_cost, global_cand)

        # Desasignamos la etiqueta v del nodo k si hemnos tenido que descartar la rama.
        used[v] = false
    end
    return
end

# =====================================================================================================================================================================

# DIRECTED UNWEIGHTED GRAPHS:

function recursive_directed!(Aw::Matrix{Int8}, degree_ord::Vector{Int}, node_cand::Vector{Vector{Int}}, cost_max::Int, n::Int, pi_vec::Vector{Int}, used::BitVector, k::Int, hist::Vector{Int}, perm_complete::Base.RefValue{Int}, perm_prunned::Base.RefValue{Int},
    first_eps::Matrix{Float64}, partial_adjacency_cost::Int, partial_degree_cost::Int, global_cand::Vector{Int})

    # Si el coste acumulado por grado más el coste mínimo de lo que queda por permutar es mayor que el cost_max, descartamos la rama sin probar ningún candidato. 

    if partial_degree_cost + degree_left(degree_ord, used, global_cand, k, n) > cost_max
        perm_prunned[] += 1
        return # Reasignamos el nodo k - 1.
    end

    # Si ya hemos asignado todos los nodos, guardamos la permutación y su energía.
    if k > n
        perm_complete[] += 1
        bin_idx = (partial_adjacency_cost ÷ 2) + 1
        hist[bin_idx] += 1

        @inbounds for i in 1:n
            j = pi_vec[i]
            if partial_adjacency_cost/(n * (n-1)) < first_eps[i, j]
                first_eps[i, j] = partial_adjacency_cost/(n * (n-1))
            end
        end
        return # Volvemos a evaluar el nodo k-1, en este caso n.
    end

    # Recorremos los candidatos minimizando la diferencia de grado para k. 

    @inbounds for v in node_cand[k]
        used[v] && continue # Si el nodo v ya ha sido usado, pasamos al siguiente candidato.
        # Calculamos el coste incremental por haber asignado la etiqueta v al nodo k. 
        cost_k = abs(degree_ord[k] - degree_ord[v])
        new_partial_degree_cost = partial_degree_cost + cost_k
        if new_partial_degree_cost > cost_max
            perm_prunned[] += 1
            break # Si el coste acumulado por grado supera el cost_max, descartamos la rama sin probar ningún candidato, pues todos tendrán un coste mayor. Volvemos a evaluar el nodo k-1. 
        end

        # Calculamos el coste incremental por haber asignado la etiqueta v al nodo k.
        cost_A = 0
        broke = false
        @inbounds for i in 1:k-1

            # Dirección 1
            if Aw[k, i] != Aw[v, pi_vec[i]]
                cost_A += 1
                if partial_adjacency_cost + cost_A > cost_max
                    broke = true
                    break # No tiene sentido seguir comparando si ya superamos el coste máximo. Probamos otro candidato v para el nodo k.
                end
            end
            # Dirección 2
            if Aw[i, k] != Aw[pi_vec[i], v]
                cost_A += 1
                if partial_adjacency_cost + cost_A > cost_max
                    broke = true
                    break # No tiene sentido seguir comparando si ya superamos el coste máximo. Probamos otro candidato v para el nodo k.
                end
            end

        end

        new_partial_adjacency_cost = partial_adjacency_cost + cost_A
        if broke
            perm_prunned[] += 1
            continue # Probamos otro candidato v para el nodo k.
        end

        # Si hemos llegado hasta aquí, significa que la permutación construida hasta el nodo k es válida, así que asignamos la etiqueta v al nodo k y seguimos con el siguiente nodo.
        pi_vec[k] = v
        used[v] = true

        # Llamada recursiva para el siguiente nodo.
        recursive_directed!(Aw, degree_ord, node_cand, cost_max, n, pi_vec, used, k + 1, hist, perm_complete, perm_prunned, first_eps, new_partial_adjacency_cost, new_partial_degree_cost, global_cand)

        # Desasignamos la etiqueta v del nodo k si hemnos tenido que descartar la rama.
        used[v] = false
    end
    return
end

# =====================================================================================================================================================================

# UNDIRECTED WEIGHTED GRAPHS:

function recursive_weighted(Ww::Matrix{Float64}, strength_ord::Vector{Float64}, sorted_rows::Vector{Vector{Float64}}, node_cand::Vector{Vector{Int}}, cost_max::Float64, n::Int, pi_vec::Vector{Int}, used::BitVector, k::Int, energies::Vector{Float64}, 
    perm_complete::Base.RefValue{Int}, perm_prunned::Base.RefValue{Int}, first_eps::Matrix{Float64}, partial_adjacency_cost::Float64, partial_strength_cost::Float64, cand_global::Vector{Int})

    # Si el coste acumulado por strength más el coste mínimo de lo que queda por permutar es mayor que el cost_max, descartamos la rama sin probar ningún candidato.
    if partial_strength_cost + strength_left(strength_ord, used, cand_global, k, n) > cost_max
        perm_prunned[] += 1
        return # Reasignamos el nodo k - 1.
    end

    # Si ya hemos asignado todos los nodos, guardamos la permutación y su energía.
    if k > n
        perm_complete[] += 1
        energy = partial_adjacency_cost / (n * (n-1))
        push!(energies, energy)
        @inbounds for i in 1:n
            j = pi_vec[i]
            if energy < first_eps[i, j]
                first_eps[i, j] = energy
            end
        end
        return # Volvemos a evaluar el nodo k-1, en este caso n.
    end

    # Recorremos los candidatos de k minimizando la diferencia de los vectores de strength ordenados entre k y su candidato v.

    @inbounds for v in node_cand[k]
        used[v] && continue # Si el nodo v ya ha sido usado, pasamos al siguiente candidato.
        # Calculamos el coste incremental por haber asignado la etiqueta v al nodo k. 
        cost_k = ordered_strength_row(sorted_rows, k, v)
        new_partial_strength_cost = partial_strength_cost + cost_k
        if new_partial_strength_cost > cost_max
            perm_prunned[] += 1
            break # Si el coste acumulado por strength supera el cost_max, descartamos la rama sin probar ningún candidato, pues todos tendrán un coste mayor. Volvemos a evaluar el nodo k-1. 
        end

        # Calculamos el coste incremental por haber asignado la etiqueta v al nodo k.
        cost_A = 0.0
        broke = false
        @inbounds for i in 1:k-1
            d = Ww[k, i] - Ww[v, pi_vec[i]]
            if d != 0.0
                cost_A += 2*d*d
                if partial_adjacency_cost + cost_A > cost_max
                    broke = true
                    break # No tiene sentido seguir comparando si ya superamos el coste máximo. Probamos otro candidato v para el nodo k.
                end
            end
        end

        new_partial_adjacency_cost = partial_adjacency_cost + cost_A
        if broke
            perm_prunned[] += 1
            continue # Probamos otro candidato v para el nodo k.
        end

        # Si hemos llegado hasta aquí, significa que la permutación construida hasta el nodo k es válida, así que asignamos la etiqueta v al nodo k y seguimos con el siguiente nodo.
        pi_vec[k] = v
        used[v] = true

        # Llamada recursiva para el siguiente nodo.
        recursive_weighted(Ww, strength_ord, sorted_rows, node_cand, cost_max, n, pi_vec, used, k + 1, energies, perm_complete, perm_prunned, first_eps, new_partial_adjacency_cost, new_partial_strength_cost, cand_global)

        # Desasignamos la etiqueta v del nodo k si hemnos tenido que descartar la rama.
        used[v] = false
    end
    return
end

# =====================================================================================================================================================================

# DIRECTED WEIGHTED GRAPHS:

function recursive_weighted_directed(Ww::Matrix{Float64}, strength_ord::Vector{Float64}, sorted_rows::Vector{Vector{Float64}}, node_cand::Vector{Vector{Int}}, cost_max::Float64, n::Int, pi_vec::Vector{Int}, used::BitVector, k::Int, energies::Vector{Float64}, 
    perm_complete::Base.RefValue{Int}, perm_prunned::Base.RefValue{Int}, first_eps::Matrix{Float64}, partial_adjacency_cost::Float64, partial_strength_cost::Float64, cand_global::Vector{Int})

    # Si el coste acumulado por strength más el coste mínimo de lo que queda por permutar es mayor que el cost_max, descartamos la rama sin probar ningún candidato.
    if partial_strength_cost + strength_left(strength_ord, used, cand_global, k, n) > cost_max
        perm_prunned[] += 1
        return # Reasignamos el nodo k - 1.
    end

    # Si ya hemos asignado todos los nodos, guardamos la permutación y su energía.
    if k > n
        perm_complete[] += 1
        energy = partial_adjacency_cost / (n * (n-1))
        push!(energies, energy)
        @inbounds for i in 1:n
            j = pi_vec[i]
            if energy < first_eps[i, j]
                first_eps[i, j] = energy
            end
        end
        return # Volvemos a evaluar el nodo k-1, en este caso n.
    end

    # Recorremos los candidatos de k minimizando la diferencia de los vectores de strength ordenados entre k y su candidato v.

    @inbounds for v in node_cand[k]
        used[v] && continue # Si el nodo v ya ha sido usado, pasamos al siguiente candidato.
        # Calculamos el coste incremental por haber asignado la etiqueta v al nodo k. 
        cost_k = ordered_strength_row(sorted_rows, k, v)
        new_partial_strength_cost = partial_strength_cost + cost_k
        if new_partial_strength_cost > cost_max
            perm_prunned[] += 1
            break # Si el coste acumulado por strength supera el cost_max, descartamos la rama sin probar ningún candidato, pues todos tendrán un coste mayor. Volvemos a evaluar el nodo k-1. 
        end

        # Calculamos el coste incremental por haber asignado la etiqueta v al nodo k.
        cost_A = 0.0
        broke = false
        @inbounds for i in 1:k-1
            # Dirección 1
            d_1 = Ww[k, i] - Ww[v, pi_vec[i]]
            if d_1 != 0.0
                cost_A += d_1*d_1
                if partial_adjacency_cost + cost_A > cost_max
                    broke = true
                    break # No tiene sentido seguir comparando si ya superamos el coste máximo. Probamos otro candidato v para el nodo k.
                end
            end

            # Dirección 2
            d_2 = Ww[i, k] - Ww[pi_vec[i], v]
            if d_2 != 0.0
                cost_A += d_2*d_2
                if partial_adjacency_cost + cost_A > cost_max
                    broke = true
                    break # No tiene sentido seguir comparando si ya superamos el coste máximo. Probamos otro candidato v para el nodo k.
                end
            end
            
        end

        new_partial_adjacency_cost = partial_adjacency_cost + cost_A
        if broke
            perm_prunned[] += 1
            continue # Probamos otro candidato v para el nodo k.
        end

        # Si hemos llegado hasta aquí, significa que la permutación construida hasta el nodo k es válida, así que asignamos la etiqueta v al nodo k y seguimos con el siguiente nodo.
        pi_vec[k] = v
        used[v] = true

        # Llamada recursiva para el siguiente nodo.
        recursive_weighted_directed(Ww, strength_ord, sorted_rows, node_cand, cost_max, n, pi_vec, used, k + 1, energies, perm_complete, perm_prunned, first_eps, new_partial_adjacency_cost, new_partial_strength_cost, cand_global)

        # Desasignamos la etiqueta v del nodo k si hemnos tenido que descartar la rama.
        used[v] = false
    end
    return
end


# =====================================================================================================================================================================
# =====================================================================================================================================================================
# FUNCION PRINCIPAL PARA EJECUTAR EL BRANCH AND BOUND
# =====================================================================================================================================================================
# =====================================================================================================================================================================


function BranchAndBound(A::AbstractMatrix{<:Real}, eps_max::Real, weighted::Bool, directed::Bool)

    n = size(A, 1)

    # =====================================================================================================================================================================
    # SIMPLE GRAPHS:

    if weighted == false && directed == false
        A = Matrix{Int8}(A)
        degree = vec(sum(A, dims=2)) # Vector con el grado de cada nodo: [k_1=10, k_2=15, k_3=7, k_4=3].
        nodes_ord = sortperm(degree, rev=true) # Vector con los índices de los nodos ordenados por grado decreciente: [índice 2, índice 1, índice 3, índice 4].
        # Permutamos la matrix para ordenarla por grado, así accedemos a las filas y columnas de mayor grado primero, lo que nos permite podar más rápido.
        Aw = Matrix{Int8}(A[nodes_ord, nodes_ord]) # Matriz de adyacencia ordenada por grado.
        degree_ord = degree[nodes_ord] # Vector con el grado de cada nodo ordenado por grado decreciente. [k_2=15, k_1=10, k_3=7, k_4=3].

        # Construimos el histograma de energías
        nbins = n * (n - 1) ÷ 4 + 1
        epsilon_bins = [4*m / (n * (n - 1)) for m in 0:nbins-1] # Vector con los bins de energía: [0, 4/(n*(n-1)), 8/(n*(n-1)), ..., 4*nbins/(n*(n-1))].
        cost_max = floor(Int, eps_max * n * (n - 1) + 1e-10)
        bin_max  = (cost_max ÷ 4) + 1 

        global_cand = collect(1:n) # Vector con los nodos reindexados por grado decreciente.

        # Para cada posición k, precomputamos el orden de los candidatos v que minimizan la diferencia de grado con k.
        node_cand = Vector{Vector{Int}}(undef, n)
        @inbounds for k in 1:n
            node_cand[k] = sortperm(abs.(degree_ord[k] .- degree_ord)) # Para cada nodo k, obtenemos los candidatos v ordenados por la diferencia de grado con k. Para el nodo 3 sería [3, 1, 4, 2]
        end

        # Inicializamos el Branch and Bound mirando todas las combinaciones posibles permutando als etiquetas de los dos nodos con mayor grado. 
        # Esto nos da una cota inicial del coste máximo que permite podar muchas ramas y paralelizar aquellas que tienen potencial. 

        pre_prunned = 0
        spawn_pairs = Tuple{Int, Int, Int, Int}[] # (v1, v2, partial_adjacency_cost, partial_degree_cost) que se van a evaluar en paralelo.
        for v1 in 1:n
            r1 = abs(degree_ord[1] - degree_ord[v1])
            if r1 > cost_max
                pre_prunned += 1
                continue
            end
            for v2 in 1:n
                v2 == v1 && continue
                r2 = abs(degree_ord[2] - degree_ord[v2])
                if r1 + r2 > cost_max
                    pre_prunned += 1
                    continue
                end
                # Calculamos el coste incremental por haber asignado la etiqueta v1 al nodo 1 y la etiqueta v2 al nodo 2.
                cost_A = 0
                if Aw[1, 2] != Aw[v1, v2]
                    cost_A += 2
                end
                if cost_A > cost_max
                    pre_prunned += 1
                    continue
                end
                push!(spawn_pairs, (v1, v2, cost_A, r1 + r2))
            end
        end

        println("$pre_prunned Pre-prunned branches of $(n*(n-1))")
        n_tasks = length(spawn_pairs)
        task_order = sortperm(spawn_pairs, by = p -> (p[3], p[4])) 

        # Paralelizamos el proceso por las ramas que no se han podado en la primera iteración. 
        T = Threads.nthreads()
        println("=" ^ 50)
        println("\n Spawning $n_tasks tasks across $T threads")
        println("=" ^ 50)

        hist_t = [zeros(Int, nbins) for _ in 1:T]
        perm_prunned_t = [Ref(0) for _ in 1:T]
        perm_complete_t = [Ref(0) for _ in 1:T]
        first_eps_t = [fill(typemax(Float64), n, n) for _ in 1:T]

        free_buf = Channel{Int}(T)
        for t in 1:T
            put!(free_buf, t)
        end


        # Bucle principal de ejecución del Branch and Bound. Cada hilo toma un par de nodos (v1, v2) y ejecuta la función recursiva para encontrar todas las permutaciones que cumplen con la cota de energía.
        time_taken = @elapsed begin
            Threads.@threads :dynamic for ii in 1:n_tasks
            idx = task_order[ii]
            v1, v2, cost_A, cost_k = spawn_pairs[idx]
            bid = take!(free_buf)
            try 
                pi_vec_l = Vector{Int}(undef, n)
                used_l = falses(n)
                pi_vec_l[1] = v1; used_l[v1] = true
                pi_vec_l[2] = v2; used_l[v2] = true
                recursive_simple!(Aw, degree_ord, node_cand, cost_max, n, pi_vec_l, used_l, 3, hist_t[bid], perm_complete_t[bid], perm_prunned_t[bid], first_eps_t[bid], cost_A, cost_k, global_cand)
            finally
                put!(free_buf, bid)
            end
        end
        end

        # Sumamos los resultados de cada hilo
        hist = zeros(Int, nbins)
        perm_prunned = 0
        perm_complete = 0
        first_eps = fill(typemax(Float64), n, n)

        @inbounds for t in 1:T
            hist .+= hist_t[t]
            perm_prunned += perm_prunned_t[t][]
            perm_complete += perm_complete_t[t][]
            for j in 1:n
                for i in 1:j-1
                    if first_eps_t[t][i,j] < first_eps[i,j]
                        first_eps[i,j] = first_eps_t[t][i,j]
                    end
                end
            end    
        end
        aut_eps = cumsum(hist)
        perm_prunned += pre_prunned

        # Finalmente, reindexamos de nuevo los índices de los nodos a su original. 
        first_eps_0 = fill(typemax(Float64), n, n)
        @inbounds for j in 2:n
            for i in 1:j-1
                b = first_eps[i,j]
                if b < typemax(Float64)
                    i_0, j_0 = nodes_ord[i] < nodes_ord[j] ? (nodes_ord[i], nodes_ord[j]) : (nodes_ord[j], nodes_ord[i])
                    if b < first_eps_0[i_0, j_0]
                        first_eps_0[i_0, j_0] = b
                    end
                end
            end
        end

        orbit = orbits(first_eps_0, epsilon_bins)


        println("\nTotal complete permutations: $perm_complete")
        println("Total prunned permutations: $perm_prunned")
        println("Elapsed time: $(round(time_taken, digits=2)) seconds")

        return epsilon_bins, aut_eps, orbit
    end

    if directed == true && weighted == false
        A = Matrix{Int8}(A)
        degree = vec(sum(A, dims=2)) # Vector con el out_deg de cada nodo: [k_1=10, k_2=15, k_3=7, k_4=3].
        nodes_ord = sortperm(degree, rev=true) # Vector con los índices de los nodos ordenados por out_degree decreciente: [índice 2, índice 1, índice 3, índice 4].
        # Permutamos la matrix para ordenarla por grado, así accedemos a las filas y columnas de mayor grado primero, lo que nos permite podar más rápido.
        Aw = Matrix{Int8}(A[nodes_ord, nodes_ord]) # Matriz de adyacencia ordenada por grado.
        degree_ord = degree[nodes_ord] # Vector con el grado de cada nodo ordenado por grado decreciente. [k_2=15, k_1=10, k_3=7, k_4=3].

        # Construimos el histograma de energías
        nbins = n * (n - 1) ÷ 2 + 1
        epsilon_bins = [2*m / (n * (n - 1)) for m in 0:nbins-1] # Vector con los bins de energía: [0, 2/(n*(n-1)), 4/(n*(n-1)), ..., 4*nbins/(n*(n-1))].
        cost_max = floor(Int, eps_max * n * (n - 1) + 1e-10)
        bin_max  = (cost_max ÷ 2) + 1 

        global_cand = collect(1:n) # Vector con los nodos reindexados por grado decreciente.

        # Para cada posición k, precomputamos el orden de los candidatos v que minimizan la diferencia de grado con k.
        node_cand = Vector{Vector{Int}}(undef, n)
        @inbounds for k in 1:n
            node_cand[k] = sortperm(abs.(degree_ord[k] .- degree_ord)) # Para cada nodo k, obtenemos los candidatos v ordenados por la diferencia de grado con k. Para el nodo 3 sería [3, 1, 4, 2]
        end

        # Inicializamos el Branch and Bound mirando todas las combinaciones posibles permutando als etiquetas de los dos nodos con mayor grado. 
        # Esto nos da una cota inicial del coste máximo que permite podar muchas ramas y paralelizar aquellas que tienen potencial. 

        pre_prunned = 0
        spawn_pairs = Tuple{Int, Int, Int, Int}[] # (v1, v2, partial_adjacency_cost, partial_degree_cost) que se van a evaluar en paralelo.
        for v1 in 1:n
            r1 = abs(degree_ord[1] - degree_ord[v1])
            if r1 > cost_max
                pre_prunned += 1
                continue
            end
            for v2 in 1:n
                v2 == v1 && continue
                r2 = abs(degree_ord[2] - degree_ord[v2])
                if r1 + r2 > cost_max
                    pre_prunned += 1
                    continue
                end
                # Calculamos el coste incremental por haber asignado la etiqueta v1 al nodo 1 y la etiqueta v2 al nodo 2.
                cost_A = 0
                # Dirección 1
                if Aw[1, 2] != Aw[v1, v2]
                    cost_A += 1
                end
                # Dirección 2
                if Aw[2,1] != Aw[v2, v1]
                    cost_A += 1
                end
                if cost_A > cost_max
                    pre_prunned += 1
                    continue
                end
                push!(spawn_pairs, (v1, v2, cost_A, r1 + r2))
            end
        end

        println("$pre_prunned Pre-prunned branches of $(n*(n-1))")
        n_tasks = length(spawn_pairs)
        task_order = sortperm(spawn_pairs, by = p -> (p[3], p[4])) 

        # Paralelizamos el proceso por las ramas que no se han podado en la primera iteración. 
        T = Threads.nthreads()
        println("=" ^ 50)
        println("\n Spawning $n_tasks tasks across $T threads")
        println("=" ^ 50)

        hist_t = [zeros(Int, nbins) for _ in 1:T]
        perm_prunned_t = [Ref(0) for _ in 1:T]
        perm_complete_t = [Ref(0) for _ in 1:T]
        first_eps_t = [fill(typemax(Float64), n, n) for _ in 1:T]

        free_buf = Channel{Int}(T)
        for t in 1:T
            put!(free_buf, t)
        end


        # Bucle principal de ejecución del Branch and Bound. Cada hilo toma un par de nodos (v1, v2) y ejecuta la función recursiva para encontrar todas las permutaciones que cumplen con la cota de energía.
        time_taken = @elapsed begin
            Threads.@threads :dynamic for ii in 1:n_tasks
            idx = task_order[ii]
            v1, v2, cost_A, cost_k = spawn_pairs[idx]
            bid = take!(free_buf)
            try 
                pi_vec_l = Vector{Int}(undef, n)
                used_l = falses(n)
                pi_vec_l[1] = v1; used_l[v1] = true
                pi_vec_l[2] = v2; used_l[v2] = true
                recursive_directed!(Aw, degree_ord, node_cand, cost_max, n, pi_vec_l, used_l, 3, hist_t[bid], perm_complete_t[bid], perm_prunned_t[bid], first_eps_t[bid], cost_A, cost_k, global_cand)
            finally
                put!(free_buf, bid)
            end
        end
        end

        # Sumamos los resultados de cada hilo
        hist = zeros(Int, nbins)
        perm_prunned = 0
        perm_complete = 0
        first_eps = fill(typemax(Float64), n, n)

        @inbounds for t in 1:T
            hist .+= hist_t[t]
            perm_prunned += perm_prunned_t[t][]
            perm_complete += perm_complete_t[t][]
            for j in 1:n
                for i in 1:j-1
                    if first_eps_t[t][i,j] < first_eps[i,j]
                        first_eps[i,j] = first_eps_t[t][i,j]
                    end
                end
            end    
        end
        aut_eps = cumsum(hist)
        perm_prunned += pre_prunned

        # Finalmente, reindexamos de nuevo los índices de los nodos a su original. 
        first_eps_0 = fill(typemax(Float64), n, n)
        @inbounds for j in 2:n
            for i in 1:j-1
                b = first_eps[i,j]
                if b < typemax(Float64)
                    i_0, j_0 = nodes_ord[i] < nodes_ord[j] ? (nodes_ord[i], nodes_ord[j]) : (nodes_ord[j], nodes_ord[i])
                    if b < first_eps_0[i_0, j_0]
                        first_eps_0[i_0, j_0] = b
                    end
                end
            end
        end

        orbit = orbits(first_eps_0, epsilon_bins)


        println("\nTotal complete permutations: $perm_complete")
        println("Total prunned permutations: $perm_prunned")
        println("Elapsed time: $(round(time_taken, digits=2)) seconds")

        return epsilon_bins, aut_eps, orbit
    end

    if directed == false && weighted == true
        strength = Float64.(vec(sum(A, dims=2))) # Vector con las strengths

        nodes_ord = sortperm(strength, rev=true) # Vector con los índices de los nodos ordenados por strength
        W = Matrix{Float64}(A[nodes_ord, nodes_ord]) # Matriz de adyacencia permutada ordenada con nodos de mayor a menor strength

        strength_ord = strength[nodes_ord]

        sorted_rows =[sort(W[i, :], rev=true) for i in 1:n] # Vector con los vectores de pesos de cada nodos ordenados. 

        cost_max = Float64(eps_max * n * (n - 1))

        # Para ordenar por candidato global usamos la strength, pues luego el coste mínimo de lo que queda por asignar lo obtenemos usando la strength, y no el vector de pesos ordenado. 
        global_cand = collect(1:n)

        # Para los candidatos que probamos en cada k, sí que usamos el vector strength, así que evaluamos para cada uno de ellos la lista ordenada que minimiza la diferencia entre el vector de pesos ordenados de k y su posible imagen 
        node_cand = Vector{Vector{Int}}(undef, n)
        for k in 1:n
            cost_w = [ordered_strength_row(sorted_rows, k, v) for v in 1:n]
            node_cand[k] = sortperm(cost_w)
        end

        # La lógica que sigue es completamente análoga al caso unweighted
        pre_prunned = 0
        spawn_pairs = Tuple{Int, Int, Float64, Float64}[]
        for v1 in 1:n 
            r1 = ordered_strength_row(sorted_rows, 1, v1)
            if r1 > cost_max
                pre_prunned += 1
                continue
            end
            for v2 in 1:n
                v2 == v1 && continue
                r2 = ordered_strength_row(sorted_rows, 2, v2)
                if r1 + r2 > cost_max
                    pre_prunned += 1
                    continue
                end
                d = W[1,2] - W[v1, v2]
                cost_A = 2 * d * d
                if cost_A > cost_max
                    pre_prunned += 1
                    continue
                end
                push!(spawn_pairs, (v1, v2, cost_A, r1 + r2))
            end
        end
        println("$pre_prunned Pre-prunned branches of $(n*(n-1))")
        n_tasks = length(spawn_pairs)
        task_order = sortperm(spawn_pairs, by = p -> (p[3], p[4]))

        T = Threads.nthreads()
        println("=" ^ 50)
        println("\n Spawning $n_tasks tasks across $T threads")
        println("=" ^ 50)

        energies_t = [Float64[] for _ in 1:T]
        perm_prunned_t = [Ref(0) for _ in 1:T]
        perm_complete_t = [Ref(0) for _ in 1:T]
        first_eps_t = [fill(Inf, n, n) for _ in 1:T]

        free_buf = Channel{Int}(T)
        for t in 1:T
            put!(free_buf, t)
        end

        # Main loop para ejecutar la función recursiva

        time_taken = @elapsed begin
            Threads.@threads :dynamic for ii in 1:n_tasks
            idx = task_order[ii]
            v1, v2, cost_A, cost_w = spawn_pairs[idx]
            bid = take!(free_buf)
            try 
                pi_vec_l = Vector{Int}(undef, n)
                used_l = falses(n)
                pi_vec_l[1] = v1; used_l[v1] = true
                pi_vec_l[2] = v2; used_l[v2] = true
                recursive_weighted(W, strength_ord, sorted_rows, node_cand, cost_max, n, pi_vec_l, used_l, 3, energies_t[bid], perm_complete_t[bid], perm_prunned_t[bid], first_eps_t[bid], cost_A, cost_w, global_cand)
            finally
                put!(free_buf, bid)
            end
        end
        end
    

        energies =  Float64[]
        perm_prunned = 0
        perm_complete = 0
        first_eps = fill(typemax(Float64), n, n)

        @inbounds for t in 1:T
            append!(energies, energies_t[t])
            perm_prunned += perm_prunned_t[t][]
            perm_complete += perm_complete_t[t][]
            for j in 1:n
                for i in 1:j-1
                    if first_eps_t[t][i,j] < first_eps[i,j]
                        first_eps[i,j] = first_eps_t[t][i,j]
                    end
                end
            end
        end
        perm_prunned += pre_prunned
        sort!(energies)

        epsilon_bins = Float64[]
        aut_eps = Int[]
        running = 0
        N = length(energies)
        i = 1
        while i <= N
            e = energies[i]
            j = i
            while j <= N && energies[j] == e
                j += 1
            end

            running += (j-i)
            push!(epsilon_bins, e)
            push!(aut_eps, running)
            i = j
        end

        first_eps_0 = fill(Inf, n, n)
        @inbounds for j in 2:n
            for i in 1:j-1
                e = first_eps[i,j]
                if e < Inf
                    i_0, j_0 = nodes_ord[i] < nodes_ord[j] ? (nodes_ord[i], nodes_ord[j]) : (nodes_ord[j], nodes_ord[i])
                    if e < first_eps_0[i_0, j_0]
                        first_eps_0[i_0, j_0] = e
                    end
                end
            end
        end

        orbit = orbits(first_eps_0, epsilon_bins)
        println("\nTotal complete permutations: $perm_complete")
        println("Total prunned permutations: $perm_prunned")
        println("Elapsed time: $(round(time_taken, digits=2)) seconds")

        return epsilon_bins, aut_eps, orbit

    end

    if directed == true && weighted == true
        strength = Float64.(vec(sum(A, dims=2))) # Vector con las out-strengths

        nodes_ord = sortperm(strength, rev=true) # Vector con los índices de los nodos ordenados por out-strength
        W = Matrix{Float64}(A[nodes_ord, nodes_ord]) # Matriz de adyacencia permutada ordenada con nodos de mayor a menor out-strength

        strength_ord = strength[nodes_ord]

        sorted_rows =[sort(W[i, :], rev=true) for i in 1:n] # Vector con los vectores de pesos de cada nodos ordenados. 

        cost_max = Float64(eps_max * n * (n - 1))

        # Para ordenar por candidato global usamos la out-strength, pues luego el coste mínimo de lo que queda por asignar lo obtenemos usando la strength, y no el vector de pesos ordenado. 
        global_cand = collect(1:n)

        # Para los candidatos que probamos en cada k, sí que usamos el vector out-strength, así que evaluamos para cada uno de ellos la lista ordenada que minimiza la diferencia entre el vector de pesos ordenados de k y su posible imagen 
        node_cand = Vector{Vector{Int}}(undef, n)
        for k in 1:n
            cost_w = [ordered_strength_row(sorted_rows, k, v) for v in 1:n]
            node_cand[k] = sortperm(cost_w)
        end

        # La lógica que sigue es completamente análoga al caso weigted undirected
        pre_prunned = 0
        spawn_pairs = Tuple{Int, Int, Float64, Float64}[]
        for v1 in 1:n 
            r1 = ordered_strength_row(sorted_rows, 1, v1)
            if r1 > cost_max
                pre_prunned += 1
                continue
            end
            for v2 in 1:n
                v2 == v1 && continue
                r2 = ordered_strength_row(sorted_rows, 2, v2)
                if r1 + r2 > cost_max
                    pre_prunned += 1
                    continue
                end
                # Dirección 1
                d_1 = W[1,2] - W[v1, v2]
                # Dirección 2
                d_2 = W[2,1] - W[v2, v1]

                cost_A = d_1^2 + d_2^2
                if cost_A > cost_max
                    pre_prunned += 1
                    continue
                end
                push!(spawn_pairs, (v1, v2, cost_A, r1 + r2))
            end
        end
        println("$pre_prunned Pre-prunned branches of $(n*(n-1))")
        n_tasks = length(spawn_pairs)
        task_order = sortperm(spawn_pairs, by = p -> (p[3], p[4]))

        T = Threads.nthreads()
        println("=" ^ 50)
        println("\n Spawning $n_tasks tasks across $T threads")
        println("=" ^ 50)

        energies_t = [Float64[] for _ in 1:T]
        perm_prunned_t = [Ref(0) for _ in 1:T]
        perm_complete_t = [Ref(0) for _ in 1:T]
        first_eps_t = [fill(Inf, n, n) for _ in 1:T]

        free_buf = Channel{Int}(T)
        for t in 1:T
            put!(free_buf, t)
        end

        # Main loop para ejecutar la función recursiva

        time_taken = @elapsed begin
            Threads.@threads :dynamic for ii in 1:n_tasks
            idx = task_order[ii]
            v1, v2, cost_A, cost_w = spawn_pairs[idx]
            bid = take!(free_buf)
            try 
                pi_vec_l = Vector{Int}(undef, n)
                used_l = falses(n)
                pi_vec_l[1] = v1; used_l[v1] = true
                pi_vec_l[2] = v2; used_l[v2] = true
                recursive_weighted_directed(W, strength_ord, sorted_rows, node_cand, cost_max, n, pi_vec_l, used_l, 3, energies_t[bid], perm_complete_t[bid], perm_prunned_t[bid], first_eps_t[bid], cost_A, cost_w, global_cand)
            finally
                put!(free_buf, bid)
            end
        end
        end
    
    

        energies =  Float64[]
        perm_prunned = 0
        perm_complete = 0
        first_eps = fill(typemax(Float64), n, n)

        @inbounds for t in 1:T
            append!(energies, energies_t[t])
            perm_prunned += perm_prunned_t[t][]
            perm_complete += perm_complete_t[t][]
            for j in 1:n
                for i in 1:j-1
                    if first_eps_t[t][i,j] < first_eps[i,j]
                        first_eps[i,j] = first_eps_t[t][i,j]
                    end
                end
            end
        end
        perm_prunned += pre_prunned
        sort!(energies)

        epsilon_bins = Float64[]
        aut_eps = Int[]
        running = 0
        N = length(energies)
        i = 1
        while i <= N
            e = energies[i]
            j = i
            while j <= N && energies[j] == e
                j += 1
            end

            running += (j-i)
            push!(epsilon_bins, e)
            push!(aut_eps, running)
            i = j
        end

        first_eps_0 = fill(Inf, n, n)
        @inbounds for j in 2:n
            for i in 1:j-1
                e = first_eps[i,j]
                if e < Inf
                    i_0, j_0 = nodes_ord[i] < nodes_ord[j] ? (nodes_ord[i], nodes_ord[j]) : (nodes_ord[j], nodes_ord[i])
                    if e < first_eps_0[i_0, j_0]
                        first_eps_0[i_0, j_0] = e
                    end
                end
            end
        end

        orbit = orbits(first_eps_0, epsilon_bins)
        println("\nTotal complete permutations: $perm_complete")
        println("Total prunned permutations: $perm_prunned")
        println("Elapsed time: $(round(time_taken, digits=2)) seconds")

        return epsilon_bins, aut_eps, orbit

    end

end





        
        




