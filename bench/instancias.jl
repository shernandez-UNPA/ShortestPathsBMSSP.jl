# Instancias sintéticas compartidas por las fases 1 y 2 (mismas semillas).

function instancia(familia::AbstractString, k::Integer)
    n = 2^k
    if familia == "d3"
        return "D3", aleatorio_d3(n; semilla = k, pesos = :real)
    elseif familia == "d3int"
        return "D3int", aleatorio_d3(n; semilla = k, pesos = :entero)
    elseif familia == "h3"
        return "H3", aleatorio_h3(n; semilla = k, pesos = :real)
    elseif familia == "h3int"
        return "H3int", aleatorio_h3(n; semilla = k, pesos = :entero)
    elseif familia == "gridED" || familia == "gridR"
        # Rectangular como en Castro et al.: columnas = 4·filas, n ≈ 2^k.
        filas = max(1, round(Int, sqrt(n / 4)))
        pesos = familia == "gridED" ? :euclidea : :entero
        return familia, grilla(filas, 4filas; pesos)
    else
        error("familia desconocida: $familia")
    end
end

"""
    elegir_origenes(g, cantidad, semilla)

Sortea orígenes con `Xoshiro(semilla)` y descarta los que alcanzan menos de la
mitad de los vértices (en D3 hay vértices sin arcos salientes). Los orígenes
válidos coinciden con los de un sorteo sin filtro con la misma semilla.
"""
function elegir_origenes(g, cantidad::Integer, semilla::Integer)
    rng = Xoshiro(semilla)
    res = Int[]
    intentos = 0
    while length(res) < cantidad
        s = rand(rng, 1:nv(g))
        intentos += 1
        intentos > 100cantidad && error("no hay suficientes orígenes que alcancen la mitad del grafo")
        d = first(dijkstra(g, s, DJ_4))
        alcanzados = count(!=(typemax(eltype(d))), d)
        alcanzados >= nv(g) ÷ 2 && push!(res, s)
    end
    return res
end
