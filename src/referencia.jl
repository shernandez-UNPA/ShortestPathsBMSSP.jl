# Algoritmo de referencia para los tests de corrección.

"""
    bellman_ford(g, s) -> dist

Bellman-Ford en O(nm). Solo para grafos chicos: sirve como oráculo
independiente de cualquier cola de prioridad.
"""
function bellman_ford(g::GrafoCSR{W}, s::Integer) where {W}
    T = tipo_dist(W)
    n = nv(g)
    dist = fill(typemax(T), n)
    dist[s] = zero(T)
    for _ in 1:n
        cambio = false
        for u in 1:n
            du = dist[u]
            du == typemax(T) && continue
            for k in vecinos(g, u)
                v = g.destinos[k]
                nd = du + T(g.pesos[k])
                if nd < dist[v]
                    dist[v] = nd
                    cambio = true
                end
            end
        end
        cambio || break
    end
    return dist
end
