# Grafo dirigido en formato CSR (Compressed Sparse Row).
#
# Los arcos que salen de u ocupan las posiciones offsets[u]:offsets[u+1]-1
# de los arreglos `destinos` y `pesos`. Se usan índices Int32 para reducir
# memoria y mejorar la localidad de caché (alcanza para m < 2^31 arcos).

struct GrafoCSR{W<:Real}
    n::Int32
    offsets::Vector{Int32}   # longitud n+1
    destinos::Vector{Int32}  # longitud m
    pesos::Vector{W}         # longitud m
end

nv(g::GrafoCSR) = Int(g.n)
ne(g::GrafoCSR) = length(g.destinos)
Base.eltype(::GrafoCSR{W}) where {W} = W

"""
    GrafoCSR(n, origenes, destinos, pesos)

Construye el grafo a partir de una lista de arcos (u → v, peso).
Admite arcos paralelos y lazos. Los pesos deben ser no negativos.
"""
function GrafoCSR(n::Integer, orig::AbstractVector{<:Integer},
                  dest::AbstractVector{<:Integer}, pesos::AbstractVector{W}) where {W<:Real}
    m = length(orig)
    length(dest) == m == length(pesos) || throw(ArgumentError("longitudes distintas"))
    m < typemax(Int32) || throw(ArgumentError("demasiados arcos para índices Int32"))
    n < typemax(Int32) || throw(ArgumentError("demasiados vértices para índices Int32"))

    grado = zeros(Int32, n)
    @inbounds for i in 1:m
        u, v = orig[i], dest[i]
        (1 <= u <= n && 1 <= v <= n) || throw(ArgumentError("arco $i fuera de rango: $u → $v"))
        pesos[i] >= 0 || throw(ArgumentError("peso negativo en el arco $i"))
        grado[u] += 1
    end

    offsets = Vector{Int32}(undef, n + 1)
    offsets[1] = 1
    @inbounds for u in 1:n
        offsets[u+1] = offsets[u] + grado[u]
    end

    siguiente = offsets[1:n]          # próxima posición libre de cada vértice
    destinos = Vector{Int32}(undef, m)
    ps = Vector{W}(undef, m)
    @inbounds for i in 1:m
        u = orig[i]
        k = siguiente[u]
        destinos[k] = dest[i]
        ps[k] = pesos[i]
        siguiente[u] = k + 1
    end
    return GrafoCSR{W}(Int32(n), offsets, destinos, ps)
end

"Rango de posiciones de los arcos que salen de `u`."
@inline vecinos(g::GrafoCSR, u::Integer) = @inbounds g.offsets[u]:(g.offsets[u+1]-1)

function Base.show(io::IO, g::GrafoCSR{W}) where {W}
    print(io, "GrafoCSR{$W}(n = $(nv(g)), m = $(ne(g)))")
end

"Memoria aproximada del grafo en bytes."
memoria(g::GrafoCSR) = sizeof(g.offsets) + sizeof(g.destinos) + sizeof(g.pesos)
