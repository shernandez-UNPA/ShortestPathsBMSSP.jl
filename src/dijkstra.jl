# Variantes de Dijkstra (fase 1 del diseño experimental).
#
#   DJ_B    heap binario, borrado perezoso (réplica del baseline de Castro et al.)
#   DJ_Bdk  heap binario indexado, decrease-key explícito
#   DJ_4    heap 4-ario, borrado perezoso
#   DJ_8    heap 8-ario, borrado perezoso
#   DJ_P    pairing heap, decrease-key explícito
#   DJ_R    radix heap monótono (solo pesos enteros)

abstract type VarianteDijkstra end
struct DijkstraPerezoso{D} <: VarianteDijkstra end
struct DijkstraBinarioIndexado <: VarianteDijkstra end
struct DijkstraPairing <: VarianteDijkstra end
struct DijkstraRadix <: VarianteDijkstra end
struct DijkstraPerezosoPares{D} <: VarianteDijkstra end
struct DijkstraRadixPares <: VarianteDijkstra end

const DJ_B   = DijkstraPerezoso{2}()
const DJ_Bdk = DijkstraBinarioIndexado()
const DJ_4   = DijkstraPerezoso{4}()
const DJ_8   = DijkstraPerezoso{8}()
const DJ_P   = DijkstraPairing()
const DJ_R   = DijkstraRadix()
const DJ_Bp  = DijkstraPerezosoPares{2}()
const DJ_4p  = DijkstraPerezosoPares{4}()
const DJ_8p  = DijkstraPerezosoPares{8}()
const DJ_Rp  = DijkstraRadixPares()
const VARIANTES_DIJKSTRA = (DJ_B, DJ_Bdk, DJ_4, DJ_8, DJ_P, DJ_R)
"Variantes con clave y vértice juntos en memoria."
const VARIANTES_PARES = (DJ_Bp, DJ_4p, DJ_8p, DJ_Rp)

nombre(::DijkstraPerezoso{2}) = "DJ-B"
nombre(::DijkstraPerezoso{D}) where {D} = "DJ-$D"
nombre(::DijkstraBinarioIndexado) = "DJ-Bdk"
nombre(::DijkstraPairing) = "DJ-P"
nombre(::DijkstraRadix) = "DJ-R"
nombre(::DijkstraPerezosoPares{2}) = "DJ-Bp"
nombre(::DijkstraPerezosoPares{D}) where {D} = "DJ-$(D)p"
nombre(::DijkstraRadixPares) = "DJ-Rp"

"Si la variante admite grafos con pesos de tipo W."
admite(::VarianteDijkstra, ::Type{<:Real}) = true
admite(::DijkstraRadix, ::Type{W}) where {W<:Real} = W <: Integer
admite(::DijkstraRadixPares, ::Type{W}) where {W<:Real} = W <: Integer

"""
Contadores de operaciones de una corrida.

- `inserciones`: elementos insertados en la cola (incluye duplicados en las variantes perezosas).
- `extracciones`: extracciones del mínimo (incluye entradas obsoletas descartadas).
- `decrementos`: operaciones decrease-key (0 en las variantes perezosas).
- `relajaciones`: arcos examinados.
- `mejoras`: relajaciones que bajaron una distancia.
"""
struct Estadisticas
    inserciones::Int
    extracciones::Int
    decrementos::Int
    relajaciones::Int
    mejoras::Int
end

# Tipo de las distancias: Int64 para pesos enteros, Float64 para reales.
tipo_dist(::Type{<:Integer}) = Int64
tipo_dist(::Type{<:AbstractFloat}) = Float64

# Infinito = typemax (Inf para Float64). Nunca se suma a typemax: solo se
# relaja desde vértices extraídos, que tienen distancia finita.

"""
    dijkstra(g, s, variante = DJ_B) -> (dist, estadisticas)

Distancias desde `s` a todos los vértices. Los inalcanzables quedan en
`typemax` (Inf para pesos reales).
"""
dijkstra(g::GrafoCSR, s::Integer) = dijkstra(g, s, DJ_B)

function _validar(g::GrafoCSR, s::Integer)
    1 <= s <= nv(g) || throw(ArgumentError("origen $s fuera de rango"))
end

# --- Perezoso con heap d-ario ------------------------------------------------

function dijkstra(g::GrafoCSR{W}, s::Integer, ::DijkstraPerezoso{D}) where {W,D}
    _validar(g, s)
    T = tipo_dist(W)
    n = nv(g)
    dist = fill(typemax(T), n)
    dist[s] = zero(T)
    h = HeapDario{D,T}(max(16, n >> 2))
    push!(h, zero(T), Int32(s))
    ins, ext, rel, mej = 1, 0, 0, 0
    offsets, destinos, pesos = g.offsets, g.destinos, g.pesos
    @inbounds while !isempty(h)
        d, u = popmin!(h)
        ext += 1
        d > dist[u] && continue          # entrada obsoleta
        for k in offsets[u]:(offsets[u+1]-1)
            v = destinos[k]
            nd = d + T(pesos[k])
            rel += 1
            if nd < dist[v]
                dist[v] = nd
                push!(h, nd, v)
                ins += 1
                mej += 1
            end
        end
    end
    return dist, Estadisticas(ins, ext, 0, rel, mej)
end

# --- Binario indexado con decrease-key ----------------------------------------

function dijkstra(g::GrafoCSR{W}, s::Integer, ::DijkstraBinarioIndexado) where {W}
    _validar(g, s)
    T = tipo_dist(W)
    n = nv(g)
    dist = fill(typemax(T), n)
    dist[s] = zero(T)
    h = HeapBinarioIndexado(dist)
    insertar!(h, Int32(s))
    ins, ext, dec, rel, mej = 1, 0, 0, 0, 0
    offsets, destinos, pesos = g.offsets, g.destinos, g.pesos
    @inbounds while !isempty(h)
        u = popmin!(h)
        ext += 1
        d = dist[u]
        for k in offsets[u]:(offsets[u+1]-1)
            v = destinos[k]
            nd = d + T(pesos[k])
            rel += 1
            if nd < dist[v]
                # Con pesos no negativos, un vértice ya extraído nunca mejora:
                # si no está en el heap, es la primera vez que se lo alcanza.
                primera = dist[v] == typemax(T)
                dist[v] = nd
                mej += 1
                if primera
                    insertar!(h, v)
                    ins += 1
                else
                    decrementar!(h, v)
                    dec += 1
                end
            end
        end
    end
    return dist, Estadisticas(ins, ext, dec, rel, mej)
end

# --- Pairing heap con decrease-key --------------------------------------------

function dijkstra(g::GrafoCSR{W}, s::Integer, ::DijkstraPairing) where {W}
    _validar(g, s)
    T = tipo_dist(W)
    n = nv(g)
    dist = fill(typemax(T), n)
    dist[s] = zero(T)
    h = HeapPairing(dist)
    insertar!(h, Int32(s))
    ins, ext, dec, rel, mej = 1, 0, 0, 0, 0
    offsets, destinos, pesos = g.offsets, g.destinos, g.pesos
    @inbounds while !isempty(h)
        u = popmin!(h)
        ext += 1
        d = dist[u]
        for k in offsets[u]:(offsets[u+1]-1)
            v = destinos[k]
            nd = d + T(pesos[k])
            rel += 1
            if nd < dist[v]
                primera = dist[v] == typemax(T)
                dist[v] = nd
                mej += 1
                if primera
                    insertar!(h, v)
                    ins += 1
                else
                    decrementar!(h, v)
                    dec += 1
                end
            end
        end
    end
    return dist, Estadisticas(ins, ext, dec, rel, mej)
end

# --- Radix heap (solo pesos enteros) ------------------------------------------

function dijkstra(g::GrafoCSR{W}, s::Integer, ::DijkstraRadix) where {W<:Integer}
    _validar(g, s)
    n = nv(g)
    dist = fill(typemax(Int64), n)
    dist[s] = 0
    h = HeapRadix()
    push!(h, UInt64(0), Int32(s))
    ins, ext, rel, mej = 1, 0, 0, 0
    offsets, destinos, pesos = g.offsets, g.destinos, g.pesos
    @inbounds while !isempty(h)
        dk, u = popmin!(h)
        ext += 1
        d = Int64(dk)
        d > dist[u] && continue
        for k in offsets[u]:(offsets[u+1]-1)
            v = destinos[k]
            nd = d + Int64(pesos[k])
            rel += 1
            if nd < dist[v]
                dist[v] = nd
                push!(h, UInt64(nd), v)
                ins += 1
                mej += 1
            end
        end
    end
    return dist, Estadisticas(ins, ext, 0, rel, mej)
end

dijkstra(::GrafoCSR{W}, ::Integer, ::DijkstraRadix) where {W<:AbstractFloat} =
    throw(ArgumentError("DJ-R (radix heap) requiere pesos enteros"))

# --- Variantes con pares (mismo algoritmo que las perezosas) ------------------

function dijkstra(g::GrafoCSR{W}, s::Integer, ::DijkstraPerezosoPares{D}) where {W,D}
    _validar(g, s)
    T = tipo_dist(W)
    n = nv(g)
    dist = fill(typemax(T), n)
    dist[s] = zero(T)
    h = HeapDarioPares{D,T}(max(16, n >> 2))
    push!(h, zero(T), Int32(s))
    ins, ext, rel, mej = 1, 0, 0, 0
    offsets, destinos, pesos = g.offsets, g.destinos, g.pesos
    @inbounds while !isempty(h)
        d, u = popmin!(h)
        ext += 1
        d > dist[u] && continue
        for k in offsets[u]:(offsets[u+1]-1)
            v = destinos[k]
            nd = d + T(pesos[k])
            rel += 1
            if nd < dist[v]
                dist[v] = nd
                push!(h, nd, v)
                ins += 1
                mej += 1
            end
        end
    end
    return dist, Estadisticas(ins, ext, 0, rel, mej)
end

function dijkstra(g::GrafoCSR{W}, s::Integer, ::DijkstraRadixPares) where {W<:Integer}
    _validar(g, s)
    n = nv(g)
    dist = fill(typemax(Int64), n)
    dist[s] = 0
    h = HeapRadixPares()
    push!(h, UInt64(0), Int32(s))
    ins, ext, rel, mej = 1, 0, 0, 0
    offsets, destinos, pesos = g.offsets, g.destinos, g.pesos
    @inbounds while !isempty(h)
        dk, u = popmin!(h)
        ext += 1
        d = Int64(dk)
        d > dist[u] && continue
        for k in offsets[u]:(offsets[u+1]-1)
            v = destinos[k]
            nd = d + Int64(pesos[k])
            rel += 1
            if nd < dist[v]
                dist[v] = nd
                push!(h, UInt64(nd), v)
                ins += 1
                mej += 1
            end
        end
    end
    return dist, Estadisticas(ins, ext, 0, rel, mej)
end

dijkstra(::GrafoCSR{W}, ::Integer, ::DijkstraRadixPares) where {W<:AbstractFloat} =
    throw(ArgumentError("DJ-Rp (radix heap) requiere pesos enteros"))
