# BMSSP (Duan, Mao, Mao, Shu y Yin, STOC 2025): versión de peor caso.
#
# Port a Julia de la implementación de referencia de Castro y Clementino
# (github.com/lcs147/bmssp, include/bmssp-worst-case.hpp, licencia MIT),
# sin la transformación a grado constante (igual que BMSSP-WC en su estudio).
#
# Diferencias con el C++ original, todas de estructura de datos y no de algoritmo:
#  - Las listas de bloques y de elementos de la cola D (Lemma 3.3) se guardan
#    en arreglos indexados (por vértice y por bloque) en vez de std::list.
#  - El conjunto ordenado de cotas superiores (std::set en C++) es un arreglo
#    ordenado con búsqueda binaria: búsqueda O(log b), inserción O(b), con
#    b = cantidad de bloques de D1.
#  - La selección del k-ésimo usa partialsort! de Julia (quickselect, lineal en
#    promedio) en vez de median-of-ninthers.

# Distancia única (Assumption 2.1): (distancia, largo del camino, vértice, predecesor),
# comparada lexicográficamente.
const DistU{T} = Tuple{T,Int32,Int32,Int32}

@inline sanear(w::T) where {T<:AbstractFloat} = round(w * T(1e10)) * T(1e-10)
@inline sanear(w::Integer) = w

# -------------------------------------------------------------------------
# Cola D del Lemma 3.3 (batchPQ en el C++)
# -------------------------------------------------------------------------

mutable struct ColaBloques{T}
    M::Int
    B::DistU{T}
    tam::Int
    epoca::Int32
    # Por vértice (cada vértice está a lo sumo una vez en D).
    marca::Vector{Int32}       # marca[v] == epoca ⇔ v ∈ D
    val::Vector{DistU{T}}
    eblk::Vector{Int32}        # bloque que contiene a v
    eant::Vector{Int32}
    esig::Vector{Int32}
    # Por bloque.
    bcab::Vector{Int32}
    bcola::Vector{Int32}
    btam::Vector{Int32}
    bant::Vector{Int32}
    bsig::Vector{Int32}
    bub::Vector{DistU{T}}
    bd0::Vector{Bool}
    nb::Int32                  # bloques usados (ids 1..nb)
    libres::Vector{Int32}
    d0::Int32                  # cabeza de la lista D0
    ubs::Vector{Tuple{DistU{T},Int32}}   # cotas de D1, ordenadas
    protegido::Int32           # bloque en construcción en batch_prepend!
    # Contadores.
    n_insert::Int
    n_pull::Int
    n_prepend::Int
    n_split::Int
    n_select::Int
end

function ColaBloques{T}(n::Integer) where {T}
    z = (zero(T), Int32(0), Int32(0), Int32(0))
    return ColaBloques{T}(0, z, 0, Int32(1),
        zeros(Int32, n), fill(z, n), zeros(Int32, n), zeros(Int32, n), zeros(Int32, n),
        Int32[], Int32[], Int32[], Int32[], Int32[], DistU{T}[], Bool[], Int32(0), Int32[],
        Int32(0), Tuple{DistU{T},Int32}[], Int32(0), 0, 0, 0, 0, 0)
end

@inline contiene(D::ColaBloques, v::Integer) = @inbounds D.marca[v] == D.epoca
Base.length(D::ColaBloques) = D.tam

function nuevo_bloque!(D::ColaBloques{T}, esd0::Bool) where {T}
    if !isempty(D.libres)
        b = pop!(D.libres)
    elseif D.nb < length(D.bcab)
        D.nb += 1
        b = D.nb
    else
        D.nb += 1
        b = D.nb
        push!(D.bcab, 0); push!(D.bcola, 0); push!(D.btam, 0)
        push!(D.bant, 0); push!(D.bsig, 0); push!(D.bub, D.B); push!(D.bd0, false)
    end
    @inbounds begin
        D.bcab[b] = 0; D.bcola[b] = 0; D.btam[b] = 0
        D.bant[b] = 0; D.bsig[b] = 0; D.bd0[b] = esd0
    end
    return b
end

@inline function agregar_elem!(D::ColaBloques, b::Int32, v::Int32)
    @inbounds begin
        D.eblk[v] = b
        c = D.bcola[b]
        D.eant[v] = c
        D.esig[v] = 0
        if c != 0
            D.esig[c] = v
        else
            D.bcab[b] = v
        end
        D.bcola[b] = v
        D.btam[b] += 1
    end
    return nothing
end

@inline function quitar_elem!(D::ColaBloques, v::Int32)
    @inbounds begin
        b = D.eblk[v]
        p = D.eant[v]
        s = D.esig[v]
        if p != 0
            D.esig[p] = s
        else
            D.bcab[b] = s
        end
        if s != 0
            D.eant[s] = p
        else
            D.bcola[b] = p
        end
        D.btam[b] -= 1
    end
    return nothing
end

# Saca el bloque b de su lista (D0 o D1) y lo libera.
function quitar_bloque!(D::ColaBloques, b::Int32)
    @inbounds begin
        p = D.bant[b]
        s = D.bsig[b]
        if p != 0
            D.bsig[p] = s
        elseif D.bd0[b]
            D.d0 = s
        end
        s != 0 && (D.bant[s] = p)
    end
    push!(D.libres, b)
    return nothing
end

function inicializar!(D::ColaBloques{T}, M::Integer, B::DistU{T}) where {T}
    D.M = M
    D.B = B
    D.tam = 0
    D.epoca += 1
    D.nb = 0
    empty!(D.libres)
    D.d0 = 0
    b = nuevo_bloque!(D, false)
    @inbounds D.bub[b] = B
    empty!(D.ubs)
    push!(D.ubs, (B, b))
    D.protegido = 0
    return D
end

@inline function _pos_ub(D::ColaBloques, b::Int32)
    i = searchsortedfirst(D.ubs, (@inbounds(D.bub[b]), b))
    return i
end

function borrar!(D::ColaBloques{T}, v::Int32) where {T}
    @inbounds b = D.eblk[v]
    quitar_elem!(D, v)
    @inbounds if D.btam[b] == 0 && b != D.protegido
        if D.bd0[b]
            quitar_bloque!(D, b)
        elseif D.bub[b] != D.B
            deleteat!(D.ubs, _pos_ub(D, b))
            quitar_bloque!(D, b)
        end
    end
    @inbounds D.marca[v] = D.epoca - 1
    D.tam -= 1
    return nothing
end

eliminar!(D::ColaBloques, v::Integer) = (contiene(D, v) && borrar!(D, Int32(v)); nothing)

function _kesimo!(D::ColaBloques{T}, xs::Vector{DistU{T}}, k::Integer) where {T}
    D.n_select += 1
    return partialsort!(xs, k + 1)       # k contado desde 0, como en el C++
end

function insertar!(D::ColaBloques{T}, x::DistU{T}) where {T}
    D.n_insert += 1
    a = x[3]
    if contiene(D, a)
        @inbounds if D.val[a] > x
            borrar!(D, a)
        else
            return nothing
        end
    end
    i = searchsortedfirst(D.ubs, (x, Int32(0)))
    i > length(D.ubs) && (i = length(D.ubs))
    @inbounds b = D.ubs[i][2]
    agregar_elem!(D, b, a)
    @inbounds D.val[a] = x
    @inbounds D.marca[a] = D.epoca
    D.tam += 1
    @inbounds D.btam[b] > D.M && dividir!(D, b)
    return nothing
end

function dividir!(D::ColaBloques{T}, b::Int32) where {T}
    D.n_split += 1
    sz = Int(@inbounds D.btam[b])
    xs = Vector{DistU{T}}(undef, sz)
    v = @inbounds D.bcab[b]
    i = 0
    @inbounds while v != 0
        i += 1
        xs[i] = D.val[v]
        v = D.esig[v]
    end
    med = _kesimo!(D, xs, sz ÷ 2)

    nb = nuevo_bloque!(D, false)
    @inbounds begin                      # nb va inmediatamente después de b en D1
        s = D.bsig[b]
        D.bsig[b] = nb
        D.bant[nb] = b
        D.bsig[nb] = s
        s != 0 && (D.bant[s] = nb)
    end
    v = @inbounds D.bcab[b]
    @inbounds while v != 0
        sig = D.esig[v]
        if D.val[v] >= med
            quitar_elem!(D, v)
            agregar_elem!(D, nb, v)
        end
        v = sig
    end

    ub1 = (med[1], med[2], med[3], med[4] - Int32(1))
    ub2 = @inbounds D.bub[b]
    deleteat!(D.ubs, _pos_ub(D, b))
    @inbounds D.bub[b] = ub1
    @inbounds D.bub[nb] = ub2
    insert!(D.ubs, searchsortedfirst(D.ubs, (ub1, b)), (ub1, b))
    insert!(D.ubs, searchsortedfirst(D.ubs, (ub2, nb)), (ub2, nb))
    return nothing
end

function extraer!(D::ColaBloques{T}) where {T}
    D.n_pull += 1
    M = D.M
    s0 = Int32[]
    b = D.d0
    @inbounds while b != 0 && length(s0) <= M
        v = D.bcab[b]
        while v != 0
            push!(s0, v)
            v = D.esig[v]
        end
        b = D.bsig[b]
    end
    s1 = Int32[]
    b = @inbounds D.ubs[1][2]            # primer bloque de D1
    while b != 0 && length(s1) <= M
        @inbounds v = D.bcab[b]
        @inbounds while v != 0
            push!(s1, v)
            v = D.esig[v]
        end
        @inbounds b = D.bsig[b]
    end

    if length(s0) + length(s1) <= M
        ret = vcat(s0, s1)
        for v in ret
            borrar!(D, v)
        end
        return D.B, ret
    else
        todos = vcat(s0, s1)
        vals = DistU{T}[@inbounds(D.val[v]) for v in todos]
        med = _kesimo!(D, vals, M)
        ret = Int32[]
        sizehint!(ret, M)
        for v in todos
            if @inbounds(D.val[v]) < med
                push!(ret, v)
            end
        end
        for v in ret
            borrar!(D, v)
        end
        return med, ret
    end
end

function anteponer!(D::ColaBloques{T}, xs::Vector{DistU{T}}) where {T}
    D.n_prepend += 1
    _anteponer!(D, xs)
end

function _anteponer!(D::ColaBloques{T}, xs::Vector{DistU{T}}) where {T}
    sz = length(xs)
    sz == 0 && return nothing
    if sz <= D.M
        b = nuevo_bloque!(D, true)
        @inbounds begin                  # al frente de D0
            D.bsig[b] = D.d0
            D.bant[b] = 0
            D.d0 != 0 && (D.bant[D.d0] = b)
            D.d0 = b
        end
        D.protegido = b
        for x in xs
            a = x[3]
            if contiene(D, a)
                if @inbounds(D.val[a]) > x
                    borrar!(D, a)
                else
                    continue
                end
            end
            agregar_elem!(D, b, a)
            @inbounds D.val[a] = x
            @inbounds D.marca[a] = D.epoca
            D.tam += 1
        end
        D.protegido = 0
        @inbounds D.btam[b] == 0 && quitar_bloque!(D, b)
        return nothing
    end
    med = _kesimo!(D, copy(xs), sz ÷ 2)
    menores = DistU{T}[]
    mayores = DistU{T}[]
    for x in xs
        if x < med
            push!(menores, x)
        elseif x > med
            push!(mayores, x)
        end
    end
    push!(mayores, med)
    _anteponer!(D, mayores)
    _anteponer!(D, menores)
    return nothing
end

# -------------------------------------------------------------------------
# Algoritmo BMSSP
# -------------------------------------------------------------------------

"""
Contadores de una corrida de BMSSP.
"""
struct EstadisticasBMSSP
    llamadas::Int          # llamadas recursivas a BMSSP (incluye casos base)
    casos_base::Int
    findpivots::Int
    relajaciones::Int      # arcos examinados en total
    inserciones::Int       # Insert sobre las colas D
    extracciones::Int      # Pull
    anteposiciones::Int    # BatchPrepend
    divisiones::Int        # splits de bloques
    selecciones::Int       # selecciones del k-ésimo
end

mutable struct PreparadoBMSSP{W,T}
    n::Int
    offsets::Vector{Int32}
    destinos::Vector{Int32}
    pesos::Vector{W}
    k::Int
    t::Int
    l::Int
    oo::T
    d::Vector{T}
    pred::Vector{Int32}
    psz::Vector{Int32}
    raiz::Vector{Int32}
    tamarb::Vector{Int16}
    pvis::Vector{Int32}
    cpiv::Int32
    ultnivel::Vector{Int16}
    Ds::Vector{ColaBloques{T}}
    # contadores
    c_llamadas::Int
    c_base::Int
    c_fp::Int
    c_rel::Int
end

"""
    PreparadoBMSSP(g)

Prepara un grafo para BMSSP (fuera de la medición, como en Castro et al.):
elimina arcos paralelos quedándose con el de menor peso y reserva las
estructuras de todos los niveles de recursión.
"""
function PreparadoBMSSP(g::GrafoCSR{W}) where {W}
    T = tipo_dist(W)
    n = nv(g)
    # Sin arcos paralelos (se conserva el orden de primera aparición).
    orig = Int32[]; dest = Int32[]; ps = W[]
    sizehint!(orig, ne(g)); sizehint!(dest, ne(g)); sizehint!(ps, ne(g))
    ultimo = zeros(Int32, n)       # ultimo[v] = u si el arco u→v ya apareció
    pos = zeros(Int, n)
    for u in 1:n, k in vecinos(g, u)
        v = g.destinos[k]
        w = g.pesos[k]
        if ultimo[v] != u
            ultimo[v] = u
            push!(orig, u); push!(dest, v); push!(ps, w)
            pos[v] = length(ps)
        else
            ps[pos[v]] = min(ps[pos[v]], w)
        end
    end
    h = GrafoCSR(n, orig, dest, ps)

    lg = log2(max(n, 2))
    k = max(1, floor(Int, lg^(1 / 3)))
    t = max(1, floor(Int, lg^(2 / 3)))
    l = ceil(Int, lg / t)
    oo = T <: AbstractFloat ? floatmax(T) / 10 : typemax(T) ÷ 10
    Ds = [ColaBloques{T}(n) for _ in 1:l]
    return PreparadoBMSSP{W,T}(n, h.offsets, h.destinos, h.pesos, k, t, l, oo,
        fill(oo, n), collect(Int32(1):Int32(n)), zeros(Int32, n), zeros(Int32, n),
        zeros(Int16, n), fill(Int32(-1), n), Int32(0), fill(Int16(-1), n), Ds, 0, 0, 0, 0)
end

@inline function dist_u(P::PreparadoBMSSP{W,T}, u::Int32) where {W,T}
    @inbounds return (sanear(P.d[u]), P.psz[u], u, P.pred[u])
end
@inline function dist_u(P::PreparadoBMSSP{W,T}, u::Int32, v::Int32, w) where {W,T}
    @inbounds return (sanear(P.d[u] + T(w)), P.psz[u] + Int32(1), v, u)
end
@inline function actualizar!(P::PreparadoBMSSP{W,T}, u::Int32, v::Int32, w) where {W,T}
    @inbounds begin
        P.pred[v] = u
        P.d[v] = P.d[u] + T(w)
        P.psz[v] = P.psz[u] + Int32(1)
    end
end

# Algorithm 1
function find_pivots!(P::PreparadoBMSSP{W,T}, B::DistU{T}, S::Vector{Int32}) where {W,T}
    P.c_fp += 1
    P.cpiv += 1
    k = P.k
    vis = Int32[]
    sizehint!(vis, 2k * length(S))
    @inbounds for x in S
        push!(vis, x)
        P.pvis[x] = P.cpiv
        P.raiz[x] = x
        P.tamarb[x] = 0
    end
    activos = copy(S)
    for _ in 1:k
        nuevos = Int32[]
        sizehint!(nuevos, 4length(activos))
        @inbounds for u in activos
            for j in P.offsets[u]:(P.offsets[u+1]-1)
                v = P.destinos[j]
                w = P.pesos[j]
                P.c_rel += 1
                if dist_u(P, u, v, w) <= dist_u(P, v)
                    actualizar!(P, u, v, w)
                    if dist_u(P, v) < B
                        P.raiz[v] = P.raiz[u]
                        push!(nuevos, v)
                    end
                end
            end
        end
        @inbounds for x in nuevos
            if P.pvis[x] != P.cpiv
                P.pvis[x] = P.cpiv
                push!(vis, x)
            end
        end
        length(vis) > k * length(S) && return S, vis
        activos = nuevos
    end
    piv = Int32[]
    @inbounds for u in vis
        P.tamarb[P.raiz[u]] += 1
    end
    @inbounds for u in S
        P.tamarb[u] >= k && push!(piv, u)
    end
    return piv, vis
end

# Algorithm 2
function caso_base!(P::PreparadoBMSSP{W,T}, B::DistU{T}, x::Int32) where {W,T}
    P.c_base += 1
    k = P.k
    completos = Int32[]
    sizehint!(completos, k + 1)
    h = HeapDario{2,DistU{T}}(16)
    push!(h, dist_u(P, x), x)
    @inbounds while !isempty(h) && length(completos) < k + 1
        du, u = popmin!(h)
        du > dist_u(P, u) && continue
        push!(completos, u)
        for j in P.offsets[u]:(P.offsets[u+1]-1)
            v = P.destinos[j]
            w = P.pesos[j]
            P.c_rel += 1
            nd = dist_u(P, u, v, w)
            if nd <= dist_u(P, v) && nd < B
                actualizar!(P, u, v, w)
                push!(h, nd, v)
            end
        end
    end
    length(completos) <= k && return B, completos
    nB = dist_u(P, completos[end])
    pop!(completos)
    return nB, completos
end

# Algorithm 3
function bmssp_rec!(P::PreparadoBMSSP{W,T}, l::Int, B::DistU{T}, S::Vector{Int32}) where {W,T}
    P.c_llamadas += 1
    l == 0 && return caso_base!(P, B, S[1])

    piv, vis_bf = find_pivots!(P, B, S)
    t = P.t
    tam_lote = 1 << ((l - 1) * t)
    D = P.Ds[l]
    inicializar!(D, tam_lote, B)
    for p in piv
        insertar!(D, dist_u(P, p))
    end
    ult_B = B
    for p in piv
        ult_B = min(ult_B, dist_u(P, p))
    end

    completos = Int32[]
    cuota = P.k * (1 << (l * t))
    lv = Int16(l)
    while length(completos) < cuota && length(D) > 0
        B_prueba, miniS = extraer!(D)
        B_compl, nuevos = bmssp_rec!(P, l - 1, B_prueba, miniS)
        append!(completos, nuevos)

        anteponibles = DistU{T}[]
        sizehint!(anteponibles, 5length(nuevos) + length(miniS))
        @inbounds for u in nuevos
            eliminar!(D, u)
            P.ultnivel[u] = lv
            for j in P.offsets[u]:(P.offsets[u+1]-1)
                v = P.destinos[j]
                w = P.pesos[j]
                P.c_rel += 1
                nd = dist_u(P, u, v, w)
                if nd <= dist_u(P, v)
                    actualizar!(P, u, v, w)
                    if B_prueba <= nd && nd < B
                        insertar!(D, nd)
                    elseif B_compl <= nd && nd < B_prueba
                        push!(anteponibles, nd)
                    end
                end
            end
        end
        for x in miniS
            dx = dist_u(P, x)
            B_compl <= dx && push!(anteponibles, dx)
        end
        anteponer!(D, anteponibles)
        ult_B = B_compl
    end
    B_ret = length(D) == 0 ? B : ult_B
    @inbounds for x in vis_bf
        if P.ultnivel[x] != lv && dist_u(P, x) < B_ret
            push!(completos, x)
        end
    end
    return B_ret, completos
end

"""
    bmssp!(P, s) -> (dist, estadisticas)

Distancias desde `s` con BMSSP-WC. `P` se prepara una vez por grafo con
`PreparadoBMSSP(g)`; cada llamada reinicia el estado. Los inalcanzables quedan
en `typemax` (Inf para pesos reales), igual que en `dijkstra`.
"""
function bmssp!(P::PreparadoBMSSP{W,T}, s::Integer) where {W,T}
    1 <= s <= P.n || throw(ArgumentError("origen $s fuera de rango"))
    fill!(P.d, P.oo)
    fill!(P.ultnivel, Int16(-1))
    fill!(P.pvis, Int32(-1))
    P.cpiv = 0
    @inbounds for i in 1:P.n
        P.pred[i] = i
    end
    P.c_llamadas = P.c_base = P.c_fp = P.c_rel = 0
    for D in P.Ds
        D.n_insert = D.n_pull = D.n_prepend = D.n_split = D.n_select = 0
    end
    s32 = Int32(s)
    P.d[s32] = zero(T)
    P.psz[s32] = 0
    infd = (sanear(P.oo), Int32(0), Int32(0), Int32(0))
    bmssp_rec!(P, P.l, infd, Int32[s32])

    dist = similar(P.d)
    @inbounds for i in eachindex(dist)
        dist[i] = P.d[i] >= P.oo ? typemax(T) : P.d[i]
    end
    est = EstadisticasBMSSP(P.c_llamadas, P.c_base, P.c_fp, P.c_rel,
        sum(D.n_insert for D in P.Ds), sum(D.n_pull for D in P.Ds),
        sum(D.n_prepend for D in P.Ds), sum(D.n_split for D in P.Ds),
        sum(D.n_select for D in P.Ds))
    return dist, est
end

"Atajo para una sola consulta (incluye la preparación)."
bmssp(g::GrafoCSR, s::Integer) = bmssp!(PreparadoBMSSP(g), s)
