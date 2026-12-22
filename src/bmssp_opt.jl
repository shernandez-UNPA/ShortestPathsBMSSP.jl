# BM-Opt: el mismo algoritmo que BM-WC (bmssp.jl), con tres cambios de
# ingeniería sugeridos por el perfilado de la fase 3:
#
#  1. Estado por vértice junto: (d, largo del camino, predecesor) en una sola
#     tupla por vértice. Armar la distancia única lee una posición de memoria
#     en vez de tres.
#  2. Cola D con bloques contiguos: cada bloque es un Vector{Int32} y se borra
#     intercambiando con el último (el orden dentro de un bloque no importa).
#     Reemplaza las listas enlazadas de elementos.
#  3. Buffers reutilizados: los vectores de FindPivots, del caso base, de Pull
#     y de BatchPrepend se reservan una vez por nivel y se vacían en cada uso.
#
# Las distancias resultantes son idénticas a las de BM-WC (y a las de Dijkstra).

# -------------------------------------------------------------------------
# Cola D con bloques contiguos
# -------------------------------------------------------------------------

mutable struct ColaContigua{T}
    M::Int
    B::DistU{T}
    tam::Int
    epoca::Int32
    marca::Vector{Int32}
    val::Vector{DistU{T}}
    eblk::Vector{Int32}
    epos::Vector{Int32}
    belem::Vector{Vector{Int32}}
    bant::Vector{Int32}
    bsig::Vector{Int32}
    bub::Vector{DistU{T}}
    bd0::Vector{Bool}
    nb::Int32
    libres::Vector{Int32}
    d0::Int32
    ubs::Vector{Tuple{DistU{T},Int32}}
    protegido::Int32
    sbuf::Vector{Int32}
    vbuf::Vector{DistU{T}}
    ret::Vector{Int32}
    menores::Vector{Vector{DistU{T}}}   # pilas para _anteponer! recursivo
    mayores::Vector{Vector{DistU{T}}}
end

function ColaContigua{T}(n::Integer) where {T}
    z = (zero(T), Int32(0), Int32(0), Int32(0))
    return ColaContigua{T}(0, z, 0, Int32(1), zeros(Int32, n), fill(z, n), zeros(Int32, n),
        zeros(Int32, n), Vector{Int32}[], Int32[], Int32[], DistU{T}[], Bool[], Int32(0), Int32[],
        Int32(0), Tuple{DistU{T},Int32}[], Int32(0), Int32[], DistU{T}[], Int32[],
        Vector{DistU{T}}[], Vector{DistU{T}}[])
end

@inline contiene(D::ColaContigua, v::Integer) = @inbounds D.marca[v] == D.epoca
Base.length(D::ColaContigua) = D.tam
@inline btam(D::ColaContigua, b) = @inbounds length(D.belem[b])

function nuevo_bloque!(D::ColaContigua{T}, esd0::Bool) where {T}
    if !isempty(D.libres)
        b = pop!(D.libres)
    else
        D.nb += 1
        b = D.nb
        if b > length(D.belem)
            push!(D.belem, Int32[]); push!(D.bant, 0); push!(D.bsig, 0)
            push!(D.bub, D.B); push!(D.bd0, false)
        end
    end
    @inbounds begin
        empty!(D.belem[b])
        D.bant[b] = 0
        D.bsig[b] = 0
        D.bd0[b] = esd0
    end
    return b
end

@inline function agregar_elem!(D::ColaContigua, b::Int32, v::Int32)
    @inbounds L = D.belem[b]
    push!(L, v)
    @inbounds D.eblk[v] = b
    @inbounds D.epos[v] = length(L)
    return nothing
end

@inline function quitar_elem!(D::ColaContigua, v::Int32)
    @inbounds begin
        L = D.belem[D.eblk[v]]
        p = D.epos[v]
        u = L[end]
        L[p] = u
        D.epos[u] = p
    end
    pop!(L)
    return nothing
end

function quitar_bloque!(D::ColaContigua, b::Int32)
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

function inicializar!(D::ColaContigua{T}, M::Integer, B::DistU{T}) where {T}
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

@inline _pos_ub(D::ColaContigua, b::Int32) = searchsortedfirst(D.ubs, (@inbounds(D.bub[b]), b))

function borrar!(D::ColaContigua{T}, v::Int32) where {T}
    @inbounds b = D.eblk[v]
    quitar_elem!(D, v)
    @inbounds if btam(D, b) == 0 && b != D.protegido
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

eliminar!(D::ColaContigua, v::Integer) = (contiene(D, v) && borrar!(D, Int32(v)); nothing)

function insertar!(D::ColaContigua{T}, x::DistU{T}) where {T}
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
    btam(D, b) > D.M && dividir!(D, b)
    return nothing
end

function dividir!(D::ColaContigua{T}, b::Int32) where {T}
    @inbounds L = D.belem[b]
    sz = length(L)
    vb = D.vbuf
    resize!(vb, sz)
    @inbounds for i in 1:sz
        vb[i] = D.val[L[i]]
    end
    med = partialsort!(vb, sz ÷ 2 + 1)

    nb = nuevo_bloque!(D, false)
    @inbounds L = D.belem[b]           # (por si belem creció)
    @inbounds begin
        s = D.bsig[b]
        D.bsig[b] = nb
        D.bant[nb] = b
        D.bsig[nb] = s
        s != 0 && (D.bant[s] = nb)
    end
    j = 0
    @inbounds for i in 1:sz
        v = L[i]
        if D.val[v] >= med
            agregar_elem!(D, nb, v)
        else
            j += 1
            L[j] = v
            D.epos[v] = j
        end
    end
    resize!(L, j)

    ub1 = (med[1], med[2], med[3], med[4] - Int32(1))
    ub2 = @inbounds D.bub[b]
    deleteat!(D.ubs, _pos_ub(D, b))
    @inbounds D.bub[b] = ub1
    @inbounds D.bub[nb] = ub2
    insert!(D.ubs, searchsortedfirst(D.ubs, (ub1, b)), (ub1, b))
    insert!(D.ubs, searchsortedfirst(D.ubs, (ub2, nb)), (ub2, nb))
    return nothing
end

function extraer!(D::ColaContigua{T}) where {T}
    M = D.M
    s = D.sbuf
    empty!(s)
    b = D.d0
    @inbounds while b != 0 && length(s) <= M
        append!(s, D.belem[b])
        b = D.bsig[b]
    end
    n0 = length(s)
    b = @inbounds D.ubs[1][2]
    @inbounds while b != 0 && length(s) - n0 <= M
        append!(s, D.belem[b])
        b = D.bsig[b]
    end
    ret = D.ret
    empty!(ret)
    if length(s) <= M
        append!(ret, s)
        for v in ret
            borrar!(D, v)
        end
        return D.B, ret
    end
    vb = D.vbuf
    resize!(vb, length(s))
    @inbounds for i in eachindex(s)
        vb[i] = D.val[s[i]]
    end
    med = partialsort!(vb, M + 1)
    @inbounds for v in s
        D.val[v] < med && push!(ret, v)
    end
    for v in ret
        borrar!(D, v)
    end
    return med, ret
end

function anteponer!(D::ColaContigua{T}, xs::Vector{DistU{T}}) where {T}
    _anteponer!(D, xs, 1)
end

function _pila!(p::Vector{Vector{DistU{T}}}, prof) where {T}
    while length(p) < prof
        push!(p, DistU{T}[])
    end
    v = @inbounds p[prof]
    empty!(v)
    return v
end

function _anteponer!(D::ColaContigua{T}, xs::Vector{DistU{T}}, prof::Int) where {T}
    sz = length(xs)
    sz == 0 && return nothing
    if sz <= D.M
        b = nuevo_bloque!(D, true)
        @inbounds begin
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
        btam(D, b) == 0 && quitar_bloque!(D, b)
        return nothing
    end
    vb = D.vbuf
    resize!(vb, sz)
    copyto!(vb, xs)
    med = partialsort!(vb, sz ÷ 2 + 1)
    menores = _pila!(D.menores, prof)
    mayores = _pila!(D.mayores, prof)
    for x in xs
        if x < med
            push!(menores, x)
        elseif x > med
            push!(mayores, x)
        end
    end
    push!(mayores, med)
    _anteponer!(D, mayores, prof + 1)
    _anteponer!(D, menores, prof + 1)
    return nothing
end

# -------------------------------------------------------------------------
# Algoritmo
# -------------------------------------------------------------------------

mutable struct PreparadoBMSSPOpt{W,T}
    n::Int
    offsets::Vector{Int32}
    destinos::Vector{Int32}
    pesos::Vector{W}
    k::Int
    t::Int
    l::Int
    oo::T
    est::Vector{Tuple{T,Int32,Int32}}     # (d, largo, predecesor)
    raiz::Vector{Int32}
    tamarb::Vector{Int16}
    pvis::Vector{Int32}
    cpiv::Int32
    ultnivel::Vector{Int16}
    Ds::Vector{ColaContigua{T}}
    # buffers
    vis::Vector{Vector{Int32}}            # por nivel
    piv::Vector{Vector{Int32}}            # por nivel
    compl::Vector{Vector{Int32}}          # por nivel (índice l+1; 1 = caso base)
    antep::Vector{Vector{DistU{T}}}       # por nivel
    activos::Vector{Int32}
    nuevos::Vector{Int32}
    heap::HeapDario{2,DistU{T}}
    c_llamadas::Int
    c_base::Int
    c_fp::Int
    c_rel::Int
end

"""
    PreparadoBMSSPOpt(g; k = nothing, t = nothing)

Como `PreparadoBMSSP`, para la variante BM-Opt. Con `k` y `t` se reemplazan los
parámetros de Duan et al. (k = ⌊log^{1/3} n⌋, t = ⌊log^{2/3} n⌋); la cantidad de
niveles pasa a ser l = ⌈log₂ n / t⌉. Las distancias no dependen de k ni de t.
"""
function PreparadoBMSSPOpt(g::GrafoCSR{W}; k::Union{Nothing,Integer} = nothing,
                           t::Union{Nothing,Integer} = nothing) where {W}
    base = PreparadoBMSSP(g)          # reutiliza la limpieza de arcos y los parámetros
    T = tipo_dist(W)
    n = base.n
    kk = k === nothing ? base.k : Int(k)
    tt = t === nothing ? base.t : Int(t)
    (kk >= 1 && tt >= 1) || throw(ArgumentError("k y t deben ser ≥ 1"))
    l = ceil(Int, log2(max(n, 2)) / tt)
    return PreparadoBMSSPOpt{W,T}(n, base.offsets, base.destinos, base.pesos, kk, tt, l,
        base.oo, [(base.oo, Int32(0), Int32(i)) for i in 1:n], zeros(Int32, n), zeros(Int16, n),
        fill(Int32(-1), n), Int32(0), fill(Int16(-1), n), [ColaContigua{T}(n) for _ in 1:l],
        [Int32[] for _ in 1:l], [Int32[] for _ in 1:l], [Int32[] for _ in 1:(l+1)],
        [DistU{T}[] for _ in 1:l], Int32[], Int32[], HeapDario{2,DistU{T}}(64), 0, 0, 0, 0)
end

@inline function dist_u(P::PreparadoBMSSPOpt{W,T}, u::Int32) where {W,T}
    @inbounds e = P.est[u]
    return (sanear(e[1]), e[2], u, e[3])
end
@inline function dist_u(P::PreparadoBMSSPOpt{W,T}, u::Int32, v::Int32, w) where {W,T}
    @inbounds e = P.est[u]
    return (sanear(e[1] + T(w)), e[2] + Int32(1), v, u)
end
@inline function actualizar!(P::PreparadoBMSSPOpt{W,T}, u::Int32, v::Int32, w) where {W,T}
    @inbounds e = P.est[u]
    @inbounds P.est[v] = (e[1] + T(w), e[2] + Int32(1), u)
end

function find_pivots!(P::PreparadoBMSSPOpt{W,T}, l::Int, B::DistU{T}, S::Vector{Int32}) where {W,T}
    P.c_fp += 1
    P.cpiv += 1
    k = P.k
    vis = P.vis[l]
    empty!(vis)
    @inbounds for x in S
        push!(vis, x)
        P.pvis[x] = P.cpiv
        P.raiz[x] = x
        P.tamarb[x] = 0
    end
    activos = P.activos
    nuevos = P.nuevos
    empty!(activos)
    append!(activos, S)
    for _ in 1:k
        empty!(nuevos)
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
        activos, nuevos = nuevos, activos
    end
    piv = P.piv[l]
    empty!(piv)
    @inbounds for u in vis
        P.tamarb[P.raiz[u]] += 1
    end
    @inbounds for u in S
        P.tamarb[u] >= k && push!(piv, u)
    end
    return piv, vis
end

function caso_base!(P::PreparadoBMSSPOpt{W,T}, B::DistU{T}, x::Int32) where {W,T}
    P.c_base += 1
    k = P.k
    completos = P.compl[1]
    empty!(completos)
    h = P.heap
    h.len = 0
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

function bmssp_rec!(P::PreparadoBMSSPOpt{W,T}, l::Int, B::DistU{T}, S::Vector{Int32}) where {W,T}
    P.c_llamadas += 1
    l == 0 && return caso_base!(P, B, S[1])

    piv, vis_bf = find_pivots!(P, l, B, S)
    t = P.t
    D = P.Ds[l]
    inicializar!(D, 1 << ((l - 1) * t), B)
    ult_B = B
    for p in piv
        dp = dist_u(P, p)
        insertar!(D, dp)
        ult_B = min(ult_B, dp)
    end

    completos = P.compl[l+1]
    empty!(completos)
    antep = P.antep[l]
    cuota = P.k * (1 << (l * t))
    lv = Int16(l)
    while length(completos) < cuota && length(D) > 0
        B_prueba, miniS = extraer!(D)
        B_compl, nuevos = bmssp_rec!(P, l - 1, B_prueba, miniS)
        append!(completos, nuevos)

        empty!(antep)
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
                        push!(antep, nd)
                    end
                end
            end
        end
        for x in miniS
            dx = dist_u(P, x)
            B_compl <= dx && push!(antep, dx)
        end
        anteponer!(D, antep)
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
    bmssp_opt!(P, s) -> (dist, estadisticas)

BM-Opt: mismas distancias que `bmssp!`, con las mejoras de ingeniería de la
fase 4. `P` se prepara con `PreparadoBMSSPOpt(g)`.
"""
function bmssp_opt!(P::PreparadoBMSSPOpt{W,T}, s::Integer) where {W,T}
    1 <= s <= P.n || throw(ArgumentError("origen $s fuera de rango"))
    @inbounds for i in 1:P.n
        P.est[i] = (P.oo, P.est[i][2], Int32(i))
    end
    fill!(P.ultnivel, Int16(-1))
    fill!(P.pvis, Int32(-1))
    P.cpiv = 0
    P.c_llamadas = P.c_base = P.c_fp = P.c_rel = 0
    s32 = Int32(s)
    @inbounds P.est[s32] = (zero(T), Int32(0), s32)
    infd = (sanear(P.oo), Int32(0), Int32(0), Int32(0))
    S0 = Int32[s32]
    bmssp_rec!(P, P.l, infd, S0)
    dist = Vector{T}(undef, P.n)
    @inbounds for i in eachindex(dist)
        d = P.est[i][1]
        dist[i] = d >= P.oo ? typemax(T) : d
    end
    est = EstadisticasBMSSP(P.c_llamadas, P.c_base, P.c_fp, P.c_rel, 0, 0, 0, 0, 0)
    return dist, est
end
