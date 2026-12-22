# Colas de prioridad para Dijkstra.
#
#  - HeapDario{D,K}:          heap d-ario sin decrease-key (borrado perezoso).
#  - HeapBinarioIndexado{K}:  heap binario con arreglo de posiciones y decrease-key.
#  - HeapPairing{K}:          pairing heap con un nodo por vértice y decrease-key.
#  - HeapRadix:               radix heap monótono para claves enteras no negativas.
#
# Todos usan índices 1-based y vértices Int32.

# -------------------------------------------------------------------------
# Heap d-ario con borrado perezoso
# -------------------------------------------------------------------------
# Hijos del nodo i: D(i-1)+2 … D(i-1)+D+1. Padre de i: div(i-2, D)+1.

mutable struct HeapDario{D,K}
    claves::Vector{K}
    vals::Vector{Int32}
    len::Int
end

function HeapDario{D,K}(capacidad::Integer = 16) where {D,K}
    D >= 2 || throw(ArgumentError("D debe ser ≥ 2"))
    cap = max(capacidad, 16)
    return HeapDario{D,K}(Vector{K}(undef, cap), Vector{Int32}(undef, cap), 0)
end

Base.isempty(h::HeapDario) = h.len == 0
Base.length(h::HeapDario) = h.len

@inline function Base.push!(h::HeapDario{D,K}, k::K, v::Int32) where {D,K}
    h.len += 1
    if h.len > length(h.claves)
        nuevo = 2 * length(h.claves)
        resize!(h.claves, nuevo)
        resize!(h.vals, nuevo)
    end
    i = h.len
    @inbounds while i > 1
        p = div(i - 2, D) + 1
        kp = h.claves[p]
        kp <= k && break
        h.claves[i] = kp
        h.vals[i] = h.vals[p]
        i = p
    end
    @inbounds h.claves[i] = k
    @inbounds h.vals[i] = v
    return h
end

@inline function popmin!(h::HeapDario{D,K}) where {D,K}
    @inbounds begin
        kmin = h.claves[1]
        vmin = h.vals[1]
        k = h.claves[h.len]
        v = h.vals[h.len]
        h.len -= 1
        n = h.len
        if n > 0
            i = 1
            while true
                c = D * (i - 1) + 2
                c > n && break
                mc = c
                mk = h.claves[c]
                ultimo = min(c + D - 1, n)
                for j in (c+1):ultimo
                    kj = h.claves[j]
                    if kj < mk
                        mk = kj
                        mc = j
                    end
                end
                mk >= k && break
                h.claves[i] = mk
                h.vals[i] = h.vals[mc]
                i = mc
            end
            h.claves[i] = k
            h.vals[i] = v
        end
    end
    return kmin, vmin
end

# -------------------------------------------------------------------------
# Heap binario indexado (decrease-key explícito)
# -------------------------------------------------------------------------
# Las claves viven en un arreglo externo indexado por vértice (el arreglo de
# distancias de Dijkstra); el heap guarda vértices y sus posiciones.

mutable struct HeapBinarioIndexado{K}
    heap::Vector{Int32}
    pos::Vector{Int32}     # 0 = fuera del heap
    clave::Vector{K}       # compartido con el llamador
    len::Int
end

HeapBinarioIndexado(clave::Vector{K}) where {K} =
    HeapBinarioIndexado{K}(Vector{Int32}(undef, length(clave)), zeros(Int32, length(clave)), clave, 0)

Base.isempty(h::HeapBinarioIndexado) = h.len == 0
@inline contiene(h::HeapBinarioIndexado, v::Integer) = @inbounds h.pos[v] != 0

@inline function subir!(h::HeapBinarioIndexado, i::Int)
    @inbounds begin
        v = h.heap[i]
        k = h.clave[v]
        while i > 1
            p = i >> 1
            u = h.heap[p]
            h.clave[u] <= k && break
            h.heap[i] = u
            h.pos[u] = i
            i = p
        end
        h.heap[i] = v
        h.pos[v] = i
    end
    return nothing
end

@inline function insertar!(h::HeapBinarioIndexado, v::Int32)
    h.len += 1
    @inbounds h.heap[h.len] = v
    subir!(h, h.len)
end

"Reubica `v` después de que el llamador bajó `clave[v]`."
@inline decrementar!(h::HeapBinarioIndexado, v::Int32) = subir!(h, Int(@inbounds h.pos[v]))

@inline function popmin!(h::HeapBinarioIndexado)
    @inbounds begin
        vmin = h.heap[1]
        h.pos[vmin] = 0
        x = h.heap[h.len]
        h.len -= 1
        n = h.len
        if n > 0
            kx = h.clave[x]
            i = 1
            while true
                c = 2i
                c > n && break
                if c < n && h.clave[h.heap[c+1]] < h.clave[h.heap[c]]
                    c += 1
                end
                u = h.heap[c]
                h.clave[u] >= kx && break
                h.heap[i] = u
                h.pos[u] = i
                i = c
            end
            h.heap[i] = x
            h.pos[x] = i
        end
    end
    return vmin
end

# -------------------------------------------------------------------------
# Pairing heap (decrease-key explícito, fusión en dos pasadas)
# -------------------------------------------------------------------------
# Un nodo por vértice. `prev[v]` es el padre si v es el hijo más a la
# izquierda, y si no, el hermano izquierdo.

mutable struct HeapPairing{K}
    hijo::Vector{Int32}
    hermano::Vector{Int32}
    prev::Vector{Int32}
    clave::Vector{K}       # compartido con el llamador
    raiz::Int32
    len::Int
    buf::Vector{Int32}
end

function HeapPairing(clave::Vector{K}) where {K}
    n = length(clave)
    return HeapPairing{K}(zeros(Int32, n), zeros(Int32, n), zeros(Int32, n), clave,
                          Int32(0), 0, Int32[])
end

Base.isempty(h::HeapPairing) = h.len == 0

# a y b son raíces desligadas; devuelve la nueva raíz.
@inline function enlazar!(h::HeapPairing, a::Int32, b::Int32)
    @inbounds begin
        if h.clave[b] < h.clave[a]
            a, b = b, a
        end
        c = h.hijo[a]
        h.hermano[b] = c
        c != 0 && (h.prev[c] = b)
        h.prev[b] = a
        h.hijo[a] = b
    end
    return a
end

@inline function insertar!(h::HeapPairing, v::Int32)
    @inbounds h.hijo[v] = 0
    @inbounds h.hermano[v] = 0
    @inbounds h.prev[v] = 0
    h.raiz = h.raiz == 0 ? v : enlazar!(h, h.raiz, v)
    h.len += 1
    return nothing
end

@inline function decrementar!(h::HeapPairing, v::Int32)
    v == h.raiz && return nothing
    @inbounds begin
        p = h.prev[v]
        s = h.hermano[v]
        if h.hijo[p] == v
            h.hijo[p] = s
        else
            h.hermano[p] = s
        end
        s != 0 && (h.prev[s] = p)
        h.hermano[v] = 0
        h.prev[v] = 0
    end
    h.raiz = enlazar!(h, h.raiz, v)
    return nothing
end

function popmin!(h::HeapPairing)
    r = h.raiz
    buf = h.buf
    empty!(buf)
    @inbounds begin
        c = h.hijo[r]
        h.hijo[r] = 0
        # Primera pasada: enlazar de a pares, de izquierda a derecha.
        while c != 0
            a = c
            b = h.hermano[a]
            h.hermano[a] = 0
            h.prev[a] = 0
            if b == 0
                push!(buf, a)
                break
            end
            c = h.hermano[b]
            h.hermano[b] = 0
            h.prev[b] = 0
            push!(buf, enlazar!(h, a, b))
        end
        # Segunda pasada: acumular de derecha a izquierda.
        if isempty(buf)
            h.raiz = 0
        else
            x = buf[end]
            for i in (length(buf)-1):-1:1
                x = enlazar!(h, buf[i], x)
            end
            h.raiz = x
        end
    end
    h.len -= 1
    return r
end

# -------------------------------------------------------------------------
# Radix heap monótono (claves enteras no negativas, borrado perezoso)
# -------------------------------------------------------------------------
# Cubeta 1: claves iguales a `ultimo`. Cubeta i+1: claves cuyo bit más alto
# distinto de `ultimo` es el i-ésimo. Requiere que las claves insertadas
# nunca sean menores que la última extraída (se cumple en Dijkstra).

mutable struct HeapRadix
    claves::Vector{Vector{UInt64}}
    vals::Vector{Vector{Int32}}
    ultimo::UInt64
    len::Int
end

HeapRadix() = HeapRadix([UInt64[] for _ in 1:65], [Int32[] for _ in 1:65], UInt64(0), 0)

Base.isempty(h::HeapRadix) = h.len == 0

@inline cubeta(k::UInt64, ultimo::UInt64) = k == ultimo ? 1 : 65 - leading_zeros(k ⊻ ultimo) + 1

@inline function Base.push!(h::HeapRadix, k::UInt64, v::Int32)
    k >= h.ultimo || throw(ArgumentError("radix heap: clave menor que la última extraída"))
    b = cubeta(k, h.ultimo)
    @inbounds push!(h.claves[b], k)
    @inbounds push!(h.vals[b], v)
    h.len += 1
    return h
end

function popmin!(h::HeapRadix)
    @inbounds if isempty(h.claves[1])
        i = 2
        while isempty(h.claves[i])
            i += 1
        end
        ks = h.claves[i]
        vs = h.vals[i]
        nuevo = minimum(ks)
        h.ultimo = nuevo
        for j in eachindex(ks)
            b = cubeta(ks[j], nuevo)   # siempre b < i
            push!(h.claves[b], ks[j])
            push!(h.vals[b], vs[j])
        end
        empty!(ks)
        empty!(vs)
    end
    @inbounds k = pop!(h.claves[1])
    @inbounds v = pop!(h.vals[1])
    h.len -= 1
    return k, v
end

# -------------------------------------------------------------------------
# Variantes con clave y vértice juntos (arreglo de pares)
# -------------------------------------------------------------------------
# Misma lógica que HeapDario y HeapRadix, pero cada entrada (clave, vértice)
# ocupa posiciones contiguas en memoria, como std::pair en C++. Con heaps
# grandes esto reduce a la mitad los accesos a líneas de caché distintas.

mutable struct HeapDarioPares{D,K}
    datos::Vector{Tuple{K,Int32}}
    len::Int
end

function HeapDarioPares{D,K}(capacidad::Integer = 16) where {D,K}
    D >= 2 || throw(ArgumentError("D debe ser ≥ 2"))
    return HeapDarioPares{D,K}(Vector{Tuple{K,Int32}}(undef, max(capacidad, 16)), 0)
end

Base.isempty(h::HeapDarioPares) = h.len == 0
Base.length(h::HeapDarioPares) = h.len

@inline function Base.push!(h::HeapDarioPares{D,K}, k::K, v::Int32) where {D,K}
    h.len += 1
    h.len > length(h.datos) && resize!(h.datos, 2 * length(h.datos))
    i = h.len
    @inbounds while i > 1
        p = div(i - 2, D) + 1
        e = h.datos[p]
        e[1] <= k && break
        h.datos[i] = e
        i = p
    end
    @inbounds h.datos[i] = (k, v)
    return h
end

@inline function popmin!(h::HeapDarioPares{D,K}) where {D,K}
    @inbounds begin
        mn = h.datos[1]
        x = h.datos[h.len]
        k = x[1]
        h.len -= 1
        n = h.len
        if n > 0
            i = 1
            while true
                c = D * (i - 1) + 2
                c > n && break
                mc = c
                me = h.datos[c]
                ultimo = min(c + D - 1, n)
                for j in (c+1):ultimo
                    ej = h.datos[j]
                    if ej[1] < me[1]
                        me = ej
                        mc = j
                    end
                end
                me[1] >= k && break
                h.datos[i] = me
                i = mc
            end
            h.datos[i] = x
        end
    end
    return mn
end

mutable struct HeapRadixPares
    cubetas::Vector{Vector{Tuple{UInt64,Int32}}}
    ultimo::UInt64
    len::Int
end

HeapRadixPares() = HeapRadixPares([Tuple{UInt64,Int32}[] for _ in 1:65], UInt64(0), 0)

Base.isempty(h::HeapRadixPares) = h.len == 0

@inline function Base.push!(h::HeapRadixPares, k::UInt64, v::Int32)
    k >= h.ultimo || throw(ArgumentError("radix heap: clave menor que la última extraída"))
    @inbounds push!(h.cubetas[cubeta(k, h.ultimo)], (k, v))
    h.len += 1
    return h
end

function popmin!(h::HeapRadixPares)
    @inbounds if isempty(h.cubetas[1])
        i = 2
        while isempty(h.cubetas[i])
            i += 1
        end
        c = h.cubetas[i]
        nuevo = c[1][1]
        for e in c
            e[1] < nuevo && (nuevo = e[1])
        end
        h.ultimo = nuevo
        for e in c
            push!(h.cubetas[cubeta(e[1], nuevo)], e)
        end
        empty!(c)
    end
    h.len -= 1
    @inbounds return pop!(h.cubetas[1])
end
