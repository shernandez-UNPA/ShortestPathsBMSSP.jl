# Generadores de instancias sintéticas.
#
# Siguen la descripción de las familias de Castro et al. (arXiv:2511.03007),
# pero NO son una réplica bit a bit de su generador en C++. Para comparar
# directamente con sus números, conviene exportar sus instancias a formato
# DIMACS y leerlas con `leer_dimacs`.

_pesos_aleatorios(rng, m, ::Val{:real}) = rand(rng, m)                      # Float64 en [0, 1)
_pesos_aleatorios(rng, m, ::Val{:entero}) = rand(rng, Int32(1):Int32(100_000), m)

"""
    aleatorio_d3(n; semilla = 1, pesos = :real)

Grafo dirigido con grado de salida medio 3 y máximo 4, en el que el vértice 1
alcanza a todos. Se arma una arborescencia aleatoria desde 1 y se completan
3n arcos al azar respetando el grado máximo.
`pesos = :real` (uniformes en [0,1)) o `:entero` (uniformes en 1..10^5).
"""
function aleatorio_d3(n::Integer; semilla::Integer = 1, pesos::Symbol = :real)
    n >= 2 || throw(ArgumentError("n debe ser ≥ 2"))
    rng = Xoshiro(semilla)
    m = 3n
    orig = Vector{Int32}(undef, m)
    dest = Vector{Int32}(undef, m)
    grado = zeros(Int32, n)

    # Orden aleatorio de llegada, con el vértice 1 primero.
    orden = randperm(rng, n)
    j1 = findfirst(==(1), orden)
    orden[1], orden[j1] = orden[j1], orden[1]

    k = 0
    for i in 2:n                         # arborescencia: padre entre los anteriores
        while true
            p = orden[rand(rng, 1:i-1)]
            if grado[p] < 4
                k += 1
                orig[k] = p
                dest[k] = orden[i]
                grado[p] += 1
                break
            end
        end
    end
    while k < m                          # arcos extra
        u = rand(rng, 1:n)
        grado[u] >= 4 && continue
        v = rand(rng, 1:n)
        v == u && continue
        k += 1
        orig[k] = u
        dest[k] = v
        grado[u] += 1
    end
    return GrafoCSR(n, orig, dest, _pesos_aleatorios(rng, m, Val(pesos)))
end

"""
    aleatorio_h3(n; semilla = 1, pesos = :real)

Grafo dirigido fuertemente conexo con 3n arcos: un ciclo hamiltoniano
aleatorio más 2n arcos uniformes, sin tope de grado.
"""
function aleatorio_h3(n::Integer; semilla::Integer = 1, pesos::Symbol = :real)
    n >= 2 || throw(ArgumentError("n debe ser ≥ 2"))
    rng = Xoshiro(semilla)
    m = 3n
    orig = Vector{Int32}(undef, m)
    dest = Vector{Int32}(undef, m)
    ciclo = randperm(rng, n)
    for i in 1:n
        orig[i] = ciclo[i]
        dest[i] = ciclo[mod1(i + 1, n)]
    end
    k = n
    while k < m
        u = rand(rng, 1:n)
        v = rand(rng, 1:n)
        v == u && continue
        k += 1
        orig[k] = u
        dest[k] = v
    end
    return GrafoCSR(n, orig, dest, _pesos_aleatorios(rng, m, Val(pesos)))
end

"""
    grilla(filas, columnas; pesos = :euclidea, semilla = 1)

Grilla con 8 vecinos por vértice (arcos en ambos sentidos).
`pesos = :euclidea`: 1 en horizontal y vertical, √2 en diagonal (Float64).
`pesos = :entero`: uniformes en 1..10^5 por arco (Int32).
Grilla cuadrada: filas = columnas. Rectangular como en Castro et al.: columnas = 4·filas.
"""
function grilla(filas::Integer, columnas::Integer; pesos::Symbol = :euclidea, semilla::Integer = 1)
    rng = Xoshiro(semilla)
    n = filas * columnas
    id(r, c) = (r - 1) * columnas + c
    orig = Int32[]
    dest = Int32[]
    sizehint!(orig, 8n)
    sizehint!(dest, 8n)
    diag = Bool[]
    sizehint!(diag, 8n)
    for r in 1:filas, c in 1:columnas, dr in -1:1, dc in -1:1
        (dr == 0 && dc == 0) && continue
        r2, c2 = r + dr, c + dc
        (1 <= r2 <= filas && 1 <= c2 <= columnas) || continue
        push!(orig, id(r, c))
        push!(dest, id(r2, c2))
        push!(diag, dr != 0 && dc != 0)
    end
    m = length(orig)
    if pesos === :euclidea
        w = [d ? sqrt(2.0) : 1.0 for d in diag]
    elseif pesos === :entero
        w = rand(rng, Int32(1):Int32(100_000), m)
    else
        throw(ArgumentError("pesos debe ser :euclidea o :entero"))
    end
    return GrafoCSR(n, orig, dest, w)
end
