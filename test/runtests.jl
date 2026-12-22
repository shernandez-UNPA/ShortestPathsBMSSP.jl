using Test
using Random
using ShortestPathsBMSSP
using ShortestPathsBMSSP: admite, HeapDario, HeapRadix, popmin!

# Comparación de distancias: exacta para enteros, relativa para reales
# (distintos caminos de igual largo pueden sumar con distinto redondeo).
iguales(a::Vector{Int64}, b::Vector{Int64}) = a == b
function iguales(a::Vector{Float64}, b::Vector{Float64})
    length(a) == length(b) || return false
    for i in eachindex(a)
        if isinf(a[i]) || isinf(b[i])
            a[i] == b[i] || return false
        else
            isapprox(a[i], b[i]; rtol = 1e-12, atol = 1e-12) || return false
        end
    end
    return true
end

"Grafo aleatorio con lazos, arcos paralelos, pesos cero y vértices inalcanzables."
function grafo_feo(rng, n, m, entero::Bool)
    orig = rand(rng, 1:n, m)
    dest = rand(rng, 1:n, m)
    pesos = entero ? rand(rng, Int32(0):Int32(20), m) : rand(rng, m) .* rand(rng, (0.0, 1.0, 1.0), m)
    return GrafoCSR(n, orig, dest, pesos)
end

function verificar_todas(g, s)
    ref = bellman_ford(g, s)
    for var in (VARIANTES_DIJKSTRA..., VARIANTES_PARES...)
        admite(var, eltype(g)) || continue
        dist, est = dijkstra(g, s, var)
        @test iguales(dist, ref)
        @test est.relajaciones >= 0
    end
end

@testset "ShortestPathsBMSSP" begin

    @testset "Grafo CSR" begin
        g = GrafoCSR(4, [1, 1, 2, 3], [2, 3, 4, 4], [1.0, 4.0, 2.0, 1.0])
        @test nv(g) == 4
        @test ne(g) == 4
        @test sort(g.destinos[vecinos(g, 1)]) == [2, 3]
        @test isempty(vecinos(g, 4))
        @test_throws ArgumentError GrafoCSR(2, [1], [3], [1.0])
        @test_throws ArgumentError GrafoCSR(2, [1], [2], [-1.0])
    end

    @testset "Heaps aislados" begin
        rng = Xoshiro(7)
        for D in (2, 3, 4, 8)
            h = HeapDario{D,Float64}()
            xs = rand(rng, 1000)
            for (i, x) in enumerate(xs)
                push!(h, x, Int32(i))
            end
            salida = [popmin!(h)[1] for _ in 1:1000]
            @test salida == sort(xs)
            @test isempty(h)
        end
        h = HeapRadix()
        xs = UInt64.(rand(rng, 0:10^6, 1000))
        for (i, x) in enumerate(xs)
            push!(h, x, Int32(i))
        end
        @test [popmin!(h)[1] for _ in 1:1000] == sort(xs)
    end

    @testset "Ejemplo a mano" begin
        #  1 →(1) 2 →(2) 4,  1 →(4) 3 →(1) 4,  5 aislado
        g = GrafoCSR(5, [1, 1, 2, 3], [2, 3, 4, 4], Int32[1, 4, 2, 1])
        for var in VARIANTES_DIJKSTRA
            dist, _ = dijkstra(g, 1, var)
            @test dist == [0, 1, 4, 3, typemax(Int64)]
        end
    end

    @testset "Aleatorios contra Bellman-Ford" begin
        rng = Xoshiro(2027)
        for n in (1, 2, 5, 20, 100, 300), entero in (false, true), rep in 1:5
            m = rand(rng, 0:4n)
            g = grafo_feo(rng, n, m, entero)
            verificar_todas(g, rand(rng, 1:n))
        end
    end

    @testset "Familias del estudio" begin
        for pesos in (:real, :entero)
            verificar_todas(aleatorio_d3(500; semilla = 3, pesos), 1)
            verificar_todas(aleatorio_h3(500; semilla = 4, pesos), 17)
        end
        verificar_todas(grilla(12, 48; pesos = :euclidea), 1)
        verificar_todas(grilla(20, 20; pesos = :entero), 210)
    end

    @testset "Propiedades de los generadores" begin
        g = aleatorio_d3(2000; semilla = 5)
        @test ne(g) == 6000
        @test maximum(diff(g.offsets)) <= 4
        dist, _ = dijkstra(g, 1, DJ_4)
        @test all(isfinite, dist)                     # 1 alcanza a todos
        h = aleatorio_h3(2000; semilla = 6)
        for s in (1, 999, 2000)                       # fuertemente conexo
            @test all(isfinite, first(dijkstra(h, s, DJ_4)))
        end
        @test ne(grilla(3, 3)) == 40
    end

    @testset "DIMACS" begin
        ruta = tempname() * ".gr"
        write(ruta, """
        c ejemplo
        p sp 3 3
        a 1 2 5
        a 2 3 7
        a 1 3 20
        """)
        g = leer_dimacs(ruta)
        @test nv(g) == 3 && ne(g) == 3
        @test first(dijkstra(g, 1, DJ_R)) == [0, 5, 12]
        rm(ruta)
    end

    @testset "Estabilidad de tipos" begin
        gf = aleatorio_d3(100; pesos = :real)
        gi = aleatorio_d3(100; pesos = :entero)
        for var in VARIANTES_DIJKSTRA
            admite(var, Float64) && @inferred dijkstra(gf, 1, var)
            @inferred dijkstra(gi, 1, var)
        end
        @test_throws ArgumentError dijkstra(gf, 1, DJ_R)
    end


    @testset "BMSSP-WC" begin
        rng = Xoshiro(2028)
        for n in (2, 3, 5, 20, 100, 500, 3000), entero in (false, true), rep in 1:8
            m = rand(rng, 0:4n)
            g = grafo_feo(rng, n, m, entero)
            s = rand(rng, 1:n)
            @test iguales(first(bmssp(g, s)), first(dijkstra(g, s, DJ_4)))
        end
        for g in (aleatorio_d3(1 << 13; pesos = :entero), aleatorio_h3(1 << 13),
                  grilla(32, 128; pesos = :entero), grilla(32, 128))
            P = PreparadoBMSSP(g)
            for s in (1, 99, nv(g))                    # reutiliza P entre consultas
                dist, est = bmssp!(P, s)
                @test iguales(dist, first(dijkstra(g, s, DJ_4)))
                @test est.llamadas >= 1
            end
        end
    end


    @testset "BM-Opt idéntico a BM-WC" begin
        rng = Xoshiro(2029)
        for n in (2, 3, 5, 20, 100, 500, 3000), entero in (false, true), rep in 1:8
            m = rand(rng, 0:4n)
            g = grafo_feo(rng, n, m, entero)
            P = PreparadoBMSSPOpt(g)
            for s in rand(rng, 1:n, 2)
                @test first(bmssp_opt!(P, s)) == first(bmssp(g, s))
            end
        end
        for g in (aleatorio_d3(1 << 13; pesos = :entero), grilla(32, 128))
            P = PreparadoBMSSPOpt(g)
            for s in (1, 99, nv(g))
                @test iguales(first(bmssp_opt!(P, s)), first(dijkstra(g, s, DJ_4)))
            end
        end
    end

    @testset "Sin asignaciones en el bucle principal" begin
        # La memoria asignada no debe crecer con las extracciones más allá de
        # los arreglos O(n) iniciales y el crecimiento geométrico del heap.
        g = aleatorio_h3(50_000; semilla = 8, pesos = :entero)
        for var in VARIANTES_DIJKSTRA
            dijkstra(g, 1, var)                       # compilar
            bytes = @allocated dijkstra(g, 1, var)
            @test bytes < 40 * nv(g) * 8              # holgado: ~O(n), no O(m log n)
        end
    end
end
