# ShortestPathsBMSSP.jl

Código del estudio experimental **"¿Se puede achicar la brecha? BMSSP vs. Dijkstra"**.
Incluye la **fase 1** (seis variantes de Dijkstra, pregunta P1) y la **fase 2**
(BMSSP-WC, port de la implementación de referencia de Castro y Clementino).

No tiene dependencias externas: solo la biblioteca estándar de Julia (≥ 1.10).

## Instalación en la notebook

```bash
cd ShortestPathsBMSSP
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

`Pkg.test()` corre 1591 tests: todas las variantes contra Bellman-Ford en grafos
aleatorios (con lazos, arcos paralelos, pesos cero y vértices inalcanzables), las
familias del estudio, el lector DIMACS, la estabilidad de tipos y un control de
que el bucle principal no asigna memoria.

## Uso básico

```julia
using ShortestPathsBMSSP

g = aleatorio_d3(2^20; semilla = 1, pesos = :entero)
dist, est = dijkstra(g, 1, DJ_4)
est.inserciones, est.extracciones, est.decrementos
```

## Variantes de Dijkstra

| Id | Cola de prioridad | Decrease-key | Pesos |
| --- | --- | --- | --- |
| `DJ_B` | Heap binario | Perezoso (duplicados) | Reales y enteros |
| `DJ_Bdk` | Heap binario indexado | Explícito | Reales y enteros |
| `DJ_4` | Heap 4-ario | Perezoso | Reales y enteros |
| `DJ_8` | Heap 8-ario | Perezoso | Reales y enteros |
| `DJ_P` | Pairing heap | Explícito | Reales y enteros |
| `DJ_R` | Radix heap monótono | Perezoso | Solo enteros |

Además, `DJ_Bp`, `DJ_4p`, `DJ_8p` y `DJ_Rp` (`VARIANTES_PARES`) guardan clave y
vértice juntos en un arreglo de pares, como `std::pair` en C++. Probadas el
20/12/2026: más lentas en general (0,6–0,9×) y apenas más rápidas (4–12 %) en
grafos aleatorios de 2^22 vértices, así que no reemplazan a las originales.

`DJ_B` replica el baseline de Castro et al. (`std::priority_queue`, sin decrease-key).

## BMSSP-WC

```julia
P = PreparadoBMSSP(g)          # una vez por grafo (fuera de la medición)
dist, est = bmssp!(P, s)       # una consulta
```

Es un port a Julia de `include/bmssp-worst-case.hpp` de
[lcs147/bmssp](https://github.com/lcs147/bmssp) (licencia MIT), sin la
transformación a grado constante. Cambian solo estructuras de datos:

- listas de bloques y elementos en arreglos indexados (en C++, `std::list`);
- cotas superiores de los bloques en un arreglo ordenado (en C++, `std::set`);
- selección del k-ésimo con `partialsort!` (en C++, median-of-ninthers).

`est` cuenta llamadas recursivas, casos base, FindPivots, relajaciones,
Insert, Pull, BatchPrepend, splits y selecciones.

## BM-Opt (fase 4)

```julia
Q = PreparadoBMSSPOpt(g)
dist, est = bmssp_opt!(Q, s)
```

Mismo algoritmo y mismas distancias que BM-WC, con tres cambios de ingeniería
sugeridos por el perfilado: estado por vértice (d, largo, predecesor) en una
sola tupla, bloques de la cola D en arreglos contiguos, y buffers reutilizados
entre llamadas. `bench/correr_bmssp.jl` mide ambas versiones.

Los scripts de benchmark eligen orígenes con `elegir_origenes`, que descarta los
que alcanzan menos de la mitad del grafo (en D3 hay vértices sin arcos salientes).

## Instancias

- `aleatorio_d3(n)`: grado de salida medio 3, máximo 4, el vértice 1 alcanza a todos.
- `aleatorio_h3(n)`: 3n arcos, fuertemente conexo, sin tope de grado.
- `grilla(filas, columnas; pesos = :euclidea | :entero)`: 8 vecinos por vértice.
- `leer_dimacs("USA-road-t.NY.gr")`: redes viales del 9th DIMACS Challenge.

Los generadores siguen la descripción de las familias de Castro et al., pero no
reproducen bit a bit su generador en C++. Para comparar contra sus números,
conviene exportar sus instancias a formato `.gr` y leerlas con `leer_dimacs`.

Las redes viales se descargan de la página del 9th DIMACS Challenge
(archivos `USA-road-t.*.gr.gz`; descomprimir con `gunzip` antes de leer).

## Benchmark (P1)

```bash
julia --project=. bench/correr.jl FAMILIA EXPONENTES ORIGENES REPS salida.csv

julia --project=. bench/correr.jl d3int 10:2:22 20 5 d3int.csv
julia --project=. bench/correr.jl gridR 10:2:22 20 5 gridR.csv
julia --project=. bench/correr.jl USA-road-t.NY.gr 0 20 5 ny.csv
```

El script verifica primero que todas las variantes den las mismas distancias,
después mide en orden aleatorio y escribe un CSV con tiempo, memoria y conteos
de operaciones por corrida. Al final imprime la mediana de cada variante y su
aceleración respecto de `DJ_B`.

### Con 16 GB de RAM

- Tope recomendado: 2^23 vértices en las familias sintéticas.
- `USA-road-t.USA` (2,4·10^7 vértices) entra: el grafo ocupa ~0,7 GB.

### Para que los tiempos sirvan

1. Enchufar la notebook y elegir el perfil de energía de máximo rendimiento.
2. Cerrar todo lo demás (navegador incluido).
3. Fijar un núcleo: `taskset -c 2 julia --project=. bench/correr.jl ...`
4. Desactivar el turbo si se puede (en Intel:
   `echo 1 | sudo tee /sys/devices/system/cpu/intel_pstate/no_turbo`).
5. Correr cada familia al menos dos veces y comparar las medianas: si difieren más
   de un 5 %, hay ruido de la máquina.

## Benchmark de la fase 2

```bash
julia --project=. bench/correr_bmssp.jl d3int 10:1:20 20 5 resultados/fase2/d3int_a.csv
```

Compara BM-WC contra DJ-B, DJ-4, DJ-8 y DJ-R con las mismas instancias y los
mismos orígenes que la fase 1. `correr_bmssp.bat` corre las cuatro familias.

## Estructura

```
src/
  grafo.jl        GrafoCSR (índices Int32)
  heaps.jl        heap d-ario, binario indexado, pairing, radix
  dijkstra.jl     las seis variantes + contadores de operaciones
  generadores.jl  D3, H3, grillas
  dimacs.jl       lector .gr
  referencia.jl   Bellman-Ford (oráculo de los tests)
  bmssp.jl        BMSSP-WC: cola por bloques (Lemma 3.3) y Algoritmos 1–3
  bmssp_opt.jl    BM-Opt: mismas distancias, tres mejoras de ingeniería
test/runtests.jl
bench/instancias.jl   instancias compartidas por ambas fases
bench/correr.jl       fase 1
bench/correr_bmssp.jl fase 2
```

## Próximos pasos

- Fase 2: BMSSP-Expected y validación cruzada contra el C++ original.
- Fase 3: perfilado por componente.
- Fase 4: variantes híbridas (corte de recursión, ajuste de k y t).
