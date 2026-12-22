# ShortestPathsBMSSP.jl

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25527704.svg)](https://doi.org/10.5281/zenodo.25527704)

Code and data for the paper

> S. Hernández. *Can the Gap Be Closed? An Experimental Study of the Duan et al.
> Shortest-Path Algorithm against Engineered Dijkstra.* Submitted to the Journal
> of Graph Algorithms and Applications, 2027.

The package implements, in pure Julia (standard library only, Julia ≥ 1.10):

- six Dijkstra variants (binary, indexed binary with decrease-key, 4-ary, 8-ary,
  pairing and radix heaps), plus pair-layout versions of the lazy ones;
- **BM-WC**, a faithful port of the worst-case BMSSP implementation of Castro and
  Clementino ([lcs147/bmssp](https://github.com/lcs147/bmssp)) of the algorithm of
  Duan, Mao, Mao, Shu and Yin (STOC 2025);
- **BM-Opt**, the same algorithm with three engineering changes (joint vertex
  state, contiguous blocks in the partial-sorting structure, reused buffers), and
  user-selectable parameters `k` and `t` (**BM-Tuned**: `k = 3`,
  `t = ⌊log^{2/3} n⌋ + 1`);
- instance generators, a DIMACS `.gr` reader, benchmark harnesses and the raw
  measurements and analysis scripts used in the paper.

All BMSSP variants return exactly the same distances as Dijkstra's algorithm;
this is checked by the test suite (1591 tests) and before every measurement.

## Quick start

```bash
git clone https://github.com/shernandez-UNPA/ShortestPathsBMSSP.jl
cd ShortestPathsBMSSP.jl
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
```

```julia
using ShortestPathsBMSSP

g = aleatorio_d3(2^20; semilla = 1, pesos = :entero)   # random D3 graph
dist, est = dijkstra(g, 1, DJ_R)                       # radix-heap Dijkstra

P = PreparadoBMSSPOpt(g)                               # preparation (not timed)
dist2, _ = bmssp_opt!(P, 1)                            # BM-Opt query
@assert dist == dist2

Q = PreparadoBMSSPOpt(g; k = 3, t = 8)                 # BM-Tuned for n = 2^20
```

Function and variable names are in Spanish (e.g. `aleatorio_d3` = random D3
graph, `grilla` = grid, `leer_dimacs` = read DIMACS file, `semilla` = seed,
`pesos` = weights).

| Identifier | Meaning |
| --- | --- |
| `DJ_B`, `DJ_Bdk`, `DJ_4`, `DJ_8`, `DJ_P`, `DJ_R` | Dijkstra variants (Table 1 of the paper) |
| `bmssp!(PreparadoBMSSP(g), s)` | BM-WC |
| `bmssp_opt!(PreparadoBMSSPOpt(g), s)` | BM-Opt |
| `aleatorio_d3`, `aleatorio_h3`, `grilla` | synthetic instance families |
| `leer_dimacs` | reader for DIMACS `.gr` files |

## Reproducing the experiments

The experiments were run on Windows with an AMD Ryzen 7 5700U and 16 GB of RAM,
Julia 1.13.4, one core pinned with high priority. Each batch file runs one part
of the study and writes CSV files and a log to `resultados/`:

| Batch file | Part of the paper | Output folder | Time |
| --- | --- | --- | --- |
| `correr_todo.bat` | Dijkstra variants (Sec. 5.1) | `resultados/` | ~3.5 h |
| `correr_bmssp.bat` | BM-WC vs. Dijkstra (first run) | `resultados/fase2/` | ~2.5 h |
| `correr_fase4.bat` | BM-WC and BM-Opt vs. Dijkstra (Sec. 5.2) | `resultados/fase4/` | ~3.5 h |
| `correr_rutas.bat` | road networks (Table 3) | `resultados/rutas/` | ~5 min |
| `correr_kt.bat` | parameter tuning (Sec. 5.5) | `resultados/kt/` | ~3 h |

On other systems, run the Julia harnesses directly, e.g.

```bash
julia --project=. bench/correr_bmssp.jl d3int 10:1:20 20 5 out.csv
julia --project=. bench/correr_bmssp.jl instancias/USA-road-t.NY.gr 0 20 5 ny.csv
```

Before running the road-network experiments, decompress the files in
`instancias/` (`gunzip -k instancias/*.gr.gz`).

The analysis scripts (`analisis_*.py`, Python 3 with pandas, numpy and
matplotlib) compute paired medians with bootstrap confidence intervals and draw
the figures. Run them from the repository root.

Other scripts in `bench/`: `perfil_componentes.jl` and `perfil_funciones.jl`
(sampling profile of Sec. 5.4; run with `julia --threads=1,0`), and
`cruzada_julia.jl` / `cruzada_cpp.py` (cross-validation against the C++ code of
Castro and Clementino, Sec. 5.3).

## Repository layout

```
src/            package source (graph, heaps, Dijkstra, BMSSP, generators, DIMACS reader)
test/           test suite
bench/          benchmark, profiling and cross-validation harnesses
resultados/     raw measurements (CSV) and summaries of every run in the paper
instancias/     DIMACS road networks NY, BAY and COL (travel time), gzipped
analisis_*.py   analysis scripts
correr_*.bat    batch files used to run the experiments on Windows
README.es.md    previous Spanish README with development notes
```

## How to cite

If you use this code or data, please cite the paper and the archived software:

> S. Hernández. *ShortestPathsBMSSP.jl: code and data for an experimental study of
> the Duan et al. shortest-path algorithm against engineered Dijkstra.* Zenodo,
> version v1.0.0, 2026. doi:[10.5281/zenodo.25527704](https://doi.org/10.5281/zenodo.25527704)

## License and attribution

MIT License; see `LICENSE`. `src/bmssp.jl` and `src/bmssp_opt.jl` are derived
from the MIT-licensed C++ implementation of Lucas Castro and Thailsson
Clementino; their copyright notice is reproduced in `LICENSE`.

The road networks come from the 9th DIMACS Implementation Challenge (public
domain); see `instancias/README.md` for provenance and checksums.

This work had institutional support from the Universidad Nacional de la
Patagonia Austral (UNPA).
