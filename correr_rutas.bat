@echo off
REM ============================================================
REM  Redes viales DIMACS (tiempo de viaje): NY, BAY y COL.
REM  Fase 1 (seis Dijkstra) y fases 2/4 (BM-WC y BM-Opt).
REM  Duracion estimada: 15 a 20 minutos.
REM  Mismas precauciones que las corridas anteriores.
REM ============================================================

setlocal EnableDelayedExpansion
cd /d "%~dp0"
if not exist resultados\rutas mkdir resultados\rutas
set LOG=resultados\rutas\registro.txt

echo Arrancando en 10 segundos. Cerrar esta ventana para cancelar.
timeout /t 10

echo ==== Inicio %date% %time% ==== >> %LOG%
for %%R in (NY BAY COL) do (
    echo ---- %%R inicio !date! !time! >> %LOG%
    start "%%R dijkstra" /affinity 4 /high /wait julia --project=. bench\correr.jl instancias\USA-road-t.%%R.gr 0 20 5 resultados\rutas\%%R_dijkstra.csv
    start "%%R bmssp" /affinity 4 /high /wait julia --project=. bench\correr_bmssp.jl instancias\USA-road-t.%%R.gr 0 20 5 resultados\rutas\%%R_bmssp.csv
    echo ---- %%R fin !date! !time! >> %LOG%
)
echo ==== Fin !date! !time! ==== >> %LOG%
echo Listo. Resultados en resultados\rutas.
pause
