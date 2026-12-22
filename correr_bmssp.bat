@echo off
REM ============================================================
REM  Fase 2: BMSSP-WC contra DJ-B, DJ-4, DJ-8 y DJ-R sobre las
REM  cuatro familias. Mismas instancias y origenes que la fase 1.
REM  Duracion estimada: 2 a 3 horas.
REM
REM  Antes de ejecutar:
REM   - Notebook enchufada, plan de energia "Maximo rendimiento".
REM   - Suspension desactivada (Configuracion > Sistema > Energia).
REM   - Todo lo demas cerrado (navegador incluido).
REM
REM  Los CSV quedan en resultados\fase2\ con su registro.txt
REM ============================================================

setlocal EnableDelayedExpansion
cd /d "%~dp0"
if not exist resultados mkdir resultados
if not exist resultados\fase2 mkdir resultados\fase2
set LOG=resultados\fase2\registro.txt

echo Arrancando en 10 segundos. Cerrar esta ventana para cancelar.
timeout /t 10

echo ==== Inicio %date% %time% ==== >> %LOG%

for %%F in (d3int h3int gridR gridED) do (
    echo ---- %%F tramo A 1K-1M vertices inicio !date! !time! >> %LOG%
    start "%%F A" /affinity 4 /high /wait julia --project=. bench\correr_bmssp.jl %%F 10:1:20 20 5 resultados\fase2\%%F_a.csv
    echo ---- %%F tramo A fin !date! !time! >> %LOG%

    echo ---- %%F tramo B 2M-8M vertices inicio !date! !time! >> %LOG%
    start "%%F B" /affinity 4 /high /wait julia --project=. bench\correr_bmssp.jl %%F 21:1:23 10 3 resultados\fase2\%%F_b.csv
    echo ---- %%F tramo B fin !date! !time! >> %LOG%
)

echo ==== Fin !date! !time! ==== >> %LOG%
echo Listo. Resultados en resultados\fase2.
pause
