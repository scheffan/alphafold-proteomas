@echo off
cd /d "%~dp0"
py -3 extraer_estructuras.py > run_log_estructuras.txt 2>&1
if errorlevel 1 python extraer_estructuras.py > run_log_estructuras.txt 2>&1
echo FIN codigo=%errorlevel% >> run_log_estructuras.txt
