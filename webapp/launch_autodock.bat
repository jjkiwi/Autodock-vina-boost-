@echo off
title AutoDock Vina - Interfejs
cd /d "%~dp0"

echo ============================================
echo   AutoDock Vina - uruchamianie serwera...
echo ============================================
echo.
echo Aplikacja otworzy sie w przegladarce za chwile.
echo Aby zatrzymac serwer - zamknij to okno.
echo.

rem otworz przegladarke po 3 sekundach (rownolegle z serwerem)
start "" cmd /c "timeout /t 3 >nul & start "" http://127.0.0.1:5050"

rem uruchom serwer Flask (preferuj pelny python, fallback do PATH)
set "PYEXE=C:\Users\Laptop\AppData\Local\Python\pythoncore-3.14-64\python.exe"
if exist "%PYEXE%" (
    "%PYEXE%" app.py
) else (
    python app.py
)

echo.
echo Serwer zatrzymany. Mozesz zamknac to okno.
pause
