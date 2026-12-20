# Build, test and time the SmogCast serial baseline on Windows (PowerShell + MinGW g++).
# Usage (from this folder):  powershell -ExecutionPolicy Bypass -File run_baseline.ps1 [-Reps 5]
param([int]$Reps = 5)
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

Write-Host "== Compiler =="; g++ --version | Select-Object -First 1
g++ -O2 -std=c++17 serial.cpp -o serial.exe
g++ -O2 stream_triad.cpp -o stream_triad.exe

Write-Host "`n== Verification tests =="; .\serial.exe --test
Write-Host "`n== Memory bandwidth =="; .\stream_triad.exe | Tee-Object -FilePath bandwidth.txt

if (Test-Path timing.csv) { Remove-Item timing.csv }
foreach ($run in @(@("S", 1), @("S", 16), @("M", 1))) {
    Write-Host "`n== Timing: tier $($run[0]), $($run[1]) member(s) x $Reps =="
    for ($r = 1; $r -le $Reps; $r++) {
        .\serial.exe --config smogcast.cfg --tier $run[0] --members $run[1] --no-output | Select-String "TOTAL"
    }
}

Write-Host "`n== Reference outputs (with files) =="
.\serial.exe --config smogcast.cfg --tier S --members 16 --out output_S | Tee-Object -FilePath sample_output_S.txt
.\serial.exe --config smogcast.cfg --tier M --members 1 --out output_M | Tee-Object -FilePath sample_output_M.txt
Write-Host "`nDone. Per-run timings are in timing.csv"
