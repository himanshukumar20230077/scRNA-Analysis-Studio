#!/usr/bin/env bash
# ==============================================================================
# Hardware & Linux Environment Inspection Script (scripts/check_system.sh)
# ==============================================================================
set -euo pipefail

echo "======================================================================"
echo " 1. Operating System & Linux Distribution"
echo "======================================================================"
if [ -f /etc/os-release ]; then
    cat /etc/os-release | grep -E "^(NAME|VERSION|ID)="
else
    uname -a
fi

echo ""
echo "======================================================================"
echo " 2. CPU Model, Physical Cores & Logical Threads"
echo "======================================================================"
if command -v lscpu >/dev/null 2>&1; then
    lscpu | grep -E "^(Architecture|Model name|CPU\(s\)|Thread\(s\) per core|Core\(s\) per socket):"
else
    grep -m 1 "model name" /proc/cpuinfo || true
    echo "Logical CPU cores: $(nproc)"
fi

echo ""
echo "======================================================================"
echo " 3. System Memory (RAM) & Swap Space"
echo "======================================================================"
free -h

echo ""
echo "======================================================================"
echo " 4. Available Disk Storage in Project Workspace"
echo "======================================================================"
df -h .

echo ""
echo "======================================================================"
echo " 5. Software & Bioinformatics Binary Availability"
echo "======================================================================"
for cmd in python3 git conda mamba pytest streamlit fastqc multiqc cellranger; do
    if command -v "$cmd" >/dev/null 2>&1; then
        echo "[FOUND]   $cmd -> $(command -v "$cmd")"
    else
        echo "[MISSING] $cmd (Not currently in PATH)"
    fi
done
echo "======================================================================"
