"""Run exact coordinate and arithmetic checks with only the Python standard library."""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent

def run(name, expected=None, args=()):
    cmd = [sys.executable, "-E", "-B", "-S", name, *args]
    out = subprocess.run(cmd, check=True, cwd=HERE, stdout=subprocess.PIPE, text=True)
    print(out.stdout, end="", flush=True)
    if expected and out.stdout != (HERE / expected).read_text():
        raise RuntimeError(f"Result does not match {expected}")

if __name__ == "__main__":
    run("atomic_check.py")
    run("plucker.py", args=("--exact",))
    run("haar_identity.py")
    run("power_triple.py")
    run("haar_triple.py")
    run("small_power.py", args=("--exact",))
    run("disk_active.py")
    run("atomic_jets.py")
    run("atomic_triple_check.py")
    run("drift_mini.py")
    run("drift_mixing.py")
    run("drift_filter.py")
    run("drift_verify.py", "drift-verified.txt")
    run("drift_second.py", "drift-relaxed.txt")
    run("drift_bluestein.py", "drift-blue.txt")
