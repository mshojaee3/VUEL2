from pathlib import Path
import ford

input_file = Path(__file__).parent / "src" / "vuel.f"
output_file = Path(__file__).parent / "src" / "vuel.f90"

with open(input_file, "r") as f:
    fixed = f.readlines()

free = ford.fixed2free2.convertToFree(fixed)

with open(output_file, "w") as f:
    for line in free:
        f.write(line)
