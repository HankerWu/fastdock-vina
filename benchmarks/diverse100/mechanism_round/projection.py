"""Add pre-hunt Cartesian observation on a private model copy."""

from pathlib import Path
import sys

p = Path(sys.argv[1]) / "src/lib/monte_carlo.cpp"
s = p.read_text()
before = "    VINA_U_FOR(step, global_steps)"
at = "bfgs_trace::pose('P', step, candidate);"
assert s.count(before) == s.count(at) == 1
p.write_text(
    s.replace(before, "    model projected(m);\n" + before).replace(
        at,
        at
        + """
        projected.set(candidate.c);
        bfgs_trace::result('Q', step, candidate, projected, 0);""",
    )
)
