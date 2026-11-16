"""Re-optimise the wind-vaned design for each stock diameter at a fixed 6 ft length.

    python tube_sizes.py            # writes tube_sizes_6ft.json
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor

from scipy.optimize import differential_evolution

import columna as c

c.LAYOUT = "vane"
L = c.STOCK_6FT


def run(it):
    f = lambda y: c.fitness([L, it] + list(y))
    r = differential_evolution(f, c.BOUNDS[2:], integrality=c.INTEGRALITY[2:], popsize=16, maxiter=70,
                               seed=3, polish=False, tol=1e-6)
    x = [L, it] + [float(v) for v in r.x]
    d = c.describe(x, c.metrics(c.decode(x)))
    d["fitness"] = float(r.fun)
    return d


if __name__ == "__main__":
    out = [run(i) for i in range(len(c.TUBES))]
    for d in out:
        m = d["metrics"]
        print(f"{d['tube']['od_mm'] / 25.4:.1f} in: fit {d['fitness']:7.1f} sound {m['sound_frac']:.0%} "
              f"onset {m['onset_p']:.0%}/{m['onset_dba']:.0f} dBA theta {m['theta_frac']:.0%} deep {m['deep_frac']:.0%} "
              f"mean {m['la_mean']:.0f} dBA mass {m['mass']:.1f} kg | "
              + ", ".join(sorted({r['string'] for r in d['strings']})))
    json.dump(out, open("tube_sizes_6ft.json", "w"), indent=1)
    sys.exit(0)
