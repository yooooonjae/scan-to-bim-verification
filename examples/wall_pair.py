"""Run the duplicate-wall example without project files or network access."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
from axes import Axis
from intervals import compare
from budget import minimum, network, plan, rank


def wall(label, offset, length_mm):
    return Axis(np.array([0., float(offset)]), np.array([1., 0.]),
                length_mm, 0., 3., label)


def run():
    reference = [wall("R1", 0, 4000), wall("R2", 5, 4000)]
    candidates = [wall("A", 0, 4000), wall("B", 0, 4000), wall("C", 10, 3000)]
    _, _, rows = compare(reference, candidates)
    graph = network(candidates, reference)
    lower_bounds = [r["lower"] for r in rows]
    assert lower_bounds == [0, 0, 3000]
    solutions, _ = plan(graph, rows, 2)
    assert solutions[1] == (3000, (2,))
    assert solutions[2] == (4000, (0, 1))
    for k in (1, 2):
        floor, selected = solutions[k]
        labels = ", ".join(candidates[i].gid for i in selected)
        print(f"Budget {k}  |  {labels}  |  minimum excess {floor / 1000:.3f} m")
    baseline = minimum(graph, rank(lower_bounds, 2))
    assert baseline == 3000
    print(f"Individual ranking at budget 2  |  minimum excess {baseline / 1000:.3f} m")


if __name__ == "__main__":
    run()
