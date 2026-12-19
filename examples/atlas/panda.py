# Infer a weighted network from synthetic expression and abstract priors.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: python examples/atlas/panda.py
# Requires: netZooPy.

# Tested in a separate Python 3.12 environment:
# python -m pip install "netZooPy==0.11.0" "pandas<3" "setuptools<81"
from pathlib import Path
import numpy as np
from netZooPy.panda import Panda

out = Path("atlas_panda")
out.mkdir(exist_ok=True)
rng = np.random.default_rng(1729)
nodes = [f"F{i:02}" for i in range(30)]
sources = [f"S{i}" for i in range(6)]
values = rng.normal(size=(30, 45)) + rng.normal(size=(3, 45)).repeat(10, axis=0)
with (out / "values.tsv").open("w") as stream:
    for name, row in zip(nodes, values):
        print(name, *row, sep="\t", file=stream)
with (out / "prior.tsv").open("w") as stream:
    for j, node in enumerate(nodes):
        for i in (j % 6, (j + 2) % 6):
            print(sources[i], node, 1, sep="\t", file=stream)
with (out / "links.tsv").open("w") as stream:
    for i, name in enumerate(sources):
        print(name, sources[(i+1) % 6], 1, sep="\t", file=stream)
model = Panda(*(str(out / name) for name in ("values.tsv","prior.tsv","links.tsv")),
              modeProcess="intersection", save_tmp=False, save_memory=False)
weights = model.panda_network
assert weights.shape == (6, 30) and np.isfinite(weights.to_numpy()).all()
weights.to_csv(out / "weights.csv")
print(weights.iloc[:3, :4])

