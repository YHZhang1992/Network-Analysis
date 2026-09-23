# Biological network analysis

General workflow for co-expression, regulatory, protein-interaction, and user-defined networks. The canonical portable runner validates edge semantics and produces node connectivity/hub summaries. Original WGCNA, GNET2, and STRING research scripts remain under `src/legacy/`.

## Quick start

```bash
python workflow.py --input examples/input.csv --config config/workflow.json --output output
python -m unittest discover -s tests -v
```

Record whether edges are directed, the meaning and scale of weights, identifier mapping, filtering thresholds, and the interaction/reference version. Treat exploratory hubs and modules as hypotheses until independently validated.
