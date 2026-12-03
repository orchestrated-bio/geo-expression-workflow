# White paper

- **[How to trust AI for bioinformatics](whitepaper.md)** (December 2026) · [PDF](How-to-Trust-AI-for-Bioinformatics.pdf)
- **[Technical supplement](technical-supplement.md)** · [Benchmark results (644 runs)](benchmark-results/README.md) · [Figures](images/) · [Worked examples](../worked-examples/README.md)

## Rebuilding figures and PDF

All SVG figures read directly from the benchmark TSVs and worked-example tables in this repository. Regenerate the SVG figures and PDF with:

```sh
python3 whitepaper/build_whitepaper.py
```
