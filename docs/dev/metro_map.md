# Metro map

The pipeline overview diagram in [`README.md`](../../README.md) is generated with [`nf-metro`](https://github.com/seqeralabs/nf-metro) from a single Mermaid-style source file.

## Files

- Source: [`assets/metro_map.mmd`](../../assets/metro_map.mmd)
- Static adaptive SVG (light and dark): [`docs/images/nf-cmgg-preprocessing_metro_map.svg`](../images/nf-cmgg-preprocessing_metro_map.svg)
- Static PNG (light): [`docs/images/nf-cmgg-preprocessing_metro_map.png`](../images/nf-cmgg-preprocessing_metro_map.png)
- Animated adaptive SVG (embedded in `README.md`): [`docs/images/nf-cmgg-preprocessing_metro_map_animated.svg`](../images/nf-cmgg-preprocessing_metro_map_animated.svg)

## Updating and regenerating

Install the development environment (`pixi.toml` provides `nf-metro >= 3.0.0`):

```bash
pixi install
```

Edit [`assets/metro_map.mmd`](../../assets/metro_map.mmd), then regenerate all three assets from the repository root:

```bash
pixi run nf-metro render assets/metro_map.mmd \
    -o docs/images/nf-cmgg-preprocessing_metro_map.svg \
    --x-spacing 70 \
    --strict

pixi run nf-metro render assets/metro_map.mmd \
    -o docs/images/nf-cmgg-preprocessing_metro_map.png \
    --raster-width 2265 \
    --mode light \
    --x-spacing 70 \
    --strict

pixi run nf-metro render assets/metro_map.mmd \
    -o docs/images/nf-cmgg-preprocessing_metro_map_animated.svg \
    --animate \
    --x-spacing 70 \
    --strict
```

Omit `--mode` when rendering the SVG outputs so `nf-metro` emits adaptive `light-dark()` styles and both light and dark logos. Pass `--mode light` for the raster PNG.

Ensure both generated SVG files end with a trailing newline before committing (required by pre-commit):

```bash
# macOS
sed -i '' -e '$a\' docs/images/nf-cmgg-preprocessing_metro_map.svg docs/images/nf-cmgg-preprocessing_metro_map_animated.svg

# Linux
sed -i -e '$a\' docs/images/nf-cmgg-preprocessing_metro_map.svg docs/images/nf-cmgg-preprocessing_metro_map_animated.svg
```

Inspect `docs/images/nf-cmgg-preprocessing_metro_map.png` visually after any edit to confirm there are no line crossings, clipped labels, or layout regressions.

## Intentional simplifications

The metro map is a high-level overview rather than a 1:1 Nextflow process DAG. The following details are intentionally condensed for readability:

- **DNA aligners**: `bowtie2`, `bwamem`, `bwamem2`, `bwamem3`, `dragmap`, `snap`, and `strobealign` are grouped into a single `DNA aligners` station.
- **Duplicate marking**: `bamsormadup`, `samtools markdup`, and coordinate sorting are grouped under `Markdup`.
- **UMI consensus (`fgumi`)**: The 6-step `fgumi` + SNAP chain (`extract`/`sort`, raw `SNAP` + `zipper`/`sort`, `merge`, `group`, `simplex`, `filter`, and consensus `SNAP` + `zipper`/`sort`) is condensed into `fgumi extract & SNAP` and `fgumi consensus & SNAP`.
- **Checksums and optional inputs**: `MD5SUM` outputs are summarized on the `CRAM + CRAI/MD5` terminus (and unaligned FASTQ checksums are omitted); optional `--genelists` BED files feeding `panelcoverage` are omitted to avoid extra off-track crossings.
- **MultiQC edges**: Upstream metrics from `fastp`, `Markdup`, and `fgumi group` also feed `MultiQC`, but only the terminal stage edges are drawn to keep routing crossing-free.
