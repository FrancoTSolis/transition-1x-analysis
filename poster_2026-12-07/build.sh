#!/bin/bash
# Copies the figures into figs/ and renders poster.pdf (48 x 36 in) plus a 1/4-scale PNG preview.
# Needs Node >= 22.12 for marp-cli 4.5 and a Chrome; the paths below are the scratch installs on scai2.
set -e
cd "$(dirname "$0")"
R=..
mkdir -p figs
cp $R/ccsd_amplitudes/slides/fig_v5_sizes.png $R/ccsd_amplitudes/slides/fig_brandon_convergence.png figs/
cp $R/ccsd_amplitudes/slides/fig_qsd_poster.png figs/ 2>/dev/null || echo "fig_qsd_poster.png not made yet"
cp $R/orbital_ordering/figs/fig_pareto.png $R/orbital_ordering/slides/figs/slide_fig1_topologies.png figs/
NODE=${NODE:-/tmp/node22/bin/node}
MARP=${MARP:-/home/fts/miniconda3/lib/node_modules/@marp-team/marp-cli/marp-cli.js}
export CHROME_PATH=${CHROME_PATH:-/home/fts/.cache/ms-playwright/chromium-1234/chrome-linux64/chrome}
$NODE $MARP poster.md --theme-set poster.css --html --allow-local-files --pdf -o poster.pdf
${PY:-/home/fts/miniconda3/bin/python3} -c "
import fitz
p = fitz.open('poster.pdf')[0]
p.get_pixmap(dpi=24).save('poster_preview.png')
print('page', p.rect.width / 72, 'x', p.rect.height / 72, 'in -> poster_preview.png')
"
