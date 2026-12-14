#!/bin/bash
# Render the existing vector figures and Markdown as an 18 x 24 in portrait PDF.
# To refresh the data figures, run ccsd_amplitudes/slides/make_boss_figs.py from the repo.
set -euo pipefail
cd "$(dirname "$0")"

for figure in figs/{pipeline,heavy_hex_lattice,slotnet,parameter_sizes,layout_heavy_hex,qsd_triptych}.svg; do
  if [[ ! -s "$figure" ]]; then
    printf 'Missing %s; run ccsd_amplitudes/slides/make_boss_figs.py first.\n' "$figure" >&2
    exit 1
  fi
done

NODE="${NODE:-/tmp/node22/bin/node}"
MARP="${MARP:-$HOME/miniconda3/lib/node_modules/@marp-team/marp-cli/marp-cli.js}"
export CHROME_PATH="${CHROME_PATH:-$HOME/.cache/ms-playwright/chromium-1234/chrome-linux64/chrome}"
"$NODE" "$MARP" poster.md --theme-set poster.css --html --allow-local-files --pdf -o poster.pdf

"${PY:-$HOME/miniconda3/bin/python3}" - <<'PY'
import fitz

with fitz.open("poster.pdf") as doc:
    if len(doc) != 1 or tuple(doc[0].rect)[2:] != (1296.0, 1728.0):
        raise SystemExit("Expected a single 18 × 24 inch portrait page.")
    doc[0].get_pixmap(dpi=72).save("poster_preview.png")
    print("Verified 18 × 24 inch portrait PDF; preview saved to poster_preview.png")
PY
