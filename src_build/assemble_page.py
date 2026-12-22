#!/usr/bin/env python3
"""Assemble main/index.html from src_build/{head.html, core.js, ui.js}."""
from pathlib import Path

here = Path(__file__).resolve().parent
head = (here / "head.html").read_text(encoding="utf-8")
cut = head.index('<div class="app" id="app">')
doc = (
    '<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
    '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n'
    + head[:cut]
    + "</head>\n<body>\n"
    + head[cut:]
    + '<script src="india_water_data.js"></script>\n'
    + "<script>\n" + (here / "core.js").read_text(encoding="utf-8") + "\n</script>\n"
    + "<script>\n" + (here / "ui.js").read_text(encoding="utf-8") + "\n</script>\n"
    + "</body>\n</html>\n"
)
out = here.parent / "index.html"
out.write_text(doc, encoding="utf-8")
print("wrote", out, f"{len(doc):,} bytes")
