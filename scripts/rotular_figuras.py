"""Agrega a las figuras de docs/fig que dependen de la solubilidad sintética un pie de página con el rótulo
obligatorio (AGENTS.md regla 3: todo dato sintético se rotula como tal).

Es idempotente: marca cada PNG con el metadato `rotulo_solubilidad=sintetica` y no vuelve a rotular las ya marcadas.
Las figuras regeneradas por los notebooks pierden la marca y se rotulan de nuevo.

Uso (siempre DESPUÉS de regenerar figuras):  python scripts/rotular_figuras.py
Excluidas (no usan la solubilidad sintética de planta_sqm): 10_*, 11_* (replay con datos reales), 14_* (economía),
16_* (Mg empírico) y Validacion_Robustez_L_Alanina_vs_KNO3 (otro sistema).
"""
from __future__ import annotations

import re
from pathlib import Path

from matplotlib import font_manager
from PIL import Image, ImageDraw, ImageFont
from PIL.PngImagePlugin import PngInfo

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "docs" / "fig"
EXCLUIDAS = re.compile(r"(10|11|14|16)_|Validacion_Robustez_L_Alanina")
TEXTO = ("SOLUBILIDAD DEL KNO\u2083 SINT\u00c9TICA (placeholder, sin medici\u00f3n de SQM): "
         "sobresaturaci\u00f3n, D50 y resultados del lazo son indicativos, no validados en planta")


def rotular(png: Path) -> bool:
    img = Image.open(png)
    if img.info.get("rotulo_solubilidad") == "sintetica":
        return False
    base = img.convert("RGB")
    w, h = base.size
    tam = max(12, int(w / 85))
    fuente = ImageFont.truetype(font_manager.findfont("DejaVu Sans"), tam)
    while fuente.getlength(TEXTO) > w * 0.97 and tam > 8:     # ajusta para que quepa en el ancho
        tam -= 1
        fuente = ImageFont.truetype(font_manager.findfont("DejaVu Sans"), tam)
    alto = int(tam * 2.2)
    lienzo = Image.new("RGB", (w, h + alto), "white")
    lienzo.paste(base, (0, 0))
    d = ImageDraw.Draw(lienzo)
    d.rectangle([0, h, w, h + alto], fill=(255, 243, 205))
    d.text((w / 2, h + alto / 2), TEXTO, font=fuente, fill=(150, 20, 20), anchor="mm")
    meta = PngInfo()
    meta.add_text("rotulo_solubilidad", "sintetica")
    lienzo.save(png, pnginfo=meta, dpi=img.info.get("dpi", (150, 150)))
    return True


if __name__ == "__main__":
    n = 0
    for png in sorted(FIG.rglob("*.png")):
        if EXCLUIDAS.match(png.name):
            continue
        if rotular(png):
            n += 1
            print("rotulada:", png.relative_to(ROOT))
    print(f"[OK] {n} figura(s) rotulada(s)")
