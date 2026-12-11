#!/usr/bin/env python3
"""
okf_lint.py — Validador minimo de conformidad OKF v0.1 (sin dependencias externas).

Comprueba:
  1) Todo archivo .md que NO sea reservado (index.md, log.md) debe tener
     frontmatter YAML parseable y un campo `type` no vacio.  -> ERROR si falla.
  2) Enlaces markdown internos a archivos .md inexistentes.   -> AVISO (OKF
     permite enlaces rotos, asi que NO invalidan el bundle).

Uso:
    python3 okf_lint.py ruta/al/bundle/okf

Salida: codigo 0 si el bundle es conforme; 1 si hay errores de conformidad.
Seguridad: solo lee archivos de texto. No accede a la red ni ejecuta contenido.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

RESERVED = {"index.md", "log.md"}
LINK_RE = re.compile(r"\[[^\]]*\]\(([^)]+)\)")


def extract_frontmatter(text: str) -> str | None:
    """Devuelve el bloque de frontmatter (sin los '---') o None si no existe."""
    lines = text.splitlines()
    if not lines or lines[0].strip() != "---":
        return None
    for i in range(1, len(lines)):
        if lines[i].strip() == "---":
            return "\n".join(lines[1:i])
    return None  # apertura sin cierre


def has_nonempty_type(frontmatter: str) -> bool:
    """True si hay una clave `type:` de nivel superior con valor no vacio."""
    for line in frontmatter.splitlines():
        m = re.match(r"^type\s*:\s*(.*)$", line)
        if m:
            value = m.group(1).strip().strip("'\"")
            return bool(value)
    return False


def main(bundle: Path) -> int:
    if not bundle.is_dir():
        print(f"ERROR: '{bundle}' no es un directorio.")
        return 1

    md_files = sorted(bundle.rglob("*.md"))
    if not md_files:
        print(f"AVISO: no se encontraron archivos .md en '{bundle}'.")

    errors = 0
    warnings = 0

    for path in md_files:
        rel = path.relative_to(bundle)
        text = path.read_text(encoding="utf-8")

        # 1) Conformidad de conceptos (archivos no reservados)
        if path.name not in RESERVED:
            fm = extract_frontmatter(text)
            if fm is None:
                print(f"ERROR  {rel}: sin frontmatter YAML.")
                errors += 1
            elif not has_nonempty_type(fm):
                print(f"ERROR  {rel}: falta el campo `type` (o esta vacio).")
                errors += 1

        # 2) Enlaces internos rotos (solo aviso)
        for target in LINK_RE.findall(text):
            link = target.split("#")[0].strip()
            if not link or "://" in link or link.startswith("mailto:"):
                continue  # enlaces externos o anclas: se ignoran
            if link.endswith(".md"):
                resolved = (path.parent / link).resolve()
                if not resolved.exists():
                    print(f"AVISO  {rel}: enlace roto -> {link}")
                    warnings += 1

    print("-" * 48)
    print(f"Archivos .md revisados : {len(md_files)}")
    print(f"Errores de conformidad : {errors}")
    print(f"Avisos (enlaces)       : {warnings}")
    print("RESULTADO: bundle CONFORME con OKF v0.1." if errors == 0
          else "RESULTADO: NO conforme — corrige los errores.")
    return 1 if errors else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Uso: python3 okf_lint.py ruta/al/bundle/okf")
        raise SystemExit(2)
    raise SystemExit(main(Path(sys.argv[1])))
