"""Todas las salidas locales permanecen en trabajo/, fuera de Git."""

from pathlib import Path
import os
import json

ROOT = Path(__file__).resolve().parents[1]
DATOS = ROOT / "datos"
RAIZ = Path(os.environ.get("IGUANA_WORK", ROOT / "trabajo")).resolve()
SO1 = RAIZ / "SO1_salidas"
REF = SO1 / "SO1_LaIguana_2020-07.tif"
HIDRO = RAIZ / "SO2_red_calibrada"
CAL = RAIZ / "SO2_02_validado"
RIB = RAIZ / "SO2_03_red_calibrada"
FUENTE = RAIZ / "fuente"
EVAL = RAIZ / "resultados"
ACTIVA = RAIZ / "corrida.txt"
SO3 = RAIZ / "SO3_salidas" / (ACTIVA.read_text().strip() if ACTIVA.exists() else "sin_corrida")


def leer_json(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def inventario_meses():
    meses = {f"{a}-{m:02d}" for a in range(2020, 2026) for m in range(1, 13)}
    nombres = {p.stem.removeprefix("SO1_LaIguana_") for p in SO1.glob("*.tif")}
    return {
        "presentes": sorted(nombres & meses),
        "faltantes": sorted(meses - nombres),
        "extra": sorted(nombres - meses),
    }
