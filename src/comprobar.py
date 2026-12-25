"""Pruebas con datos sintéticos y controles contra los resultados publicados."""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import rutas as cfg


def comparar(p, esperado=None):
    base = cfg.ROOT / "referencia" / (esperado or p.name)
    pd.testing.assert_frame_equal(
        pd.read_csv(p),
        pd.read_csv(base),
        check_dtype=False,
        check_exact=False,
        rtol=1e-6,
        atol=1e-8,
    )
    print("Coincide", base.name)


def pruebas():
    from SO3_espectrotemporal import calcular

    meses = np.arange(72)
    serie = ((meses % 12) * 0.01 + (meses // 12) * 0.02).reshape(-1, 1)
    datos = np.column_stack([serie, serie, serie])
    # La segunda columna pierde soporte en enero. La tercera pierde el primer año.
    datos[:48:12, 1] = np.nan
    datos[:12, 2] = np.nan
    desc, _, n, rep, pendiente = calcular(datos, True, 48, 3)
    np.testing.assert_allclose(pendiente, [0.02, np.nan, np.nan], equal_nan=True)
    np.testing.assert_equal(n, [72, 68, 60])
    np.testing.assert_equal(rep, [6, 2, 5])
    np.testing.assert_equal(np.isfinite(desc["mediana"]), [True, False, True])
    with rasterio.open(cfg.DATOS / "igac.tif") as s:
        np.testing.assert_equal((s.read(1) == 1).sum(), 5793)
    inventario = cfg.leer_json(cfg.DATOS / "archivos.json")
    np.testing.assert_equal(len(inventario), 72)
    np.testing.assert_equal(len(cfg.leer_json(cfg.DATOS / "manifest.json")["band_order"]), 28)
    src = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, IGUANA_WORK=tmp, MPLBACKEND="Agg")
        for cmd in [["probar_SO2.py"], ["flujo.py", "demo"]]:
            subprocess.run([sys.executable, *cmd], env=env, cwd=src, check=True)
        demo = Path(tmp) / "demo"
        comparar(demo / "09_comparacion.csv")
        comparar(demo / "09_clases.csv")
        for prueba, minimo in [("principal", 200), ("bloques2", 400)]:
            folds = pd.read_csv(demo / f"09_pliegues_{prueba}.csv")
            if folds.min_m.min() < minimo or folds.n_prueba.sum() != 1202:
                raise ValueError("Separación o tamaño de muestra incorrectos")
    print("Pruebas superadas")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--completo",
        action="store_true",
        help="Verifica también los productos calculados en trabajo/",
    )
    if p.parse_args().completo:
        comparar(cfg.CAL / "metricas_red.csv")
        comparar(cfg.RIB / "escenarios_riberenos.csv")
        for path in sorted((cfg.ROOT / "referencia").glob("[0-9]*.csv")):
            carpeta = (
                cfg.EVAL if path.name in ["09_comparacion.csv", "09_clases.csv"] else cfg.SO3
            )
            comparar(carpeta / path.name)
    else:
        pruebas()
