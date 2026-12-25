"""Pruebas sintéticas reproducibles. No son datos ni validación de La Iguaná.
Ejecutar: python probar_SO2.py. Crea archivos temporales y los elimina al terminar.

Este script verificar que los algoritmos de calibración de drenajes (SO2_02_validacion_drenajes.py) y sensibilidad ribereña (SO2_03_sensibilidad_riberena.py) funcionen correctamente, calculen bien las métricas espaciales y reproyecten sin errores antes de aplicarlos a los datos reales de La Iguaná
"""

from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin
import geopandas as gpd
from shapely.geometry import LineString, box
from SO2_02_validacion_drenajes import ejecutar as redes, distancia, metricas_red
from SO2_03_sensibilidad_riberena import ejecutar as riberas, metricas_poligono, jaccard


def main():
    # 1. Casos analíticos de métricas, con coincidencia exacta y desplazamiento conocido.
    tr = from_origin(0, 50, 10, 10)
    p = np.zeros((5, 5), bool)
    p[:, 1] = True
    r = np.zeros((5, 5), bool)
    r[:, 2] = True
    dom = np.ones((5, 5), bool)
    m = metricas_red(p, r, distancia(p, tr), distancia(r, tr), dom, 0)
    assert m["f1_tolerante"] == 0 and m["mediana_modelo_a_ref_m"] == 10
    m = metricas_red(p, r, distancia(p, tr), distancia(r, tr), dom, 10)
    assert m["f1_tolerante"] == 1

    m = metricas_poligono(
        np.array([[1, 1], [0, 0]], bool), np.array([[1, 0], [1, 0]], bool), np.ones((2, 2), bool)
    )
    assert (m["TP"], m["FP"], m["FN"], m["TN"]) == (1, 1, 1, 1)
    assert m["IoU"] == 1 / 3 and m["F1"] == 0.5
    assert jaccard(p, p, dom) == 1 and jaccard(p, r, dom) == 0

    # 2. Flujo completo con datos simulados y CRS distintos (UTM y Origen Nacional).
    with TemporaryDirectory() as tmp:

        tmp = Path(tmp)
        raster = tmp / "hidro.tif"
        tr = from_origin(424000, 700000, 10, 10)
        yy, xx = np.indices((40, 40))
        basin = np.ones((40, 40), bool)
        basin[0, :] = False
        dist = np.abs(xx - 20) * 10.0
        hand = dist / 10
        acc = np.where(xx == 20, 2000, np.where(np.abs(xx - 20) <= 2, 500, 100)).astype(float)
        edge = np.zeros_like(acc)
        edge[1, 20] = 1
        arrs = [
            acc,
            acc * 12.5**2 / 1e6,
            (acc >= 1000),
            hand,
            dist,
            edge,
            (hand <= 5) & (dist <= 100),
            basin,
        ]
        names = [
            "flow_acc_cells",
            "flow_area_km2",
            "stream_mask",
            "hand_m",
            "distance_stream_m",
            "edge_flag",
            "riparian_candidate",
            "basin_mask",
        ]
        with rasterio.open(
            raster,
            "w",
            driver="GTiff",
            height=40,
            width=40,
            count=len(arrs),
            dtype="float32",
            nodata=-9999,
            crs="EPSG:32618",
            transform=tr,
        ) as out:
            for i, (a, n) in enumerate(zip(arrs, names), 1):
                out.write(np.where(basin, a, -9999).astype("float32"), i)
                out.set_band_description(i, n)
        # Línea por centros de píxel, reproyectada a EPSG:9377 como la referencia nacional.
        linea = tmp / "red.shp"
        gpd.GeoDataFrame(
            geometry=[LineString([(424205, 699605), (424205, 699985)])], crs=32618
        ).to_crs(9377).to_file(linea, index=False)
        # Polígono de referencia coincide con HAND <= 2 y distancia <= 25.
        pol = tmp / "ref.gpkg"
        cob = tmp / "cob.gpkg"
        gpd.GeoDataFrame(geometry=[box(424180, 699600, 424230, 700000)], crs=32618).to_crs(
            9377
        ).to_file(pol, index=False)
        gpd.GeoDataFrame(geometry=[box(424000, 699600, 424400, 700000)], crs=32618).to_crs(
            9377
        ).to_file(cob, index=False)
        out1 = tmp / "red_out"
        out2 = tmp / "rip_out"
        d = redes(
            raster,
            out1,
            linea,
            umbrales=[250, 500, 1000],
            tolerancias=[0, 25],
            tolerancia_calibracion=0,
            bloque_m=100,
        )
        assert d["validacion_cartografica_ejecutada"] and d["umbral_celdas_seleccionado"] == 1000
        df = pd.read_csv(out1 / "metricas_red.csv")
        assert (
            df.query("umbral_celdas==1000 and tolerancia_m==0 and particion=='total_descriptivo'")
            .iloc[0]
            .f1_tolerante
            == 1
        )
        d = riberas(
            raster, out2, pol, cobertura=cob, hands=[2, 5], distancias=[25, 100], bloque_m=100
        )
        assert d["validacion_poligonal_ejecutada"] and d["diferencias_con_banda_piloto"] == 0
        df = pd.read_csv(out2 / "metricas_poligonos.csv")
        assert df.query("escenario=='H2_D25' and particion=='total_descriptivo'").iloc[0].IoU == 1
        # 3. Fallo esperado al faltar geometría o cobertura de interpretación.
        try:
            redes(raster, tmp / "missing", tmp / "no_existe.shp")
        except FileNotFoundError:
            pass
        else:
            raise AssertionError("Debió detectar SHP faltante")
        try:
            riberas(raster, tmp / "missing2", pol)
        except ValueError:
            pass
        else:
            raise AssertionError("Debió exigir cobertura de interpretación")
    print("TODAS LAS PRUEBAS SINTÉTICAS SUPERADAS.")


if __name__ == "__main__":
    main()
