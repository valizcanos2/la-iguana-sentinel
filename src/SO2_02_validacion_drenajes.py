"""SO2.2 | Comparación de redes de drenaje y sensibilidad del umbral.
Ejecutar: python SO2_02_validacion_drenajes.py --help
No modifica las entradas. Sin referencia, genera únicamente escenarios exploratorios.

Este script permite determinar qué umbral de área contribuyente permite extraer una red hidrográfica que presenta mayor
concordancia espacial con la cartografía del IGAC a escala 1:100.000
"""

from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from rasterio.warp import transform_bounds
from scipy.ndimage import distance_transform_edt
import geopandas as gpd
import pyogrio
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Cambiar estas rutas si los archivos están en otra carpeta.
from rutas import RAIZ as BASE

UMBRAL_CELDAS = [250, 500, 750, 1000, 1500, 2000]
TOLERANCIAS_M = [0, 25, 50, 100]


def banda(src, nombre):
    """Lee por nombre, no por posición; convierte NoData a NaN."""
    if nombre not in src.descriptions:
        raise ValueError(f"Falta banda {nombre} en {src.name}")
    return src.read(src.descriptions.index(nombre) + 1, masked=True, out_dtype="float64").filled(
        np.nan
    )


def abrir_base(path):
    """Comprueba que la cuadrícula sea métrica, sin rotación y con máscara válida."""
    with rasterio.open(path) as src:
        tr, crs = src.transform, src.crs
        if crs is None or not crs.is_projected or crs.linear_units != "metre":
            raise ValueError("Se necesita una proyección en metros.")
        if tr.b != 0 or tr.d != 0 or tr.a <= 0 or tr.e >= 0:
            raise ValueError("Se necesita una cuadrícula norte-arriba sin rotación.")
        basin = banda(src, "basin_mask") == 1
        if not basin.any():
            raise ValueError("Máscara de cuenca vacía.")
        return src.profile.copy(), basin, src.bounds


def carpeta_nueva(path):
    path = Path(path)
    if path.exists() and any(path.iterdir()):
        raise FileExistsError(f"La salida ya contiene archivos: {path}. Use otra carpeta.")
    path.mkdir(parents=True, exist_ok=True)
    return path


def guardar_raster(path, arrays, nombres, profile, dominio, conteo=False):
    """0 es ausencia, no NoData. Se comprueba la exportación releyendo cada banda."""
    nodata = 65535 if conteo else 255
    dtype = "uint16" if conteo else "uint8"
    p = profile.copy()
    p.update(driver="GTiff", count=len(arrays), dtype=dtype, nodata=nodata, compress="deflate")
    with rasterio.open(path, "w", **p) as dst:
        for i, (a, nombre) in enumerate(zip(arrays, nombres), 1):
            if np.any((a[dominio] < 0) | (a[dominio] >= nodata)):
                raise ValueError("Valores fuera de rango.")
            dst.write(np.where(dominio, a, nodata).astype(dtype), i)
            dst.set_band_description(i, nombre)
    with rasterio.open(path) as src:
        assert src.transform == profile["transform"] and src.crs == profile["crs"]
        assert src.descriptions == tuple(nombres)
        for i, a in enumerate(arrays, 1):
            np.testing.assert_array_equal(src.read(i), np.where(dominio, a, nodata).astype(dtype))


def leer_vector(path, profile, bounds, tipo, capa=None):
    """Lee solo el entorno de la cuenca (bbox en CRS original), reproyecta y rasteriza.
    Para SHP nacional evita cargar todos los registros. No adivina un CRS ausente.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Falta {path}. Para SHP se necesita .shp, .shx, .dbf y .prj.")
    if path.suffix.lower() == ".shp":
        faltan = [
            str(path.with_suffix(e))
            for e in (".shx", ".dbf", ".prj")
            if not path.with_suffix(e).is_file()
        ]
        if faltan:
            raise FileNotFoundError("Faltan componentes: " + ", ".join(faltan))
    info = pyogrio.read_info(path, layer=capa)
    if not info["crs"]:
        raise ValueError("La referencia no tiene CRS documentado.")
    bbox = transform_bounds(profile["crs"], info["crs"], *bounds, densify_pts=21)
    gdf = gpd.read_file(path, layer=capa, bbox=bbox, engine="pyogrio", columns=[])
    gdf = gdf[gdf.geometry.notna() & ~gdf.geometry.is_empty].copy()
    if gdf.empty:
        raise ValueError("No hay geometrías en el entorno de la cuenca.")
    aceptados = (
        ["LineString", "MultiLineString"] if tipo == "linea" else ["Polygon", "MultiPolygon"]
    )
    if not gdf.geom_type.isin(aceptados).all():
        raise ValueError(f"Se requieren geometrías de tipo {tipo}. Revise la capa.")
    if not gdf.is_valid.all():
        raise ValueError("Geometrías inválidas: corrija la capa antes de comparar.")
    gdf = gdf.to_crs(profile["crs"])
    # Líneas: algoritmo de rasterización de líneas. Polígonos: centro del píxel.
    arr = (
        rasterize(
            ((geom, 1) for geom in gdf.geometry),
            out_shape=(profile["height"], profile["width"]),
            transform=profile["transform"],
            fill=0,
            dtype="uint8",
            all_touched=False,
        )
        == 1
    )
    return arr, {
        "archivo": str(path),
        "capa": capa,
        "crs_original": info["crs"],
        "geometrias_en_ventana": len(gdf),
        "tipo": tipo,
    }


def distancia(mask, tr):
    """Distancia entre centros de celdas en metros; vacío = distancia infinita."""
    if not mask.any():
        return np.full(mask.shape, np.inf)
    return distance_transform_edt(~mask, sampling=(abs(tr.e), tr.a))


def ratio(a, b):
    return float(a / b) if b else np.nan


def metricas_red(pred, ref, dist_pred, dist_ref, dominio, tolerancia):
    """Coincidencia tolerante bidireccional, basada en píxeles de líneas, no longitud.
    Se mide proporción de cada red dentro de la tolerancia respecto a la otra.
    """
    p = pred & dominio
    r = ref & dominio
    precision = ratio(np.count_nonzero(p & (dist_ref <= tolerancia)), p.sum())
    recall = ratio(np.count_nonzero(r & (dist_pred <= tolerancia)), r.sum())
    f1 = (
        2 * precision * recall / (precision + recall)
        if precision + recall > 0
        else 0.0 if np.isfinite(precision) and np.isfinite(recall) else np.nan
    )

    def estad(d, m, q):
        return float(np.percentile(d[m], q)) if m.any() and np.isfinite(d[m]).all() else np.nan

    return dict(
        pixeles_modelo=int(p.sum()),
        pixeles_ref=int(r.sum()),
        precision_tolerante=precision,
        recall_tolerante=recall,
        f1_tolerante=f1,
        mediana_modelo_a_ref_m=estad(dist_ref, p, 50),
        p95_modelo_a_ref_m=estad(dist_ref, p, 95),
        mediana_ref_a_modelo_m=estad(dist_pred, r, 50),
        p95_ref_a_modelo_m=estad(dist_pred, r, 95),
    )


def ejecutar(
    hidro,
    salida,
    red=None,
    capa=None,
    resolucion_dem=12.5,
    umbrales=UMBRAL_CELDAS,
    tolerancias=TOLERANCIAS_M,
    tolerancia_calibracion=50,
    bloque_m=1000,
    excluir_borde=False,
):
    """Usa acumulación YA calculada. No vuelve a enrutar D8 para cada umbral."""
    if not np.isfinite(resolucion_dem) or resolucion_dem <= 0 or bloque_m <= 0:
        raise ValueError("Resolución y bloque deben ser positivos.")
    umbrales = sorted(set(umbrales))
    tolerancias = sorted(set(tolerancias))
    if not umbrales or min(umbrales) <= 0 or any(int(v) != v for v in umbrales):
        raise ValueError("Umbrales: enteros positivos en celdas nativas.")
    if (
        not tolerancias
        or min(tolerancias) < 0
        or not np.isfinite(tolerancias).all()
        or tolerancia_calibracion not in tolerancias
    ):
        raise ValueError("Tolerancias no negativas; incluir tolerancia de calibración.")
    profile, basin, bounds = abrir_base(hidro)
    with rasterio.open(hidro) as src:
        acc = banda(src, "flow_acc_cells")
        area = banda(src, "flow_area_km2")
        original = banda(src, "stream_mask")
        edge = banda(src, "edge_flag")
    dominio = basin & np.isfinite(acc) & np.isfinite(area) & np.isfinite(edge)
    if excluir_borde:
        dominio &= edge == 0
    if not dominio.any():
        raise ValueError("Dominio de evaluación vacío.")
    if not np.allclose(acc[dominio], np.rint(acc[dominio])):
        raise ValueError("Acumulación no entera: revisar remuestreo.")
    # Comprueba que la resolución declarada es consistente con las unidades de acumulación.
    np.testing.assert_allclose(
        area[dominio], acc[dominio] * resolucion_dem**2 / 1e6, rtol=2e-6, atol=1e-7
    )
    tr = profile["transform"]
    ref = None
    meta = None
    if red is not None:
        if Path(red).suffix.lower() == ".tif":
            with rasterio.open(red) as raster:
                if (raster.crs, raster.transform, raster.shape) != (
                    profile["crs"],
                    tr,
                    basin.shape,
                ):
                    raise ValueError("Grilla IGAC distinta de la exportación de referencia")
                ref = raster.read(1, masked=True).filled(0) == 1
            meta = {"fuente": "IGAC 2022", "archivo": Path(red).name}
        else:
            ref, meta = leer_vector(red, profile, bounds, "linea", capa)
        ref &= dominio
        if not ref.any():
            raise ValueError("La red de referencia no intersecta el dominio válido.")
        dist_ref = distancia(ref, tr)
    salida = carpeta_nueva(salida)
    # Partición espacial fija tipo tablero; se calibra SOLO en unos bloques.
    # Los bloques vecinos no son plenamente independientes: interpretar como holdout interno.
    yy, xx = np.indices(dominio.shape, sparse=True)
    cols = np.floor((tr.c + (xx + 0.5) * tr.a) / bloque_m).astype(int)
    rows = np.floor((tr.f + (yy + 0.5) * tr.e) / bloque_m).astype(int)
    cal = (cols + rows) % 2 == 0
    particiones = {
        "total_descriptivo": dominio,
        "calibracion": dominio & cal,
        "holdout_espacial": dominio & ~cal,
    }
    mapas, resumen, met = [], [], []
    anterior = None
    for u in umbrales:
        pred = dominio & (acc >= u)
        if anterior is not None:
            assert not (pred & ~anterior).any(), "Red no anidada"
        anterior = pred
        if u == 1000:
            # El piloto usa este umbral; si no coincide puede ser otra configuración válida.
            diferencias = int(np.count_nonzero(dominio & (pred != (original == 1))))
        else:
            diferencias = None
        mapas.append(pred)
        resumen.append(
            dict(
                umbral_celdas=int(u),
                area_umbral_km2=u * resolucion_dem**2 / 1e6,
                pixeles_red=int(pred.sum()),
                diferencias_vs_piloto_1000=diferencias,
                pixeles_red_con_alerta=int(np.count_nonzero(pred & (edge == 1))),
            )
        )
        if ref is not None:
            dp = distancia(pred, tr)
            for nombre, dom in particiones.items():
                for tol in tolerancias:
                    met.append(
                        dict(
                            umbral_celdas=int(u),
                            tolerancia_m=tol,
                            particion=nombre,
                            **metricas_red(pred, ref, dp, dist_ref, dom, tol),
                        )
                    )
    pd.DataFrame(resumen).to_csv(salida / "escenarios_red.csv", index=False)
    guardar_raster(
        salida / "redes_umbral.tif", mapas, [f"celdas_{u}" for u in umbrales], profile, dominio
    )
    guardar_raster(
        salida / "particion_espacial.tif",
        [np.where(cal, 1, 2)],
        ["1_calibracion_2_holdout"],
        profile,
        dominio,
    )
    elegido = None
    holdout = None
    if ref is not None:
        df = pd.DataFrame(met)
        df.to_csv(salida / "metricas_red.csv", index=False)
        c = df[
            (df.particion == "calibracion") & (df.tolerancia_m == tolerancia_calibracion)
        ].dropna(subset=["f1_tolerante"])
        if not c.empty:
            # Desempate: umbral menor. El holdout no interviene en la selección.
            elegido = int(
                c.sort_values(["f1_tolerante", "umbral_celdas"], ascending=[False, True])
                .iloc[0]
                .umbral_celdas
            )
            holdout = df[(df.particion == "holdout_espacial") & (df.umbral_celdas == elegido)]
            holdout.to_csv(salida / "holdout_umbral_elegido.csv", index=False)
        guardar_raster(
            salida / "red_referencia.tif", [ref], ["referencia_rasterizada"], profile, dominio
        )
    fig, axes = plt.subplots(2, int(np.ceil(len(mapas) / 2)), figsize=(12, 7), squeeze=False)
    for ax, u, pred in zip(axes.flat, umbrales, mapas):
        ax.imshow(np.where(dominio, 0, np.nan), cmap="Greys", vmin=0, vmax=1)
        ax.imshow(np.ma.masked_where(~pred, pred), cmap="Blues", vmin=0, vmax=1)
        if ref is not None:
            ax.imshow(np.ma.masked_where(~ref, ref), cmap="Oranges", vmin=0, vmax=1, alpha=0.65)
        ax.set_title(f"{u} celdas | {pred.sum():,} píxeles")
        ax.axis("off")
    for ax in list(axes.flat)[len(mapas) :]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(salida / "mapas_red.png", dpi=180)
    plt.close(fig)
    informe = dict(
        referencia=meta,
        validacion_cartografica_ejecutada=ref is not None,
        dominio_pixeles=int(dominio.sum()),
        pixeles_borde=int(np.count_nonzero(dominio & (edge == 1))),
        umbral_celdas_seleccionado=elegido,
        tolerancia_calibracion_m=tolerancia_calibracion,
        area_seleccionada_km2=None if elegido is None else elegido * resolucion_dem**2 / 1e6,
        bloque_m=bloque_m,
        excluir_borde=excluir_borde,
        notas=[
            "Redes derivadas de acumulación alineada por vecino próximo; no se recalcula HAND.",
            "Métricas de píxeles rasterizados, no longitudes ni exactitud topológica.",
            "La escala y completitud de la referencia limitan la interpretación. Tolerancias exploratorias.",
            "Se requiere verificar cobertura, fecha y linaje de la referencia. Holdout espacial interno, no campo.",
            "Reejecutar SO2 original con el umbral elegido antes de usar HAND y distancia.",
        ],
    )
    (salida / "diagnostico_red.json").write_text(
        json.dumps(informe, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(informe, ensure_ascii=False, indent=2))
    return informe


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hidro", type=Path, default=BASE / "SO2_salidas" / "hidro_SO1_10m.tif")
    p.add_argument(
        "--red",
        type=Path,
        default=None,
        help="SHP/GPKG de líneas; omitir para análisis sin referencia",
    )
    p.add_argument("--capa", default=None, help="Nombre de capa si el GPKG contiene varias")
    p.add_argument("--salida", type=Path, default=BASE / "SO2_02_salidas")
    p.add_argument("--resolucion-dem", type=float, default=12.5)
    p.add_argument("--umbrales", nargs="+", type=int, default=UMBRAL_CELDAS)
    p.add_argument("--tolerancias", nargs="+", type=float, default=TOLERANCIAS_M)
    p.add_argument("--tol-cal", type=float, default=50)
    p.add_argument("--bloque-m", type=float, default=1000)
    p.add_argument("--excluir-borde", action="store_true")
    a = p.parse_args()
    ejecutar(
        a.hidro,
        a.salida,
        a.red,
        a.capa,
        a.resolucion_dem,
        a.umbrales,
        a.tolerancias,
        a.tol_cal,
        a.bloque_m,
        a.excluir_borde,
    )
