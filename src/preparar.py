"""06 y 07. Dominio, consolidación y marco de referencia municipal."""

from pathlib import Path
import json, hashlib, sys
import numpy as np
import pandas as pd
import rasterio as rio
from rasterio.features import rasterize, geometry_mask
import geopandas as gpd
from scipy import ndimage as nd
import shapely
from rutas import DATOS, RAIZ as r, SO3 as so, FUENTE as src, EVAL as out


def save(df, name, *, carpeta=out):
    df.to_csv(carpeta / (name + ".csv"), index=False, encoding="utf-8-sig", float_format="%.10g")


def check(ok, label):
    if not ok:
        raise ValueError(label)


def preparar():
    out.mkdir(parents=True, exist_ok=True)
    if not (so / "04_descriptores.tif").exists():
        raise FileNotFoundError("Falta una corrida completa. Ejecuta python src/flujo.py so3")
    paths = [r / "SO2_red_calibrada" / "hidro_SO1_10m.tif", so / "04_descriptores.tif"]
    with rio.open(paths[0]) as s:
        grid = s.crs, s.transform, s.shape
        crs, tr, shape = grid
        dom = s.read(s.descriptions.index("basin_mask") + 1) == 1
        rib = (s.read(s.descriptions.index("riparian_candidate") + 1) == 1) & dom
        profile = dict(
            driver="GTiff",
            width=s.width,
            height=s.height,
            crs=crs,
            transform=tr,
            dtype="uint8",
            compress="deflate",
        )

    def tif(filename, layers):
        with rio.open(out / filename, "w", count=len(layers), **profile) as w:
            for k, (name, arr) in enumerate(layers.items(), 1):
                w.write(arr.astype("uint8"), k)
                w.set_band_description(k, name)

    def mask(g, touch=False):
        return geometry_mask(g.geometry, shape, tr, all_touched=touch, invert=True)

    shp = gpd.read_file(DATOS / "LaIguana.geojson").to_crs(crs)
    center, touch = mask(shp), mask(shp, True)
    tif("AOI_LaIguana_10m.tif", {"basin_mask": dom})
    tif(
        "bordes.tif",
        {
            "centro": center,
            "tocados": touch,
            "diferencia_centro": center ^ dom,
            "diferencia_tocados": touch ^ dom,
        },
    )
    save(
        pd.DataFrame(
            [
                dict(
                    regla=n,
                    celdas=int(a.sum()),
                    km2=a.sum() / 10000,
                    solo_regla=(a & ~dom).sum(),
                    solo_exportada=(dom & ~a).sum(),
                    H5_D100=(rib & a).sum(),
                )
                for n, a in [("exportada", dom), ("centro", center), ("tocados", touch)]
            ]
        ),
        "06_dominio",
    )
    df = pd.read_csv(so / "01_mensual.csv")
    rows = []
    with rio.open(paths[1]) as s:
        check((s.crs, s.transform, s.shape) == grid and s.count == 16, "Descriptores")
        cols = list(s.descriptions)
        check(
            all(c.startswith(("NDVI", "NDMI")) for c in cols[:10])
            and all(c.startswith(("VV", "VH")) for c in cols[10:]),
            "Orden",
        )
        X = s.read(masked=True).filled(np.nan)
        full = np.isfinite(X).all(axis=0)
    for zona, m in zip(["cuenca", "H5_D100", "resto"], [dom, rib, dom & ~rib]):
        a = df[df.zona == zona]
        check(len(a) == 72 and (a.pixeles == m.sum()).all(), zona)
        rows.append(
            dict(
                zona=zona,
                pixeles=m.sum(),
                area_km2=m.sum() / 10000,
                completos=(m & full).sum(),
                pct_completos=100 * (m & full).sum() / m.sum(),
                pixeles_mes=a.pixeles.sum(),
                **{
                    "pct_" + k: 100 * a[k].sum() / a.pixeles.sum()
                    for k in ["S1", "S2", "ambos", "solo_S1", "solo_S2", "ninguno"]
                },
            )
        )
    save(pd.DataFrame(rows), "07_balance")
    tif(
        "soporte.tif",
        {"dominio": dom, "corredor": rib, "completos": full & dom, "faltantes": dom & ~full},
    )
    for path in [
        *so.glob("*.csv"),
        r / "SO2_03_red_calibrada" / "escenarios_riberenos.csv",
        r / "SO2_02_validado" / "holdout_umbral_elegido.csv",
        r / "SO2_02_validado" / "metricas_red.csv",
    ]:
        save(pd.read_csv(path), "base_" + path.stem)
    for year in [2020, 2021]:
        path = r / "SO1_salidas" / f"SO1_LaIguana_{year}-07.tif"
        paths.append(path)
        with rio.open(path) as s:
            check((s.crs, s.transform, s.shape) == grid, "Grilla julio")

            def b(n):
                return s.read(s.descriptions.index(n) + 1, masked=True).filled(np.nan)

            for n in ["NDVI", "NDMI"]:
                v = b(n)
                X = np.concatenate(
                    (X, np.where((b("valid_s2") == 1) & (np.abs(v) <= 1), v, np.nan)[None])
                )
                cols.append(n + "_" + str(year))
    check(
        (src / "ids.json").is_file(),
        "Ejecuta python src/descargar.py antes de generar las muestras",
    )
    ids = set(json.loads((src / "ids.json").read_text()))
    features = {}
    for p in sorted(src.glob("*.geojson")):
        paths.append(p)
        for a in json.loads(p.read_text(encoding="utf8"))["features"]:
            k = a["properties"]["objectid"]
            if k in ids and a["geometry"]:
                features[k] = a
    print("Objetos", len(features), "ausentes", sorted(ids - set(features))[:20])
    check(len(features) == len(ids), "Verificar identificadores de la descarga")
    g = gpd.GeoDataFrame.from_features([features[k] for k in sorted(features)], crs=4326).to_crs(
        crs
    )
    g.geometry = g.geometry.make_valid()
    g = g[g.geometry.intersects(shp.geometry.union_all())].copy()
    g["clase"] = g.nomenclat.map(
        {
            **dict.fromkeys([111, 112], "Tejido"),
            **dict.fromkeys([231, 232, 233], "Pastos"),
            **dict.fromkeys(range(311, 316), "Bosque"),
            323: "Secundaria",
        }
    ).fillna("Excluida")
    lab = rasterize(zip(g.geometry, g.objectid), out_shape=shape, transform=tr, dtype="int32")
    a = np.where(dom, lab, 0)
    inside = (
        nd.minimum_filter(a, 3, mode="constant") == nd.maximum_filter(a, 3, mode="constant")
    ) & (a > 0)
    yy, xx = np.where(inside)
    interior = nd.distance_transform_edt(inside)
    pts = pd.DataFrame(dict(objectid=a[yy, xx], fila=yy, col=xx, profundidad=interior[yy, xx]))
    pts = pts.sort_values(["profundidad", "fila", "col"], ascending=[False, True, True])
    shapes = g.set_index("objectid").geometry
    chosen = []
    for obj, candidates in pts.groupby("objectid"):
        poly = shapes.loc[obj]
        edge = poly.boundary
        for q in candidates.itertuples():
            point = shapely.Point(tr * (q.col + 0.5, q.fila + 0.5))
            dist = edge.distance(point)
            if dist >= 10 and poly.contains(point):
                chosen.append((q.Index, dist))
                break
    pts = pts.loc[[i for i, _ in chosen]].copy()
    pts["dist_borde_m"] = [d for _, d in chosen]
    frame = pd.DataFrame(g[["objectid", "nomenclat", "clase", "cto"]]).merge(
        pts, how="left", on="objectid"
    )
    frame["interior"] = frame.fila.notna()
    save(frame, "08_marco")
    d = frame[frame.interior & (frame.clase != "Excluida")].copy().reset_index(drop=True)
    i, j = d.fila.astype(int).values, d.col.astype(int).values
    d["x"], d["y"] = rio.transform.xy(tr, i, j)
    d["corredor"] = rib[i, j]
    d["centro_shp"] = center[i, j]
    d[cols] = X[:, i, j].T
    for k, cc in [("A", cols[16:18]), ("B", cols[:10]), ("C", cols[:16]), ("julio21", cols[18:])]:
        d[k] = np.isfinite(d[cc]).all(axis=1)
    d["elegible"] = d.A & d.B & d.C
    d["bloque"] = (
        (d.x // 1000).astype(int).astype(str) + "_" + (d.y // 1000).astype(int).astype(str)
    )
    save(d, "08_muestras")
    save(d.loc[d.elegible, ["x", "y", "clase", "objectid", "bloque", "corredor"]], "referencias")
    save(
        d.groupby("clase")[["A", "B", "C", "elegible"]]
        .sum()
        .assign(interiores=d.groupby("clase").size())
        .reset_index(),
        "08_soporte",
    )
    tif("referencia.tif", {"cobertura_municipal": a > 0, "interior_3x3": inside})
    summary = dict(
        referencia=int((a > 0).sum()),
        cuenca=int(dom.sum()),
        corredor=int(rib.sum()),
        referencia_corredor=int((rib & (a > 0)).sum()),
        poligonos=len(g),
        ids=len(ids),
        predictores=cols,
    )
    (out / "metadatos.json").write_text(json.dumps(summary, indent=2))
    save(
        pd.DataFrame(
            [
                dict(
                    ruta=str(p.relative_to(r)), sha256=hashlib.sha256(p.read_bytes()).hexdigest()
                )
                for p in paths
            ]
        ),
        "huellas",
    )
    print(summary)
    print(d.groupby("clase").elegible.agg(["size", "sum"]))


if __name__ == "__main__":
    preparar()
