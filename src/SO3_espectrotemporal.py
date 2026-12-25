"""SO3 de La Iguaná. Solo lectura de SO1 y SO2. Salidas separadas por corrida."""

from pathlib import Path
from datetime import datetime
import json, warnings, itertools, platform
import numpy as np
import pandas as pd
import rasterio as rio
from rasterio.windows import Window

from scipy.stats import spearmanr
import dask, xarray
from crear_cubo_xarray import abrir_cubo

V = ["NDVI", "NDMI", "VV_db", "VH_db", "VH_VV"]
QA = ["valid_s2", "valid_s1", "valid_both"]
EXTRA = ["angle", "EVI", "nobs_s2", "nobs_s1"]
FECHAS = pd.date_range("2020-01-01", periods=72, freq="MS")
ZONAS = ["cuenca", "H5_D100", "resto"]


def exigir(ok, msg):
    if not ok:
        raise ValueError(msg)


def guardar(df, path):
    df.to_csv(path, index=False, encoding="utf-8-sig", float_format="%.9g")


def hidrologia(cfg):
    # Misma red y misma máscara que en el análisis de SO2.
    m = cfg.leer_json(cfg.HIDRO / "diagnostico_SO2.json")
    c = cfg.leer_json(cfg.CAL / "diagnostico_red.json")
    exigir(
        c["validacion_cartografica_ejecutada"]
        and m["threshold_cells"] == c["umbral_celdas_seleccionado"] == 1500
        and m["hand_max_m"] == 5
        and m["distance_max_m"] == 100,
        "Esta implementación reproduce H5/D100 y la red de 1.500 celdas. Revisa SO2.",
    )
    with rio.open(cfg.HIDRO / "hidro_SO1_10m.tif") as s:

        def b(n):
            return s.read(s.descriptions.index(n) + 1, masked=True).filled(np.nan)

        dom = b("basin_mask") == 1
        rib = (b("riparian_candidate") == 1) & dom
        exigir(
            np.array_equal(rib, dom & (b("hand_m") <= 5) & (b("distance_stream_m") <= 100)),
            "H5/D100 inconsistente",
        )
        exigir(
            dom.sum() == m["basin_cells"] and rib.sum() == m["basin_riparian_candidate_cells"],
            "Conteos SO2 incorrectos",
        )
        p = s.profile.copy()
        exigir(s.crs.to_epsg() == 32618 and s.res == (10, 10), "Revisar sistema de coordenadas")
    return p, [dom, rib, dom & ~rib]


def leer_mes(path, p, zonas, orden=None):
    with rio.open(path) as s:
        exigir(
            (s.crs, s.transform, s.shape) == (p["crs"], p["transform"], zonas[0].shape),
            f"Cuadrícula distinta en {path}",
        )
        nombres = s.descriptions if any(s.descriptions) else orden
        exigir(nombres is not None, "Faltan nombres de bandas y manifiesto")

        def b(n):
            return s.read(nombres.index(n) + 1, masked=True, out_dtype="float32").filled(np.nan)

        exigir(
            np.array_equal(np.isfinite(b("elevation")), zonas[0]), f"Máscara distinta en {path}"
        )
        a = {n: b(n) for n in V + QA + EXTRA}
    return a


def limpiar(a):
    # Cada sensor conserva sus propios meses. No se rellenan huecos.
    for j, n in enumerate(V):
        v = a[n]
        ok = (a[QA[int(j >= 2)]] == 1) & np.isfinite(v)
        if j < 2:
            ok &= np.abs(v) <= 1
        if j == 4:
            ok &= v > 0
        a[n] = np.where(ok, v, np.nan).astype("float32")
    return a


def auditoria(cfg):
    p, zonas = hidrologia(cfg)
    inv = cfg.inventario_meses()
    print("Meses encontrados:", len(inv["presentes"]), "/ 72")
    for k, v in inv.items():
        if k != "presentes" and v:
            print(k, v)
    exigir(
        not any(inv[k] for k in inv if k != "presentes"),
        "Completa o corrige SO1 antes del análisis.",
    )
    exigir((cfg.SO1 / "manifest.json").is_file(), "Falta SO1_salidas/manifest.json")
    ds = abrir_cubo(cfg.SO1, chunk=128)
    exigir(
        np.array_equal(ds.time.values, FECHAS.values),
        "Se requiere enero de 2020 a diciembre de 2025",
    )
    t = p["transform"]
    exigir(
        np.array_equal(ds.x.values, t.c + (np.arange(p["width"]) + 0.5) * t.a)
        and np.array_equal(ds.y.values, t.f + (np.arange(p["height"]) + 0.5) * t.e),
        "Coordenadas incompatibles",
    )
    out = cfg.RAIZ / "SO3_salidas" / datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    out.mkdir(parents=True, exist_ok=False)
    print("Resultados:", out)
    filas = []
    archivos = json.loads(ds.attrs["source_files"])
    for fecha, path in zip(FECHAS, archivos):
        a = leer_mes(path, p, zonas, json.loads(ds.attrs["band_order"]))
        dom = zonas[0]
        o, r, amb = [a[n] == 1 for n in QA]
        exigir(all(np.isin(a[n][dom], [0, 1]).all() for n in QA), f"QA no binaria {fecha}")
        exigir(np.array_equal((o & r)[dom], amb[dom]), f"valid_both inconsistente {fecha}")
        for flag, n in [(o, "nobs_s2"), (r, "nobs_s1")]:
            exigir(
                np.array_equal(flag[dom], a[n][dom] >= 2), f"Inconsistencia en {n} para {fecha}"
            )
        for z, mask in zip(ZONAS, zonas):
            fila = dict(fecha=str(fecha.date()), zona=z, pixeles=int(mask.sum()))
            for nombre, x in zip(
                ["S2", "S1", "ambos", "solo_S1", "solo_S2", "ninguno"],
                [o, r, o & r, r & ~o, o & ~r, ~(o | r)],
            ):
                fila[nombre] = int((mask & x).sum())
            fila["EVI_abs_mayor_2"] = int((o & mask & (np.abs(a["EVI"]) > 2)).sum())
            for n in V[:2]:
                fila[n + "_fuera_rango"] = int((mask & o & (np.abs(a[n]) > 1)).sum())
            filas.append(fila)
        limpiar(a)
        for fila, mask in zip(filas[-3:], zonas):
            for n in V + ["angle"]:
                x = a[n][mask & (r if n == "angle" else True)]
                x = x[np.isfinite(x)]
                fila[n + "_n"] = len(x)
                for q, val in zip(
                    [25, 50, 75], np.percentile(x, [25, 50, 75]) if len(x) else [np.nan] * 3
                ):
                    fila[n + "_p" + str(q)] = val
        if fecha.month == 12:
            print("Auditoría hasta", fecha.year, flush=True)
    df = pd.DataFrame(filas)
    guardar(df, out / "01_mensual.csv")
    guardar(
        df.assign(mes=df.fecha.str[5:7])
        .groupby(["zona", "mes"])[[n + "_p50" for n in V + ["angle"]]]
        .median()
        .reset_index(),
        out / "02_ciclo_zonal.csv",
    )
    guardar(
        df.assign(anio=df.fecha.str[:4])
        .groupby(["zona", "anio"])[
            ["pixeles", "S2", "S1", "ambos", "solo_S1", "solo_S2", "ninguno"]
        ]
        .sum()
        .reset_index(),
        out / "03_pixel_meses.csv",
    )
    print("Mediana de cobertura mensual por zona (%)")
    print(
        df[["S2", "S1", "ambos", "solo_S1"]]
        .div(df.pixeles, axis=0)
        .mul(100)
        .groupby(df.zona)
        .median()
        .round(2)
    )
    return ds, p, zonas, out, df


def sen(x):
    # Filas = seis años y 12 meses. Solo se comparan meses homólogos.
    y = x.reshape(6, 12, -1)
    pendientes = np.concatenate(
        [(y[j] - y[i]) / (j - i) for i, j in itertools.combinations(range(6), 2)]
    )
    return np.nanmedian(pendientes, axis=0)


def calcular(x, optica, minimo, repeticiones):
    # x tiene forma (72, píxeles de la ventana dentro de la cuenca).
    y = x.reshape(6, 12, -1)
    n = np.isfinite(x).sum(0)
    rep = np.isfinite(y).sum(0)
    ciclo = np.nanmedian(y, axis=0)
    ciclo[rep < repeticiones] = np.nan
    apto = (n >= minimo) & (rep.min(0) >= repeticiones)
    q = np.nanpercentile(x, [10, 25, 50, 75, 90], axis=0)
    d = {"mediana": q[2], "IQR": q[3] - q[1]}
    if optica:
        d.update(P10=q[0], P90=q[4])
    # La pendiente requiere además observaciones al principio y al final.
    extremos = (np.isfinite(y[0]).sum(0) >= 6) & (np.isfinite(y[-1]).sum(0) >= 6)
    tendencia = sen(x)
    tendencia[~(apto & extremos)] = np.nan
    if optica:
        d["Sen_anual"] = tendencia
    for v in d.values():
        v[~apto] = np.nan
    return d, ciclo, n, rep.min(0), tendencia


def escribir(path, p, capas):
    with rio.open(
        path,
        "w",
        driver="GTiff",
        height=p["height"],
        width=p["width"],
        crs=p["crs"],
        transform=p["transform"],
        dtype="float32",
        count=len(capas),
        nodata=-9999,
        tiled=True,
        compress="deflate",
    ) as s:
        for k, (nombre, x) in enumerate(capas.items(), 1):
            s.write(np.where(np.isfinite(x), x, -9999).astype("float32"), k)
            s.set_band_description(k, nombre)
    with rio.open(path) as s:
        exigir(
            s.descriptions == tuple(capas) and s.transform == p["transform"],
            "Error de exportación",
        )
        for k, x in enumerate(capas.values(), 1):
            np.testing.assert_array_equal(
                s.read(k, masked=True).filled(np.nan), x.astype("float32")
            )


def mapas(estado, minimo=48, repeticiones=3):
    ds, p, zonas, out, df = estado
    exigir(1 <= minimo <= 72 and 2 <= repeticiones <= 6, "Soporte temporal inválido")
    exigir(
        not (out / "04_descriptores.tif").exists(),
        "Repite primero la auditoría para otra corrida",
    )
    dom = zonas[0]
    mapas16 = {}
    soporte = {}
    ciclos = {}
    radar = {}

    def poner(grupo, k, valor, ij):
        if k not in grupo:
            grupo[k] = np.full(dom.shape, np.nan, "float32")
        grupo[k][ij] = valor

    # Una ventana por vez. Dask lee los 72 meses sin cargar la microcuenca completa.
    for y in range(0, p["height"], 128):
        for x in range(0, p["width"], 128):
            mask = dom[y : y + 128, x : x + 128]
            if not mask.any():
                continue
            i, j = np.where(mask)
            ij = (i + y, j + x)
            bloque = ds[V + QA[:2]].isel(y=slice(y, y + 128), x=slice(x, x + 128))
            with dask.config.set(scheduler="synchronous"):
                bloque = bloque.compute()
            a = limpiar({n: bloque[n].values[:, mask] for n in bloque.data_vars})
            for k, n in enumerate(V):
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore", message="All-NaN slice encountered")
                    d, ciclo, total, rep, trend = calcular(a[n], k < 2, minimo, repeticiones)
                for nombre, v in d.items():
                    poner(mapas16, n + "_" + nombre, v, ij)
                for m, v in enumerate(ciclo, 1):
                    poner(ciclos, f"{n}_M{m:02}", v, ij)
                poner(soporte, n + "_meses", total, ij)
                poner(soporte, n + "_min_repeticiones", rep, ij)
                if k >= 2:
                    poner(radar, n + "_Sen_anual", trend, ij)
            for nombre, cond in [
                ("ambos", (a["valid_s1"] == 1) & (a["valid_s2"] == 1)),
                ("solo_S1", (a["valid_s1"] == 1) & (a["valid_s2"] == 0)),
            ]:
                poner(soporte, nombre, cond.sum(0), ij)
        print("Filas procesadas:", min(y + 128, p["height"]), "/", p["height"], flush=True)
    for nombre, g in [
        ("04_descriptores", mapas16),
        ("05_soporte", soporte),
        ("06_ciclos", ciclos),
        ("07_tendencias_radar", radar),
    ]:
        escribir(out / (nombre + ".tif"), p, g)
    resumen = []
    for z, mask in zip(ZONAS, zonas):
        for n, v in {**mapas16, **radar}.items():
            a = v[mask & np.isfinite(v)]
            q = np.percentile(a, [10, 50, 90]) if len(a) else [np.nan] * 3
            resumen.append(
                dict(
                    zona=z,
                    variable=n,
                    n=len(a),
                    total=mask.sum(),
                    P10=q[0],
                    mediana=q[1],
                    P90=q[2],
                )
            )
    guardar(pd.DataFrame(resumen), out / "08_resumen_espacial.csv")
    # Correlación de rangos entre descriptores en píxeles comunes. Sin inferencia de independencia.
    comunes = dom.copy()
    for v in mapas16.values():
        comunes &= np.isfinite(v)
    if comunes.sum() > 2:
        pd.DataFrame({k: v[comunes] for k, v in mapas16.items()}).corr(method="spearman").to_csv(
            out / "09_redundancia.csv"
        )
    meta = dict(
        meses=72,
        umbral_red=1500,
        referencia="H5_D100",
        minimo=minimo,
        repeticiones=repeticiones,
        extremos_meses=6,
        pixeles_comunes=int(comunes.sum()),
        python=platform.python_version(),
        versiones={m.__name__: m.__version__ for m in (np, pd, rio, xarray, dask)},
        variables=list(mapas16),
    )
    (out / "parametros.json").write_text(json.dumps(meta, indent=2), encoding="utf8")
    print("Píxeles con los 16 descriptores:", comunes.sum())
    return mapas16, soporte, radar


def tendencias(estado):
    # Evaluación exploratoria de las medianas de cada zona. Las permutaciones
    # conservan juntos los meses de cada año. Interpretar con cautela si hay dependencia.
    _, _, _, out, df = estado
    filas = []
    pares = list(itertools.combinations(range(6), 2))
    ordenes = np.array(list(itertools.permutations(range(6))))
    for z in ZONAS:
        sub = df[df.zona == z]
        for n in V:
            v = sub[n + "_p50"].to_numpy().copy()
            v[sub[n + "_n"].values < 0.5 * sub.pixeles.values] = np.nan
            y = v.reshape(6, 12)
            idx = np.isfinite(y).sum(0) >= 3
            y[:, ~idx] = np.nan
            row = dict(
                zona=z,
                variable=n,
                meses_validos=np.isfinite(y).sum(),
                meses_calendario=idx.sum(),
                Sen_anual=np.nan,
                rho_lag1=np.nan,
                p_permutacion=np.nan,
                Sen_min_sin_un_anio=np.nan,
                Sen_max_sin_un_anio=np.nan,
            )
            if (
                idx.all()
                and np.isfinite(y).sum() >= 48
                and np.isfinite(y[[0, -1]]).sum(1).min() >= 6
            ):
                row["Sen_anual"] = sen(y.reshape(72, 1))[0]
                valores = []
                for a in range(6):
                    sin = y.copy()
                    sin[a] = np.nan
                    valores.append(sen(sin.reshape(72, 1))[0])
                row.update(Sen_min_sin_un_anio=min(valores), Sen_max_sin_un_anio=max(valores))
                resid = y - np.arange(6)[:, None] * row["Sen_anual"]
                r = (resid - np.nanmedian(resid, axis=0)).ravel()
                ok = np.isfinite(r[1:]) & np.isfinite(r[:-1])
                if ok.sum() >= 12 and np.std(r[1:][ok]) > 0 and np.std(r[:-1][ok]) > 0:
                    row["rho_lag1"] = np.corrcoef(r[1:][ok], r[:-1][ok])[0, 1]
                # Estadístico de signos estacional. Incluye el orden observado.
                scores = sum(
                    np.nansum(np.sign(y[ordenes[:, j]] - y[ordenes[:, i]]), axis=1)
                    for i, j in pares
                )
                row["p_permutacion"] = np.mean(abs(scores) >= abs(scores[0]))
            filas.append(row)
    t = pd.DataFrame(filas)
    t["p_Bonferroni"] = (15 * t.p_permutacion).clip(upper=1)
    guardar(t, out / "10_tendencias_zonales.csv")
    return t


def complemento(estado, resultados):
    # Cuántos píxeles conservaría cada criterio de soporte, por variable.
    _, _, zonas, out, df = estado
    soporte = resultados[1]
    filas = []
    pares = []
    for z, mask in zip(ZONAS, zonas):
        for n in V:
            for corte in [36, 48, 60]:
                ok = (
                    (soporte[n + "_meses"] >= corte)
                    & (soporte[n + "_min_repeticiones"] >= 3)
                    & mask
                )
                filas.append(
                    dict(
                        zona=z,
                        variable=n,
                        min_meses=corte,
                        n=int(ok.sum()),
                        porcentaje=100 * ok.sum() / mask.sum(),
                    )
                )
        # Asociación descriptiva entre series zonales, descontando su ciclo típico.
        g = df[df.zona == z]
        anom = {}
        for n in V + ["angle"]:
            x = g[n + "_p50"].values.copy().reshape(6, 12)
            x[(g[n + "_n"].values < 0.5 * g.pixeles.values).reshape(6, 12)] = np.nan
            x[:, np.isfinite(x).sum(0) < 3] = np.nan
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                anom[n] = (x - np.nanmedian(x, axis=0)).ravel()
        for i, j in itertools.product(V[:2] + ["angle"], V[2:]):
            a, b = anom[i], anom[j]
            ok = np.isfinite(a) & np.isfinite(b)
            rho = np.nan
            if ok.sum() >= 24 and np.ptp(a[ok]) > 0 and np.ptp(b[ok]) > 0:
                rho = spearmanr(a[ok], b[ok])[0]
            pares.append(dict(zona=z, serie_1=i, serie_2=j, meses_comunes=ok.sum(), rho=rho))
    guardar(pd.DataFrame(filas), out / "15_sensibilidad_soporte.csv")
    guardar(pd.DataFrame(pares), out / "16_asociacion_zonal.csv")
    return pd.DataFrame(pares)
