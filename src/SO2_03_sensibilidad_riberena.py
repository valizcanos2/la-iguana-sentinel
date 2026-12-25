"""SO2.3 | Sensibilidad HAND-distancia y comparación con buffers.
Ejecutar: python SO2_03_sensibilidad_riberena.py --help
Sin polígonos independientes, los resultados son exploratorios, no exactitud.
Este script permite evaluar cómo cambia la delimitación de los corredores ribereños potenciales cuando
modificamos los umbrales de HAND y distancia al drenaje.
"""

from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import label
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Funciones comunes del script anterior (mantener ambos en la misma carpeta).
from SO2_02_validacion_drenajes import (
    banda,
    abrir_base,
    carpeta_nueva,
    guardar_raster,
    leer_vector,
    ratio,
)

from rutas import RAIZ as BASE

HAND_M = [2, 5, 10, 15]
DIST_M = [25, 50, 75, 100, 150]


def jaccard(a, b, dominio):
    """Intersección / unión. Si ambas máscaras están vacías, no está definido."""
    return ratio(np.count_nonzero(dominio & a & b), np.count_nonzero(dominio & (a | b)))


def metricas_poligono(pred, ref, dominio):
    """Matriz de confusión de áreas en una cuadrícula común."""
    tp = int(np.count_nonzero(dominio & pred & ref))
    fp = int(np.count_nonzero(dominio & pred & ~ref))
    fn = int(np.count_nonzero(dominio & ~pred & ref))
    tn = int(np.count_nonzero(dominio & ~pred & ~ref))
    return dict(
        TP=tp,
        FP=fp,
        FN=fn,
        TN=tn,
        IoU=ratio(tp, tp + fp + fn),
        precision=ratio(tp, tp + fp),
        recall=ratio(tp, tp + fn),
        F1=ratio(2 * tp, 2 * tp + fp + fn),
        omision=ratio(fn, tp + fn),
        comision=ratio(fp, tp + fp),
    )


def ejecutar(
    hidro,
    salida,
    referencia=None,
    capa=None,
    cobertura=None,
    capa_cobertura=None,
    hands=HAND_M,
    distancias=DIST_M,
    excluir_borde=False,
    bloque_m=1000,
):
    """No recalcula la red: todas las combinaciones mantienen el mismo drenaje.
    Si se cambia el umbral de acumulación, usar el nuevo GeoTIFF de SO2 original.
    Para validar con polígonos se exige una máscara de cobertura de interpretación:
    fuera de ella, ausencia de un polígono NO significa ausencia de zona ribereña.
    """
    hands = sorted(set(hands))
    distancias = sorted(set(distancias))
    if (
        not hands
        or not distancias
        or not np.isfinite(hands + distancias + [bloque_m]).all()
        or min(hands + distancias) < 0
        or bloque_m <= 0
    ):
        raise ValueError("Umbrales no negativos y bloque positivo.")
    if len(hands) * len(distancias) >= 65535:
        raise ValueError("Demasiados escenarios para el mapa de frecuencia uint16.")
    if (referencia is None) != (cobertura is None):
        raise ValueError(
            "Para validar polígonos indique --referencia y --cobertura (área interpretada)."
        )
    profile, basin, bounds = abrir_base(hidro)
    with rasterio.open(hidro) as src:
        hand = banda(src, "hand_m")
        dist = banda(src, "distance_stream_m")
        edge = banda(src, "edge_flag")
        stream = banda(src, "stream_mask")
        piloto = banda(src, "riparian_candidate")
    # Usar un dominio idéntico para el método propuesto y el buffer; no confundir NaN con cero.
    dominio = basin & np.isfinite(hand) & np.isfinite(dist) & np.isfinite(edge)
    if excluir_borde:
        dominio &= edge == 0
    if not dominio.any():
        raise ValueError("No hay datos válidos.")
    if (hand[dominio] < 0).any() or (dist[dominio] < 0).any():
        raise ValueError("HAND/distancia negativos.")
    if not np.allclose(hand[dominio & (stream == 1)], 0):
        raise ValueError("HAND en cauces no es cero.")
    tr = profile["transform"]
    area_celda = abs(tr.a * tr.e) / 1e6
    # Conectividad de 8 vecinos: especificada para reproducibilidad.
    vecindad = np.ones((3, 3), dtype=bool)
    base = dominio & (hand <= 5) & (dist <= 100)
    diferencia_piloto = int(
        np.count_nonzero(dominio & np.isfinite(piloto) & (base != (piloto == 1)))
    )
    ref = meta = meta_cob = None
    if referencia is not None:
        ref, meta = leer_vector(referencia, profile, bounds, "poligono", capa)
        cob, meta_cob = leer_vector(cobertura, profile, bounds, "poligono", capa_cobertura)
        eval_dom = dominio & cob
        if not (eval_dom & ref).any() or not (eval_dom & ~ref).any():
            raise ValueError(
                "La cobertura interpretada debe incluir ejemplos positivos y negativos válidos."
            )
        yy, xx = np.indices(dominio.shape, sparse=True)
        cal = (
            np.floor((tr.c + (xx + 0.5) * tr.a) / bloque_m).astype(int)
            + np.floor((tr.f + (yy + 0.5) * tr.e) / bloque_m).astype(int)
        ) % 2 == 0
        partes = {
            "total_descriptivo": eval_dom,
            "calibracion": eval_dom & cal,
            "holdout_espacial": eval_dom & ~cal,
        }
    salida = carpeta_nueva(salida)
    mapas = []
    nombres = []
    filas = []
    met = []
    buffers = []
    bnames = []
    bfilas = []
    # Primero las referencias de ancho fijo. Distancia euclidiana al MISMO drenaje.
    for d in distancias:
        buf = dominio & (dist <= d)
        buffers.append(buf)
        bnames.append(f"buffer_{d:g}m")
        bfilas.append(
            dict(distancia_m=d, pixeles=int(buf.sum()), area_km2=float(buf.sum() * area_celda))
        )
    # Diseño factorial completo; no hay necesidad de recalcular HAND para cada combinación.
    for h in hands:
        for d, buf in zip(distancias, buffers):
            mask = buf & (hand <= h)
            assert not (mask & ~buf).any()
            nombre = f"H{h:g}_D{d:g}"
            mapas.append(mask)
            nombres.append(nombre)
            n = int(mask.sum())
            nb = int(buf.sum())
            etiquetas, ncomp = label(mask, structure=vecindad)
            tamanos = np.bincount(etiquetas.ravel())[1:]
            mayor = int(tamanos.max()) if len(tamanos) else 0
            filas.append(
                dict(
                    escenario=nombre,
                    HAND_m=h,
                    distancia_m=d,
                    pixeles=n,
                    area_km2=n * area_celda,
                    porcentaje_cuenca=100 * n / int(basin.sum()),
                    porcentaje_dominio=100 * n / int(dominio.sum()),
                    componentes_8=int(ncomp),
                    mayor_componente_km2=mayor * area_celda,
                    jaccard_piloto=jaccard(mask, base, dominio),
                    buffer_area_km2=nb * area_celda,
                    area_excluida_por_HAND_km2=(nb - n) * area_celda,
                    porcentaje_buffer_excluido=100 * ratio(nb - n, nb),
                    jaccard_buffer=jaccard(mask, buf, dominio),
                    pixeles_alerta_borde=int(np.count_nonzero(mask & (edge == 1))),
                )
            )
            if ref is not None:
                for part, dom in partes.items():
                    met.append(
                        dict(
                            escenario=nombre,
                            HAND_m=h,
                            distancia_m=d,
                            metodo="HAND_distancia",
                            particion=part,
                            **metricas_poligono(mask, ref, dom),
                        )
                    )
    # Comparar cada buffer una sola vez, sobre los mismos datos y particiones.
    if ref is not None:
        for d, buf in zip(distancias, buffers):
            for part, dom in partes.items():
                met.append(
                    dict(
                        escenario=f"B{d:g}",
                        HAND_m=np.nan,
                        distancia_m=d,
                        metodo="buffer",
                        particion=part,
                        **metricas_poligono(buf, ref, dom),
                    )
                )
    df = pd.DataFrame(filas)
    # Controles de monotonicidad: aumentar HAND o distancia no puede reducir el área.
    tabla = df.pivot(index="HAND_m", columns="distancia_m", values="pixeles").values
    assert (np.diff(tabla, axis=0) >= 0).all() and (np.diff(tabla, axis=1) >= 0).all()
    frecuencia = np.sum(mapas, axis=0, dtype=np.uint16)
    assert int(frecuencia.sum()) == int(df.pixeles.sum())
    # Matriz de Jaccard entre todos los escenarios (simétrica, diagonal 1 si no vacío).
    matriz = pd.DataFrame(
        [[jaccard(a, b, dominio) for b in mapas] for a in mapas], index=nombres, columns=nombres
    )
    np.testing.assert_allclose(matriz.values, matriz.values.T, equal_nan=True)
    matriz.to_csv(salida / "jaccard_escenarios.csv", index_label="escenario")
    df.to_csv(salida / "escenarios_riberenos.csv", index=False)
    pd.DataFrame(bfilas).to_csv(salida / "buffers.csv", index=False)
    guardar_raster(salida / "escenarios_HAND_distancia.tif", mapas, nombres, profile, dominio)
    guardar_raster(salida / "buffers.tif", buffers, bnames, profile, dominio)
    guardar_raster(
        salida / "frecuencia_seleccion.tif",
        [frecuencia],
        ["numero_escenarios"],
        profile,
        dominio,
        conteo=True,
    )
    elegidos = {}
    if ref is not None:
        m = pd.DataFrame(met)
        m.to_csv(salida / "metricas_poligonos.csv", index=False)
        for metodo in ["HAND_distancia", "buffer"]:
            c = m[(m.metodo == metodo) & (m.particion == "calibracion")].dropna(subset=["IoU"])
            if not c.empty:
                elegido = (
                    c.sort_values(["IoU", "escenario"], ascending=[False, True]).iloc[0].escenario
                )
                elegidos[metodo] = elegido
        m[(m.particion == "holdout_espacial") & m.escenario.isin(elegidos.values())].to_csv(
            salida / "holdout_seleccion.csv", index=False
        )
        guardar_raster(
            salida / "referencia_poligonal.tif", [ref], ["referencia"], profile, eval_dom
        )
        guardar_raster(
            salida / "cobertura_evaluacion.tif", [eval_dom], ["cobertura"], profile, dominio
        )
    # Gráfica 1: sensibilidad de superficie y proporción de buffer descartada por HAND.
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    for h in hands:
        sub = df[df.HAND_m == h]
        axes[0].plot(sub.distancia_m, sub.area_km2, "o-", label=f"HAND ≤ {h:g} m")
        axes[1].plot(
            sub.distancia_m, sub.porcentaje_buffer_excluido, "o-", label=f"HAND ≤ {h:g} m"
        )
    axes[0].plot(distancias, [r["area_km2"] for r in bfilas], "k--", label="Solo distancia")
    for ax in axes:
        ax.set_xlabel("Distancia máxima (m)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)
    axes[0].set_ylabel("Área candidata (km²)")
    axes[1].set_ylabel("Área del buffer excluida (%)")
    fig.savefig(salida / "sensibilidad_area.png", dpi=180)
    plt.close(fig)
    # Gráfica 2: frecuencia de selección (robustez a parámetros, NO probabilidad ecológica).
    fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")
    extent = [bounds.left, bounds.right, bounds.bottom, bounds.top]
    im = ax.imshow(
        np.where(dominio, frecuencia / len(mapas) * 100, np.nan),
        extent=extent,
        cmap="viridis",
        vmin=0,
        vmax=100,
    )
    ax.set_xlabel("Este (m)")
    ax.set_ylabel("Norte (m)")
    fig.colorbar(im, ax=ax, label="% de escenarios que seleccionan la celda")
    fig.savefig(salida / "mapa_estabilidad.png", dpi=180)
    plt.close(fig)
    informe = dict(
        escenarios=len(mapas),
        buffers=len(buffers),
        pixeles_cuenca=int(basin.sum()),
        pixeles_validos=int(dominio.sum()),
        pixeles_excluidos=int((basin & ~dominio).sum()),
        pixeles_alerta_borde=int((dominio & (edge == 1)).sum()),
        piloto_H5_D100_area_km2=float(base.sum() * area_celda),
        diferencias_con_banda_piloto=diferencia_piloto,
        excluir_borde=excluir_borde,
        referencia=meta,
        cobertura=meta_cob,
        validacion_poligonal_ejecutada=ref is not None,
        seleccion_calibracion=elegidos,
        notas=[
            "Sensibilidad condicional a la red de drenaje fija.",
            "Los buffers son umbrales de distancia ráster, no buffers vectoriales exactos.",
            "Frecuencia de selección no es probabilidad de restauración ni exactitud.",
            "Área de la cuenca inferida de basin_mask; comprobar con SHP original.",
            "Validación requiere polígonos independientes y cobertura con negativos interpretados.",
        ],
    )
    (salida / "diagnostico_riberas.json").write_text(
        json.dumps(informe, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(informe, indent=2, ensure_ascii=False))
    return informe


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hidro", type=Path, default=BASE / "SO2_salidas" / "hidro_SO1_10m.tif")
    p.add_argument("--salida", type=Path, default=BASE / "SO2_03_salidas")
    p.add_argument(
        "--referencia", type=Path, help="Polígonos ribereños interpretados independientemente"
    )
    p.add_argument("--capa", default=None)
    p.add_argument(
        "--cobertura",
        type=Path,
        help="Polígonos del área completamente interpretada (positivos y negativos)",
    )
    p.add_argument("--capa-cobertura", default=None)
    p.add_argument("--hands", nargs="+", type=float, default=HAND_M)
    p.add_argument("--distancias", nargs="+", type=float, default=DIST_M)
    p.add_argument("--excluir-borde", action="store_true")
    p.add_argument("--bloque-m", type=float, default=1000)
    a = p.parse_args()
    ejecutar(
        a.hidro,
        a.salida,
        a.referencia,
        a.capa,
        a.cobertura,
        a.capa_cobertura,
        a.hands,
        a.distancias,
        a.excluir_borde,
        a.bloque_m,
    )
