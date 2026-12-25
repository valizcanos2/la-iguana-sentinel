"""SO2 La Iguaná: análisis hidrológico estático, independiente de GEE.
Este script permite transformar el modelo digital de elevación (DEM) en un conjunto de variables que describen
la estructura del drenaje, las unidades de aporte y las características topográficas de los corredores
ribereños potenciales.
"""

from pathlib import Path
import argparse, heapq, json, math
import numpy as np
import rasterio
from rasterio.windows import from_bounds, Window
from rasterio.warp import reproject, Resampling, transform_bounds
from scipy.ndimage import binary_erosion, distance_transform_edt
from numba import njit
import xarray as xr

from rutas import RAIZ as BASE

DR = np.array([0, 1, 1, 1, 0, -1, -1, -1], dtype=np.int32)
DC = np.array([1, 1, 0, -1, -1, -1, 0, 1], dtype=np.int32)
NODATA = -9999.0


@njit
def inundar(z, valid, borde):
    """Priority-Flood: rellena depresiones desde bordes y conserva el padre de cada celda."""
    h, w = z.shape
    f = z.ravel().copy()
    visto = np.zeros(h * w, np.bool_)
    padre = np.full(h * w, -1, np.int32)
    orden = np.empty(np.sum(valid), np.int32)
    cola = [(np.float32(0), np.int32(-1))]
    cola.pop()
    for r in range(h):
        for c in range(w):
            if borde[r, c]:
                i = np.int32(r * w + c)
                visto[i] = True
                heapq.heappush(cola, (f[i], i))
    pos = 0
    while cola:
        nivel, i = heapq.heappop(cola)
        orden[pos] = i
        pos += 1
        r, c = i // w, i % w
        for k in range(8):
            rr, cc = r + DR[k], c + DC[k]
            if rr < 0 or rr >= h or cc < 0 or cc >= w or not valid[rr, cc]:
                continue
            j = np.int32(rr * w + cc)
            if visto[j]:
                continue
            visto[j] = True
            padre[j] = i
            f[j] = max(f[j], nivel)
            heapq.heappush(cola, (f[j], j))
    if pos != len(orden):
        raise ValueError("Celdas no alcanzadas")
    return f, padre, orden


@njit
def d8(f, padre, orden, valid, dx):
    """D8: máxima pendiente descendente. En planos sigue el padre de inundación.
    Dirección codificada E=1, SE=2, S=4, SW=8, W=16, NW=32, N=64, NE=128.
    0 significa salida del dominio, no NoData.
    """
    h, w = valid.shape
    down = np.full(h * w, -1, np.int32)
    direction = np.zeros(h * w, np.uint8)
    for i in orden:
        r, c = i // w, i % w
        best = 0.0
        for k in range(8):
            rr, cc = r + DR[k], c + DC[k]
            if rr < 0 or rr >= h or cc < 0 or cc >= w or not valid[rr, cc]:
                continue
            j = rr * w + cc
            dist = dx * (math.sqrt(2.0) if DR[k] != 0 and DC[k] != 0 else 1.0)
            s = (f[i] - f[j]) / dist
            if s > best:
                best = s
                down[i] = j
                direction[i] = 1 << k
        if down[i] < 0 and padre[i] >= 0:
            j = padre[i]
            down[i] = j
            for k in range(8):
                if j // w - r == DR[k] and j % w - c == DC[k]:
                    direction[i] = 1 << k
                    break
    return down, direction


@njit
def acumular(down, orden, borde):
    """Cada celda aporta una unidad. Propaga la alerta de truncamiento de borde."""
    acc = np.zeros(len(down), np.int64)
    edge = borde.ravel().copy()
    rank = np.full(len(down), -1, np.int32)
    for k in range(len(orden)):
        rank[orden[k]] = k
        acc[orden[k]] = 1
    for i in orden[::-1]:
        j = down[i]
        if j >= 0:
            if rank[j] >= rank[i]:
                raise ValueError("Flujo no acíclico")
            acc[j] += acc[i]
            edge[j] = edge[j] or edge[i]
    return acc, edge


@njit
def tramos(down, orden, acc, f, umbral):
    """Identifica tramos entre confluencias y sus áreas directas de aporte.
    HAND: diferencia de cota acondicionada al primer cauce aguas abajo.
    No se trata de subcuencas acumuladas anidadas de un punto de salida elegido.
    """
    stream = acc >= umbral
    upstream = np.zeros(len(down), np.int32)
    links = np.zeros(len(down), np.int32)
    n = 0
    for i in orden[::-1]:
        if not stream[i]:
            continue
        if upstream[i] != 1:
            n += 1
            links[i] = n
        j = down[i]
        if j >= 0 and stream[j]:
            upstream[j] += 1
            links[j] = links[i]
    catch = links.copy()
    hand = np.full(len(down), np.nan, np.float32)
    drain = np.full(len(down), np.nan, np.float32)
    for i in orden:
        if stream[i]:
            drain[i] = f[i]
            hand[i] = 0
        elif down[i] >= 0:
            j = down[i]
            catch[i] = catch[j]
            drain[i] = drain[j]
            if np.isfinite(drain[i]):
                hand[i] = max(0.0, f[i] - drain[i])
    return stream, links, catch, hand, n


UNITS = {
    "dem_native_m": "m",
    "dem_filled_m": "m",
    "fill_depth_m": "m",
    "slope_native_deg": "degree",
    "flow_direction_d8": "D8_code",
    "flow_acc_cells": "native_cells",
    "flow_area_km2": "km2",
    "hand_m": "m",
    "distance_stream_m": "m",
    "stream_link_id": "identifier",
    "subcatchment_id": "identifier",
}


def guardar(path, capas, tr, crs, mask):
    """GeoTIFF multibanda: conserva nombres, unidades, proyección y NoData."""
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=mask.shape[0],
        width=mask.shape[1],
        count=len(capas),
        dtype="float32",
        crs=crs,
        transform=tr,
        nodata=NODATA,
        compress="deflate",
        tiled=True,
    ) as dst:
        for b, (name, a) in enumerate(capas.items(), 1):
            dst.write(np.where(mask & np.isfinite(a), a, NODATA).astype("float32"), b)
            dst.set_band_description(b, name)
            dst.update_tags(b, units=UNITS.get(name, "0_or_1"))


def ejecutar(
    dem,
    referencia,
    salida=BASE / "SO2_salidas",
    margen_m=2000.0,
    area_km2=0.15625,
    hand_max=5.0,
    distancia_max=100.0,
):
    """Calcula hidrología a resolución nativa; alinea resultados a SO1 al final.
    Los umbrales son iniciales y deben calibrarse con referencias independientes.
    """
    if (
        not np.all(np.isfinite([margen_m, area_km2, hand_max, distancia_max]))
        or min(margen_m, hand_max, distancia_max) < 0
        or area_km2 <= 0
    ):
        raise ValueError("Parámetros inválidos")
    salida = Path(salida)
    salida.mkdir(parents=True, exist_ok=True)
    native = salida / "hidro_nativo.tif"
    final = salida / "hidro_SO1_10m.tif"
    informe = salida / "diagnostico_SO2.json"
    if any(p.exists() for p in (native, final, informe)):
        raise FileExistsError("Use otra carpeta de salida")
    # 1. Una imagen mensual sirve como plantilla. Elevation, no NDVI, define la máscara.
    with rasterio.open(referencia) as ref:
        if "elevation" not in ref.descriptions:
            raise ValueError("Falta banda elevation")
        rc, rt, shape, rb = ref.crs, ref.transform, (ref.height, ref.width), ref.bounds
        ref_z = ref.read(
            ref.descriptions.index("elevation") + 1, masked=True, out_dtype="float32"
        ).filled(np.nan)
        basin = np.isfinite(ref_z)
    if not basin.any() or rc is None or not rc.is_projected or rc.linear_units != "metre":
        raise ValueError("Referencia inválida")
    # 2. Leer solo una ventana rectangular ampliada, sin aplicar el recorte irregular.
    with rasterio.open(dem) as src:
        t = src.transform
        crs = src.crs
        if (
            crs is None
            or not crs.is_projected
            or crs.linear_units != "metre"
            or t.b != 0
            or t.d != 0
            or t.a <= 0
            or t.e >= 0
            or not np.isclose(t.a, -t.e)
        ):
            raise ValueError("DEM debe tener CRS en metros y celdas cuadradas sin rotación")
        dx = t.a
        b = transform_bounds(rc, crs, *rb, densify_pts=21)
        win = from_bounds(b[0] - margen_m, b[1] - margen_m, b[2] + margen_m, b[3] + margen_m, t)
        c0 = max(0, math.floor(win.col_off))
        r0 = max(0, math.floor(win.row_off))
        c1 = min(src.width, math.ceil(win.col_off + win.width))
        r1 = min(src.height, math.ceil(win.row_off + win.height))
        if c1 <= c0 or r1 <= r0:
            raise ValueError("Sin intersección DEM/SO1")
        win = Window(c0, r0, c1 - c0, r1 - r0)
        tr = src.window_transform(win)
        z = src.read(1, window=win, masked=True, out_dtype="float32").filled(np.nan)
    valid = np.isfinite(z)

    def align(a, method=Resampling.nearest):
        dest = np.full(shape, np.nan, np.float32)
        reproject(
            np.where(valid & np.isfinite(a), a, NODATA).astype("float32"),
            dest,
            src_transform=tr,
            src_crs=crs,
            src_nodata=NODATA,
            dst_transform=rt,
            dst_crs=rc,
            dst_nodata=np.nan,
            resampling=method,
        )
        return dest

    if np.any(basin & ~np.isfinite(align(z))):
        raise ValueError("DEM no cubre toda la máscara SO1")
    print("Ventana DEM:", z.shape, "resolución:", dx, flush=True)
    # 3. Relleno de depresiones, D8 y acumulación. No suavizamos el relieve.
    borde = valid & ~binary_erosion(valid, structure=np.ones((3, 3), bool), border_value=0)
    f, padre, orden = inundar(z, valid, borde)
    down, direction = d8(f, padre, orden, valid, dx)
    acc, edge = acumular(down, orden, borde)
    outlets = orden[down[orden] < 0]
    assert int(acc[outlets].sum()) == int(valid.sum()), "No se conserva área aportante"
    assert np.all(f[orden] >= z.ravel()[orden]), "Relleno reduce cotas"
    # 4. Umbral de área en km² convertido a número de celdas NATIVAS.
    umbral = max(1, math.ceil(area_km2 * 1e6 / (dx * dx) - 1e-10))
    stream, links, catch, hand, n = tramos(down, orden, acc, f, umbral)
    if not stream.any():
        raise ValueError("Sin cauces: revisar umbral")
    assert np.all(links[stream] > 0) and np.all(hand[stream] == 0)
    h, w = z.shape
    R = lambda a: a.reshape(h, w)
    dist = distance_transform_edt(~R(stream), sampling=(dx, dx)).astype("float32")
    gy, gx = np.gradient(z, dx, dx)
    slope = np.degrees(np.arctan(np.hypot(gx, gy))).astype("float32")
    # 5. Zona ribereña candidata: intersección de HAND y distancia al cauce.
    rip = np.where(
        np.isfinite(R(hand)),
        ((R(hand) <= hand_max) & (dist <= distancia_max)).astype("float32"),
        np.nan,
    )
    capas = {
        "dem_native_m": z,
        "dem_filled_m": R(f),
        "fill_depth_m": R(f) - z,
        "slope_native_deg": slope,
        "flow_direction_d8": R(direction),
        "flow_acc_cells": R(acc),
        "flow_area_km2": R(acc) * dx * dx / 1e6,
        "stream_mask": R(stream),
        "stream_link_id": R(links),
        "subcatchment_id": R(catch),
        "hand_m": R(hand),
        "distance_stream_m": dist,
        "edge_flag": R(edge),
        "riparian_candidate": rip,
    }
    print("Hidrología verificada. Exportando y alineando...", flush=True)
    # 6. Guardar el dominio nativo y una copia temática alineada por vecino próximo.
    # No remuestrear dirección D8: el enrutamiento pertenece a la cuadrícula nativa.
    aligned = {name: align(a) for name, a in capas.items() if name != "flow_direction_d8"}
    aligned["basin_mask"] = basin.astype("float32")
    guardar(native, capas, tr, crs, valid)
    guardar(final, aligned, rt, rc, basin)
    # 7. Verificar todas las bandas exportadas, máscara y cuadrícula exactas.
    with rasterio.open(final) as s:
        assert s.crs == rc and s.transform == rt and (s.height, s.width) == shape
        for b, name in enumerate(aligned, 1):
            a = s.read(b, masked=True).filled(np.nan)
            assert np.all(~np.isfinite(a[~basin]))
            np.testing.assert_array_equal(a[basin], aligned[name][basin])
    I = lambda a: a[basin]
    ids = I(aligned["subcatchment_id"])
    ids = ids[np.isfinite(ids) & (ids > 0)]
    edges = int(np.sum(I(aligned["edge_flag"]) == 1))
    diff = I(align(z, Resampling.bilinear) - ref_z)
    report = {
        "native_resolution_m": dx,
        "native_crs": str(crs),
        "native_shape": list(z.shape),
        "native_valid_cells": int(valid.sum()),
        "margin_m": margen_m,
        "threshold_cells": umbral,
        "threshold_km2": umbral * dx * dx / 1e6,
        "hand_max_m": hand_max,
        "distance_max_m": distancia_max,
        "filled_cells": int(np.sum(valid & (R(f) > z))),
        "max_fill_depth_m": float(np.nanmax(R(f) - z)),
        "native_stream_links": int(n),
        "native_outlets": len(outlets),
        "flow_conservation_ok": True,
        "aligned_shape": list(shape),
        "aligned_crs": str(rc),
        "aligned_transform": list(rt)[:6],
        "basin_cells": int(basin.sum()),
        "basin_area_km2": float(basin.sum() * abs(rt.a * rt.e - rt.b * rt.d) / 1e6),
        "basin_edge_flag_cells": edges,
        "basin_edge_flag_pct": 100 * edges / int(basin.sum()),
        "basin_stream_cells": int(np.sum(I(aligned["stream_mask"]) == 1)),
        "basin_riparian_candidate_cells": int(np.sum(I(aligned["riparian_candidate"]) == 1)),
        "basin_hand_missing_cells": int(np.sum(~np.isfinite(I(aligned["hand_m"])))),
        "basin_no_stream_link_cells": int(np.sum(I(aligned["subcatchment_id"]) == 0)),
        "basin_link_catchment_count": int(len(np.unique(ids))),
        "dem_vs_SO1_elevation_rmse_m": float(np.sqrt(np.nanmean(diff**2))),
        "grid_and_values_verified": True,
        "notes": [
            "Máscara inferida de elevation finita; comprobar con SHP original.",
            "ID 0: sin asignación. Áreas directas por tramo, no subcuencas anidadas.",
            "HAND usa DEM rellenado. Red y corredores candidatos sin validación de campo.",
            "edge_flag=1: posible aporte truncado. Ampliar dominio y comparar.",
            "No reenrutar a 10 m; verificar procedencia, datum vertical y resolución efectiva del DEM.",
        ],
    }
    informe.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False), flush=True)
    return final


def abrir_hidro(path=BASE / "SO2_salidas" / "hidro_SO1_10m.tif", ds_so1=None):
    """Abre atributos estáticos (y,x) y opcionalmente los integra con SO1."""
    with rasterio.open(path) as s:
        tr = s.transform
        crs = s.crs
        data = s.read(masked=True).filled(np.nan)
        x = tr.c + (np.arange(s.width) + 0.5) * tr.a
        y = tr.f + (np.arange(s.height) + 0.5) * tr.e
        hidro = xr.Dataset(
            {
                name: (
                    ("y", "x"),
                    data[i],
                    {
                        "units": UNITS.get(name, "0_or_1"),
                        "grid_mapping": "spatial_ref",
                        "role": "static",
                    },
                )
                for i, name in enumerate(s.descriptions)
            },
            coords={"x": x, "y": y},
            attrs={"crs": str(crs)},
        )
        hidro.coords["spatial_ref"] = xr.DataArray(
            0,
            attrs={
                "spatial_ref": crs.to_wkt(),
                "crs_wkt": crs.to_wkt(),
                "GeoTransform": " ".join(map(str, tr.to_gdal())),
            },
        )
    if ds_so1 is None:
        return hidro
    if rasterio.crs.CRS.from_user_input(ds_so1.attrs["crs"]) != crs:
        raise ValueError("CRS distintos")
    if not np.array_equal(ds_so1.x.values, x) or not np.array_equal(ds_so1.y.values, y):
        raise ValueError("Cuadrículas distintas")
    return xr.merge(
        [ds_so1, hidro.drop_vars("spatial_ref")],
        join="exact",
        compat="no_conflicts",
        combine_attrs="override",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dem", type=Path, default=BASE / "AP_26112_FBS_F0110_RT1.dem.tif")
    p.add_argument(
        "--referencia", type=Path, default=BASE / "SO1_salidas" / "SO1_LaIguana_2020-07.tif"
    )
    p.add_argument("--salida", type=Path, default=BASE / "SO2_salidas")
    p.add_argument("--margen", type=float, default=2000.0)
    p.add_argument("--area", type=float, default=0.15625, help="km²")
    p.add_argument("--hand", type=float, default=5.0, help="m")
    p.add_argument("--distancia", type=float, default=100.0, help="m")
    a = p.parse_args()
    ejecutar(a.dem, a.referencia, a.salida, a.margen, a.area, a.hand, a.distancia)
