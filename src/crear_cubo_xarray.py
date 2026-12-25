"""Cubo xarray/Dask a partir de los GeoTIFF mensuales de SO1.

Uso en notebook:
    from crear_cubo_xarray import abrir_cubo, stack_temporal
    ds = abrir_cubo()  # Lectura diferida; no carga el cubo completo en RAM.
    ndvi = ds['NDVI'].sel(time='2020-01-01')
    X = stack_temporal(ds)  # (time, variable, y, x), sin QA ni topografía.

Uso en terminal: python crear_cubo_xarray.py
Valida todos los meses, genera catálogo e informe y comprueba una ventana real.
Exportación opcional: python crear_cubo_xarray.py --zarr ruta/cubo.zarr
La exportación requiere zarr y numcodecs; el acceso directo no los necesita.

Motor encargado de ensamblar todos los rasters GeoTIFF mensuales de teledetección (SO1) en un único cubo
multidimensional xarray respaldado por Dask, permitiéndote procesar toda la serie temporal sin cargar decenas
de gigabytes en la memoria RAM.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import dask
import dask.array as da
import numpy as np
import rasterio
from rasterio.windows import Window
import xarray as xr

from rutas import (
    SO1 as DEFAULT_INPUT,
)  # Define SO1_salidas como la carpeta de entrada por defecto

STATIC = (
    "elevation",
    "slope",
)  # Identifica las variables topográficas que no cambian en el tiempo y pueden guardarse en 2D (y, x)
QA = (
    "nobs_s2",
    "nobs_s1",
    "valid_s2",
    "valid_s1",
    "valid_both",
)  # Separa las bandas de control de calidad y conteo de observaciones ópticas (Sentinel-2) y de radar (Sentinel-1)
FEATURES = (
    "NDVI",
    "EVI",
    "NDMI",
    "NDRE",
    "CI_RE",
    "NBR",
    "VV_db",
    "VH_db",
    "VH_VV",
)  # Lista los predictores espectrales y de retrodispersión radar principales
PATTERN = re.compile(
    r"^SO1_LaIguana_(\d{4}-\d{2})\.tiff?$", re.IGNORECASE
)  # Expresión regular que exige que todos los archivos tengan exactamente el formato SO1_LaIguana_YYYY-MM.tif (o .tiff)


def _leer_float(src, indexes, window=None):
    """Preserva ceros válidos; nodata y máscara interna pasan a NaN."""
    return src.read(indexes=indexes, window=window, masked=True, out_dtype="float32").filled(
        np.nan
    )


def inspeccionar_carpeta(folder=DEFAULT_INPUT, *, comprobar_estaticas=True):
    """Rechaza fechas faltantes/duplicadas y cuadrículas o bandas incompatibles.

    La igualdad estática se verifica en TODOS los píxeles, no mediante muestras.
    Solo se retienen en RAM dos pares de bandas estáticas durante esta revisión.
    """
    folder = Path(folder).resolve()
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8-sig"))
    bands = manifest["band_order"]
    if len(bands) != len(set(bands)) or not set(STATIC + QA).issubset(bands):
        raise ValueError(
            "Bandas duplicadas o faltan bandas estáticas/de calidad en manifest.json"
        )
    expected = np.array(manifest["months"], dtype="datetime64[D]")
    if len(set(expected.tolist())) != len(expected):
        raise ValueError("Fechas duplicadas en manifest.months")
    if np.any(expected != expected.astype("datetime64[M]").astype("datetime64[D]")):
        raise ValueError("Las fechas del manifiesto deben ser inicios de mes")
    expected = np.sort(expected)
    continuous = np.arange(
        expected[0].astype("datetime64[M]"), expected[-1].astype("datetime64[M]") + 1
    ).astype("datetime64[D]")
    if not np.array_equal(expected, continuous):
        raise ValueError("El calendario del manifiesto no es mensual continuo")
    found = {}
    for path in sorted(folder.iterdir()):
        if path.suffix.lower() not in (".tif", ".tiff"):
            continue
        match = PATTERN.fullmatch(path.name)
        if not match:
            raise ValueError(
                f"Nombre TIFF no reconocido (¿archivo dividido en teselas?): {path.name}"
            )
        date = np.datetime64(match[1] + "-01", "D")
        if date in found:
            raise ValueError(f"Mes duplicado: {date}")
        found[date] = path
    missing, extra = set(expected) - set(found), set(found) - set(expected)
    if missing or extra:
        raise ValueError(
            f"Meses faltantes: {sorted(map(str, missing))}; extra: {sorted(map(str, extra))}"
        )
    files = [found[t] for t in expected]
    with rasterio.open(files[0]) as src:
        reference = dict(crs=src.crs, transform=src.transform, width=src.width, height=src.height)
        if src.crs is None or src.crs != rasterio.crs.CRS.from_user_input(manifest["crs"]):
            raise ValueError("CRS ausente o distinto del manifiesto")
        tr = src.transform
        if tr.b != 0 or tr.d != 0 or tr.a <= 0 or tr.e >= 0:
            raise ValueError(
                "Se requiere cuadrícula sin rotación, con X creciente e Y decreciente"
            )
        grid = manifest["crs_transform"]
        if not np.allclose(
            [tr.a, tr.b, tr.d, tr.e], [grid[0], grid[1], grid[3], grid[4]], rtol=0, atol=1e-8
        ):
            raise ValueError("Resolución/rotación distinta del manifiesto")
        # El TIFF tiene origen en el recorte, no necesariamente (0, 0).
        offsets = [(tr.c - grid[2]) / tr.a, (tr.f - grid[5]) / tr.e]
        if not np.allclose(offsets, np.round(offsets), rtol=0, atol=1e-6):
            raise ValueError("El origen no está alineado con la cuadrícula del manifiesto")
        static_indexes = [bands.index(b) + 1 for b in STATIC]
        static_ref = _leer_float(src, static_indexes) if comprobar_estaticas else None
    rows = []
    for path, time in zip(files, expected):
        with rasterio.open(path) as src:
            if (
                src.crs != reference["crs"]
                or src.width != reference["width"]
                or src.height != reference["height"]
                or not np.allclose(tuple(src.transform), tuple(tr), rtol=0, atol=1e-8)
            ):
                raise ValueError(
                    f"Cuadrícula incompatible: {path.name}; no se remuestrea automáticamente"
                )
            if src.count != len(bands):
                raise ValueError(f"Número de bandas incorrecto: {path.name}")
            descriptions = list(src.descriptions)
            if any(descriptions) and descriptions != bands:
                raise ValueError(f"Nombres u orden de bandas incompatibles: {path.name}")
            if src.nodata is None or src.nodata != manifest["nodata"]:
                raise ValueError(f"Nodata ausente o distinto del manifiesto: {path.name}")
            if comprobar_estaticas and not np.array_equal(
                _leer_float(src, static_indexes), static_ref, equal_nan=True
            ):
                raise ValueError(
                    f"Elevación/pendiente cambian en {path.name}; no se pueden colapsar en 2D"
                )
            rows.append(
                {
                    "month": str(time),
                    "file": path.name,
                    "bytes": path.stat().st_size,
                    "band_names_source": "TIFF" if any(descriptions) else "manifest",
                }
            )
    return manifest, files, expected, reference, rows


def _leer_ventana(path, indexes, row, col, height, width):

    # Cada tarea abre y cierra su propio archivo; no comparte handles GDAL.
    with rasterio.open(path) as src:
        return _leer_float(src, indexes, Window(col, row, width, height))


def _imagen_diferida(path, indexes, height, width, chunk):
    rows = []
    for row in range(0, height, chunk):
        cols = []
        for col in range(0, width, chunk):
            h, w = min(chunk, height - row), min(chunk, width - col)
            task = dask.delayed(_leer_ventana, pure=True)(str(path), indexes, row, col, h, w)
            cols.append(da.from_delayed(task, shape=(len(indexes), h, w), dtype=np.float32))
        rows.append(da.concatenate(cols, axis=2))
    return da.concatenate(rows, axis=1)


def _crear_dataset(manifest, files, times, reference, *, chunk, estaticas_2d):

    bands = manifest["band_order"]
    height, width, tr = reference["height"], reference["width"], reference["transform"]
    dynamic = [b for b in bands if b not in STATIC] if estaticas_2d else bands
    indexes = [bands.index(b) + 1 for b in dynamic]
    array = da.stack([_imagen_diferida(p, indexes, height, width, chunk) for p in files], axis=0)
    variables = {name: (("time", "y", "x"), array[:, i]) for i, name in enumerate(dynamic)}
    if estaticas_2d:
        static = _imagen_diferida(
            files[0], [bands.index(b) + 1 for b in STATIC], height, width, chunk
        )
        variables.update({b: (("y", "x"), static[i]) for i, b in enumerate(STATIC)})
    # Coordenadas de CENTROS de píxel; Y decrece de norte a sur.
    ds = xr.Dataset(
        variables,
        coords={
            "time": times.astype("datetime64[ns]"),
            "x": tr.c + (np.arange(width) + 0.5) * tr.a,
            "y": tr.f + (np.arange(height) + 0.5) * tr.e,
        },
    )
    ds.coords["spatial_ref"] = xr.DataArray(
        0,
        attrs={
            "spatial_ref": reference["crs"].to_wkt(),
            "crs_wkt": reference["crs"].to_wkt(),
            "GeoTransform": " ".join(map(str, tr.to_gdal())),
        },
    )
    ds.x.attrs.update(standard_name="projection_x_coordinate", units="m", axis="X")
    ds.y.attrs.update(standard_name="projection_y_coordinate", units="m", axis="Y")
    ds.time.attrs.update(standard_name="time", long_name="Inicio del mes; compuesto mensual")
    ds.attrs.update(
        title="Cubo mensual multifuente La Iguaná",
        crs=reference["crs"].to_string(),
        source_manifest=json.dumps(manifest, ensure_ascii=False),
        band_order=json.dumps(bands),
        model_features=json.dumps(manifest.get("model_features", FEATURES)),
        static_bands_collapsed=int(estaticas_2d),
        missing_data="NaN; sin interpolación temporal",
        source_files=json.dumps([str(p) for p in files]),
        temporal_support="Median monthly composites; static terrain has no temporal dimension when verified",
    )
    for name in bands:
        ds[name].attrs.update(
            units=manifest["units"].get(name, "unknown"),
            grid_mapping="spatial_ref",
            role="static" if name in STATIC else ("quality" if name in QA else "predictor"),
        )
    return ds


def abrir_cubo(
    folder=DEFAULT_INPUT, *, chunk=256, estaticas_2d=True
):  # Es la función principal que llamas desde tus notebooks; combina la validación de inspeccionar_carpeta con el armado diferido de _crear_dataset
    """Dataset diferido: 26 variables (time,y,x) y 2 estáticas (y,x).

    No interpola huecos ni normaliza los predictores. Valida todos los TIFF.
    Con estaticas_2d=False conserva las 28 variables temporales sin colapsarlas.
    """
    if not isinstance(chunk, int) or chunk < 1:
        raise ValueError("chunk debe ser un entero positivo")
    manifest, files, times, ref, _ = inspeccionar_carpeta(
        folder, comprobar_estaticas=estaticas_2d
    )
    return _crear_dataset(manifest, files, times, ref, chunk=chunk, estaticas_2d=estaticas_2d)


def stack_temporal(ds, variables=FEATURES, *, exigir_ambos=False):
    """DataArray diferido (time, variable, y, x) para análisis temporal.

    No aplana todos los píxeles ni imputa huecos. QA y topografía quedan fuera.
    exigir_ambos=True aplica explícitamente disponibilidad conjunta de sensores.
    """
    variables = list(variables)
    if not variables or len(variables) != len(set(variables)):
        raise ValueError("Seleccione variables únicas y no vacías")
    for name in variables:
        if name not in ds or ds[name].dims != ("time", "y", "x") or name in QA + STATIC:
            raise ValueError(f"No es un predictor temporal válido: {name}")
    result = ds[variables].to_array(dim="variable").transpose("time", "variable", "y", "x")
    if exigir_ambos:
        result = result.where(ds.valid_both == 1)
    return result


def guardar_zarr(ds, output):
    """Exportación opcional y no destructiva, con bloques y Zarr v2."""
    try:
        import zarr  # noqa: F401
        from numcodecs import Blosc
    except ImportError as exc:
        raise ImportError(
            'La exportación opcional requiere: pip install "zarr<3" numcodecs'
        ) from exc
    output = Path(output)
    if output.exists():
        raise FileExistsError(f"No se sobrescribe una salida existente: {output}")
    partial = output.with_name(output.name + ".partial")
    if partial.exists():
        raise FileExistsError(f"Existe una exportación incompleta: {partial}")
    output.parent.mkdir(parents=True, exist_ok=True)
    compressor = Blosc(cname="zstd", clevel=3, shuffle=Blosc.BITSHUFFLE)
    encoding = {
        name: {"compressor": compressor, "_FillValue": np.nan, "dtype": "float32"}
        for name in ds.data_vars
    }
    with dask.config.set(scheduler="threads", num_workers=2):
        ds.to_zarr(partial, mode="w-", consolidated=True, zarr_format=2, encoding=encoding)
    partial.rename(output)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--chunk", type=int, default=256)
    parser.add_argument("--zarr", type=Path, help="Opcional: escribir copia física Zarr")
    args = parser.parse_args()
    if args.chunk < 1:
        parser.error("--chunk debe ser positivo")
    print("Validando fechas, bandas, cuadrícula y todas las celdas estáticas...", flush=True)
    manifest, files, times, ref, rows = inspeccionar_carpeta(args.input)
    ds = _crear_dataset(manifest, files, times, ref, chunk=args.chunk, estaticas_2d=True)
    # Comparar una ventana multibanda real, incluyendo máscara, contra Rasterio.
    y0, x0 = ref["height"] // 2, ref["width"] // 2
    with rasterio.open(files[0]) as src:
        original = _leer_float(
            src, list(range(1, len(manifest["band_order"]) + 1)), Window(x0, y0, 8, 8)
        )
    with dask.config.set(scheduler="threads", num_workers=2):
        sample = ds.isel(time=0, y=slice(y0, y0 + 8), x=slice(x0, x0 + 8)).compute()
    for i, band in enumerate(manifest["band_order"]):
        np.testing.assert_array_equal(sample[band].values, original[i])
    audit = {
        "months": len(times),
        "first_month": str(times[0]),
        "last_month": str(times[-1]),
        "bands": manifest["band_order"],
        "shape_yx": [ref["height"], ref["width"]],
        "crs": ref["crs"].to_string(),
        "transform": list(ref["transform"])[:6],
        "static_all_pixels_equal": True,
        "window_values_and_masks_match": True,
        "dataset_logical_gib": ds.nbytes / 1024**3,
        "chunk_xy": args.chunk,
        "source_total_bytes": sum(row["bytes"] for row in rows),
        "files": rows,
        "note": "Se usó manifest.months; export_months/exports_started no acreditan los archivos descargados.",
    }
    target = args.input / "cubo_xarray_catalogo.json"
    target.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(ds)
    print("Comprobación de valores y máscaras: OK. Catálogo:", target)
    if args.zarr:
        print("Escribiendo Zarr...", flush=True)
        print("Guardado:", guardar_zarr(ds, args.zarr))


if __name__ == "__main__":
    main()
