import json
from datetime import date
from pathlib import Path
import argparse
from rutas import RAIZ
import ee
import pandas as pd

parser = argparse.ArgumentParser(
    description="Preparar la serie de La Iguaná en Google Earth Engine"
)
parser.add_argument(
    "--proyecto",
    required=True,
    help="ID del proyecto de Google Cloud habilitado para Earth Engine",
)
parser.add_argument("--dem", required=True, help="Identificador de imagen DEM en Earth Engine")
parser.add_argument("--aoi", help="Identificador opcional de la colección de polígonos")
parser.add_argument("--iniciar", action="store_true", help="Enviar las tareas a Drive")
parser.add_argument("--meses", nargs="+", help="Subconjunto YYYY-MM. Por defecto, los 72 meses")
args = parser.parse_args()
if args.meses and not set(args.meses).issubset(
    {f"{y}-{m:02d}" for y in range(2020, 2026) for m in range(1, 13)}
):
    parser.error("Usa meses de 2020-01 a 2025-12 en formato AAAA-MM")
ROOT = Path(__file__).resolve().parents[1]
PROJECT, DEM_ASSET, AOI_ASSET = args.proyecto, args.dem, args.aoi
START = "2020-01-01"  # Fecha inicial.
END = "2026-01-01"  # Exclusivo: incluye todo diciembre de 2025.
CRS = "EPSG:32618"  # UTM 18N; apropiado para La Iguaná.
PIXEL_SIZE = 10  # metros.
TRANSFORM = [
    PIXEL_SIZE,
    0,
    0,
    0,
    -PIXEL_SIZE,
    0,
]  # Define el tamaño, la orientación y el origen de la cuadrícula de píxeles de las imágenes exportadas.
CLOUD_PERCENT = 80
CLOUD_PROBABILITY = 40
DARK_NIR = 0.15  # Umbral de reflectancia en el infrarrojo cercano.
SHADOW_DISTANCE_M = (
    1000  # Distancia máxima de búsqueda de sombras proyectadas desde las nubes: 1.000 m.
)
MASK_BUFFER_M = 40  # Distancia de expansión de la máscara de nubes y sombras: 40 m.
MIN_OBS_S2 = 2
MIN_OBS_S1 = 2
S1_PASS = "DESCENDING"
S1_ORBIT = 142
INSPECT_MONTH = "2020-01"  # Mes de prueba o ensayo.
DRIVE_FOLDER = "SO1_LaIguana"
NODATA = -9999

S2_BANDS = ["B2", "B3", "B4", "B5", "B6", "B7", "B8", "B8A", "B11", "B12"]
INDEX_BANDS = ["NDVI", "EVI", "NDMI", "NDRE", "CI_RE", "NBR"]
OPTICAL_BANDS = S2_BANDS + INDEX_BANDS
RADAR_BANDS = ["VV_db", "VH_db", "VH_VV", "VH_VV_db", "angle"]
QA_BANDS = ["nobs_s2", "nobs_s1", "valid_s2", "valid_s1", "valid_both"]
STATIC_BANDS = ["elevation", "slope"]
ALL_BANDS = OPTICAL_BANDS + RADAR_BANDS + QA_BANDS + STATIC_BANDS
# No usar QA ni aliases redundantes como predictores.
MODEL_FEATURES = ["NDVI", "EVI", "NDMI", "NDRE", "CI_RE", "NBR", "VV_db", "VH_db", "VH_VV"]


# Generar una lista con el primer día de cada mes
def month_starts(start, end):
    first, stop = date.fromisoformat(start), date.fromisoformat(
        end
    )  # Convertir los textos en fechas.
    if first.day != 1 or stop.day != 1 or first >= stop:  # Verificar que el intervalo sea válido
        raise ValueError("START y END deben ser inicios de mes, con START < END")
    result = []
    while first < stop:
        result.append(first.isoformat())
        first = date(
            first.year + first.month // 12, first.month % 12 + 1, 1
        )  # Avanzar al primer día de cada mes.
    return result


MONTHS = month_starts(START, END)
assert len(ALL_BANDS) == len(set(ALL_BANDS))
print(f"Periodo: {len(MONTHS)} meses. Cuadrícula: {CRS}, {PIXEL_SIZE} m")

ee.Initialize(project=PROJECT)
AOI = (
    ee.FeatureCollection(AOI_ASSET)
    if AOI_ASSET
    else ee.FeatureCollection(
        json.loads((ROOT / "datos" / "LaIguana.geojson").read_text(encoding="utf8"))
    )
)
REGION = AOI.geometry()
GRID = ee.Projection(CRS, TRANSFORM)  # Reprojectar
DEM_SOURCE = (
    ee.Image(DEM_ASSET).select([0]).rename("elevation")
)  # Elevación del DEM de ALOS PALSAR
print("AOI km²:", REGION.area(1).divide(1e6).getInfo())
print("DEM (revisar CRS y resolución):", DEM_SOURCE.projection().getInfo())
STATIC = DEM_SOURCE.addBands(
    ee.Terrain.slope(DEM_SOURCE).rename("slope")
)  # Crear pendientes a partir del DEM
# Pendiente calculada en la resolución nativa del DEM, antes de remuestrear.
STATIC = STATIC.resample("bilinear").toFloat()

S2_RAW = (
    ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED")
    .filterBounds(REGION)
    .filterDate(START, END)  # importación y filtrado de colección Sentinel-2
    .filter(ee.Filter.lt("CLOUDY_PIXEL_PERCENTAGE", CLOUD_PERCENT))
)
CLOUDS = (
    ee.ImageCollection(
        "COPERNICUS/S2_CLOUD_PROBABILITY"
    )  # https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_CLOUD_PROBABILITY?hl=es-419
    .filterBounds(REGION)
    .filterDate(START, END)
)


def s2_for_month(start, stop):  # Reúne las imágenes del mes y su información de nubes
    # Filtrar ANTES del join y de las operaciones de sombras.
    return ee.ImageCollection(
        ee.Join.saveFirst("cloud_probability").apply(
            primary=S2_RAW.filterDate(start, stop),
            secondary=CLOUDS.filterDate(start, stop),
            condition=ee.Filter.equals(leftField="system:index", rightField="system:index"),
        )
    ).filter(
        ee.Filter.notNull(["cloud_probability"])
    )  # Guarda la primera coincidencia como una propiedad llamada cloud_probability dentro de la imagen óptica.


def safe_ratio(
    numerator, denominator, name
):  # Calcula un cociente y enmascara divisiones inestables
    return (
        numerator.divide(denominator).updateMask(denominator.abs().gt(1e-6)).rename(name)
    )  # Enmascara los resultados con denominadores nulos o demasiado cercanos a cero.


def normalized_difference(
    image, a, b, name
):  # Calcula una diferencia normalizada para los índices
    x, y = image.select(a), image.select(b)
    return safe_ratio(x.subtract(y), x.add(y), name)


def prepare_s2(image):  # Prepara una escena completa
    image = ee.Image(image)  # Asegura que el objeto se trate como una imagen.
    scl = image.select("SCL")
    probability = ee.Image(image.get("cloud_probability")).select(
        "probability"
    )  # Extrae su banda de probabilidad de nubes.
    cloud = (
        probability.gte(CLOUD_PROBABILITY).Or(scl.eq(8)).Or(scl.eq(9)).Or(scl.eq(10))
    )  # Un píxel se considera nube si cumple al menos una de esas condiciones.
    dark = image.select("B8").multiply(0.0001).lt(DARK_NIR).And(scl.neq(6))
    azimuth = ee.Number(90).subtract(
        image.get("MEAN_SOLAR_AZIMUTH_ANGLE")
    )  # Estima dónde podrían encontrarse las sombras. Convierte el azimut solar a la convención angular utilizada en la búsqueda direccional.
    # Reproyección localizada: el alcance de sombras debe expresarse en metros.
    projected = (
        cloud.directionalDistanceTransform(azimuth, SHADOW_DISTANCE_M / 100)
        .reproject(
            crs=image.select("B8").projection(), scale=100
        )  # La búsqueda se calcula a 100 m por píxel.
        .select("distance")
        .mask()
    )
    bad = cloud.Or(projected.And(dark)).Or(
        scl.eq(3)
    )  # Combina nubes y sombras y amplía sus bordes
    bad = bad.focalMax(radius=MASK_BUFFER_M, units="meters")
    good_scl = (
        scl.neq(0).And(scl.neq(1)).And(scl.neq(7)).And(scl.neq(11))
    )  # Excluye otras clases y bordes sin datos
    edge = (
        image.select("B8A").mask().And(image.select("B9").mask())
    )  # Se utiliza para excluir bordes incompletos de las escenas; no elimina toda la banda B9 por su contenido espectral.
    optical = (
        image.select(S2_BANDS)
        .multiply(0.0001)  # Selecciona y escala las reflectancias
        .updateMask(bad.Not().And(good_scl).And(edge))
    )
    # Máscara común: nobs_s2 contará observaciones válidas de todas las bandas.
    optical = optical.updateMask(optical.mask().reduce(ee.Reducer.min()))
    nir, red, blue = optical.select("B8"), optical.select("B4"), optical.select("B2")
    evi = safe_ratio(
        nir.subtract(red).multiply(2.5),
        nir.add(red.multiply(6)).subtract(blue.multiply(7.5)).add(1),
        "EVI",
    )
    indices = [
        normalized_difference(optical, "B8", "B4", "NDVI"),
        evi,
        normalized_difference(optical, "B8", "B11", "NDMI"),
        normalized_difference(optical, "B8A", "B5", "NDRE"),
        safe_ratio(optical.select("B8A"), optical.select("B5"), "CI_RE").subtract(1),
        normalized_difference(optical, "B8", "B12", "NBR"),
    ]
    result = optical.addBands(ee.Image.cat(indices)).select(OPTICAL_BANDS)
    return ee.Image(
        result.updateMask(result.mask().reduce(ee.Reducer.min()))
        .toFloat()
        .copyProperties(image, ["system:time_start", "system:index"])
    )  # Devuelve la imagen preparada y conserva su fecha


S1_RAW = (
    ee.ImageCollection("COPERNICUS/S1_GRD")
    .filterBounds(REGION)
    .filterDate(START, END)
    .filter(ee.Filter.eq("instrumentMode", "IW"))
    .filter(ee.Filter.eq("resolution_meters", 10))
    .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
    .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH"))
    .filter(ee.Filter.eq("orbitProperties_pass", S1_PASS))
)
orbit_histogram = S1_RAW.aggregate_histogram("relativeOrbitNumber_start").getInfo()
# Earth Engine puede serializar claves numéricas como '142.0'.
orbit_histogram = {
    str(int(float(key))): value for key, value in orbit_histogram.items()
}  # Normalizar los identificadores. Recorre cada pareja clave: valor y transforma únicamente la clave.
if not orbit_histogram:  # Comprueba que existan imágenes disponibles
    raise ValueError("No hay Sentinel-1 para estos filtros; revisar fechas y paso orbital")
SELECTED_ORBIT = (
    int(S1_ORBIT)
    if S1_ORBIT is not None
    else int(  # Selecciona la órbita manualmente o de forma automática
        max(orbit_histogram, key=lambda key: (orbit_histogram[key], -int(key)))
    )
)
if str(SELECTED_ORBIT) not in orbit_histogram:  # Comprueba que la órbita elegida esté disponible
    raise ValueError("La órbita elegida no tiene escenas dentro de los filtros")
print(
    "Órbitas disponibles:", orbit_histogram, "Elegida:", SELECTED_ORBIT
)  # Muestra la selección y filtra las imágenes
S1_SELECTED = S1_RAW.filter(ee.Filter.eq("relativeOrbitNumber_start", SELECTED_ORBIT))


def prepare_s1(
    image,
):
    image = ee.Image(image)
    vv, vh = image.select("VV"), image.select("VH")
    mask = (
        vv.mask().And(vh.mask()).And(image.select("angle").mask())
    )  # Identifica los píxeles con información completa.
    # 10^(dB/10): medianas mensuales en potencia lineal.
    power = (
        ee.Image.constant(10)
        .pow(image.select(["VV", "VH"]).divide(10))
        .rename(["VV_lin", "VH_lin"])
    )  # Convierte los valores de decibelios a escala lineal
    return ee.Image(
        power.addBands(image.select("angle"))
        .updateMask(mask)
        .toFloat()
        .copyProperties(image, ["system:time_start", "system:index"])
    )


def empty_image(
    bands,
):  # Crea una plantilla sin observaciones válidas. Su propósito es mantener los nombres y tipos de bandas aunque un mes no tenga imágenes.
    return (
        ee.Image.constant([0] * len(bands))
        .rename(bands)
        .toFloat()
        .updateMask(ee.Image.constant(0))
        .setDefaultProjection(GRID)
    )


def monthly_reduction(collection, bands):  # Calcula la mediana y el número de observaciones
    # La plantilla garantiza nombres de bandas aun con colección vacía.
    padded = collection.select(bands).merge(ee.ImageCollection.fromImages([empty_image(bands)]))
    median = padded.median().setDefaultProjection(GRID)
    count = (
        padded.select([bands[0]])
        .count()
        .unmask(0, sameFootprint=False)
        .setDefaultProjection(GRID)
    )  # Cuenta las observaciones válidas
    return median, count


def build_month(start):  # Construye el compuesto mensual completo
    start = ee.Date(start)
    stop = start.advance(1, "month")
    s2 = s2_for_month(start, stop).map(prepare_s2)  # Obtiene y prepara las escenas
    s1 = S1_SELECTED.filterDate(start, stop).map(prepare_s1)  # Obtiene y prepara las escenas
    optical, n2 = monthly_reduction(s2, OPTICAL_BANDS)
    radar_power, n1 = monthly_reduction(
        s1, ["VV_lin", "VH_lin", "angle"]
    )  # Calcula los compuestos y sus recuentos
    n2, n1 = n2.rename("nobs_s2"), n1.rename("nobs_s1")
    v2, v1 = n2.gte(MIN_OBS_S2).rename("valid_s2"), n1.gte(MIN_OBS_S1).rename(
        "valid_s1"
    )  # Comprueba el mínimo de observaciones
    optical = optical.updateMask(v2)
    vv, vh = radar_power.select("VV_lin"), radar_power.select(
        "VH_lin"
    )  # Calcula las variables radar finales
    positive = vv.gt(0).And(vh.gt(0))
    ratio = vh.divide(vv).rename(
        "VH_VV"
    )  # Es la razón entre las medianas mensuales, no la mediana de las razones de cada escena
    radar = ee.Image.cat(
        [
            vv.log10().multiply(10).rename("VV_db"),
            vh.log10().multiply(10).rename("VH_db"),
            ratio,
            ratio.log10().multiply(10).rename("VH_VV_db"),
            radar_power.select("angle"),
        ]
    ).updateMask(v1.And(positive))
    qa = ee.Image.cat(
        [n2, n1, v2, v1, v2.And(v1).rename("valid_both")]
    )  # Construye las bandas de calidad.
    return (
        optical.addBands(radar)
        .addBands(qa)
        .addBands(STATIC)
        .select(ALL_BANDS)
        .toFloat()
        .clipToCollection(AOI)
        .set(
            {
                "system:time_start": start.millis(),
                "system:index": start.format("YYYY_MM"),
                "month": start.format("YYYY-MM"),
                "s2_scenes": s2.size(),
                "s2_scenes_before_cloud_join": S2_RAW.filterDate(start, stop).size(),
                "s1_scenes": s1.size(),
                "s1_pass": S1_PASS,
                "s1_relative_orbit": SELECTED_ORBIT,
            }
        )
    )


# Catálogo local de meses. No construir ni consultar un grafo de 72 compuestos
# para extraer uno solo. Los GeoTIFF alineados y el manifiesto constituyen el cubo.
def get_month(month):  # Solicita un mes y comprueba que esté permitido.
    if month + "-01" not in MONTHS:
        raise ValueError("Mes fuera del periodo: " + month)
    return build_month(month + "-01")


print(f"Cubo de {len(MONTHS)} meses definido mediante get_month('AAAA-MM').")

sample = get_month(INSPECT_MONTH)  # Mes de prueba o ensayo.
actual_bands = sample.bandNames().getInfo()  # Obtienen los nombres reales de las bandas
assert actual_bands == ALL_BANDS, actual_bands


def month_metadata(start):
    start = ee.Date(start)
    stop = start.advance(1, "month")  # Define el intervalo del mes
    return ee.Feature(
        None,
        {  # Crea un registro sin geometría
            "month": start.format("YYYY-MM"),
            "s2_scenes": s2_for_month(start, stop).size(),
            "s2_scenes_before_cloud_join": S2_RAW.filterDate(start, stop).size(),
            "s1_scenes": S1_SELECTED.filterDate(start, stop).size(),
            "s1_pass": S1_PASS,
            "s1_relative_orbit": SELECTED_ORBIT,
        },
    )


metadata_fc = ee.FeatureCollection(
    ee.List(MONTHS).map(month_metadata)
)  # Generan los registros mensuales en Earth Engine.
metadata_rows = [
    f["properties"] for f in metadata_fc.getInfo()["features"]
]  # Traen los registros a Python y extraen sus propiedades.
monthly_table = pd.DataFrame(metadata_rows).sort_values(
    "month"
)  # Crean y ordenan la tabla de pandas.
print(monthly_table)
print("Meses sin escenas de algún sensor:")
print(monthly_table[(monthly_table.s1_scenes == 0) | (monthly_table.s2_scenes == 0)])
quality_sample = (
    sample.select(QA_BANDS)
    .reduceRegion(  # Resume la calidad del mes piloto en toda la microcuenca seleccionada
        reducer=ee.Reducer.mean(),
        geometry=REGION,
        crs=CRS,
        crsTransform=TRANSFORM,
        maxPixels=5_000_000,
        tileScale=4,
    )
    .getInfo()
)
print("QA del mes piloto (valid_* = fracción de área válida):", quality_sample)


anios = list(range(2020, 2026))
EXPORT_MONTHS = [
    f"{anio}-{mes:02d}" for anio in anios for mes in range(1, 13)
]  # Todos los meses -->2
EXPORT_MONTHS = args.meses or EXPORT_MONTHS
INICIAR_EXPORTACIONES = args.iniciar
OUTPUT_DIR = RAIZ / ("SO1_salidas" if args.iniciar else "previsualizacion")

if args.iniciar and (OUTPUT_DIR / "manifest.json").exists():
    raise FileExistsError(
        "El manifiesto ya existe. Usa otro IGUANA_WORK para una exportación nueva."
    )
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)  # Crear el directorio únicamente si no existe.
print("Directorio de salida:", OUTPUT_DIR)

known_months = {m[:7] for m in MONTHS}
if not set(EXPORT_MONTHS).issubset(
    known_months
):  # Verifica si todos los elementos de EXPORT_MONTHS están contenidos dentro de known_months
    raise ValueError("EXPORT_MONTHS contiene meses fuera del periodo")
if len(EXPORT_MONTHS) != len(set(EXPORT_MONTHS)):
    raise ValueError("Hay meses duplicados en EXPORT_MONTHS")

tasks = []
for month in EXPORT_MONTHS:
    image = get_month(month)
    task = ee.batch.Export.image.toDrive(
        image=image.unmask(NODATA, sameFootprint=False).toFloat(),
        description="SO1_LaIguana_" + month.replace("-", "_"),
        folder=DRIVE_FOLDER,
        fileNamePrefix="SO1_LaIguana_" + month,
        region=REGION,
        crs=CRS,
        crsTransform=TRANSFORM,
        maxPixels=100_000_000,
        fileFormat="GeoTIFF",
        formatOptions={"cloudOptimized": True, "noData": NODATA},
    )
    tasks.append(task)
    if INICIAR_EXPORTACIONES:
        task.start()
print(
    f"{len(tasks)} tareas {'iniciadas' if INICIAR_EXPORTACIONES else 'preparadas, sin iniciar'}"
)

units = {
    **{b: "surface_reflectance" for b in S2_BANDS},
    **{b: "dimensionless" for b in INDEX_BANDS},
    "VV_db": "dB",
    "VH_db": "dB",
    "VH_VV": "linear_power_ratio",
    "VH_VV_db": "dB",
    "angle": "degree",
    "nobs_s2": "valid_scene_count",
    "nobs_s1": "valid_scene_count",
    "valid_s2": "0_or_1",
    "valid_s1": "0_or_1",
    "valid_both": "0_or_1",
    "elevation": "m_assuming_source_DEM_meters",
    "slope": "degree",
}
manifest = {
    "project": PROJECT,
    "aoi_asset": AOI_ASSET,
    "dem_asset": DEM_ASSET,
    "start_inclusive": START,
    "end_exclusive": END,
    "months": MONTHS,
    "crs": CRS,
    "crs_transform": TRANSFORM,
    "nodata": NODATA,
    "band_order": ALL_BANDS,
    "units": units,
    "model_features": MODEL_FEATURES,
    "s1_pass": S1_PASS,
    "s1_relative_orbit": SELECTED_ORBIT,
    "min_obs_s1": MIN_OBS_S1,
    "min_obs_s2": MIN_OBS_S2,
    "cloud_probability_threshold": CLOUD_PROBABILITY,
    "scene_cloud_percent_max": CLOUD_PERCENT,
    "dark_nir": DARK_NIR,
    "shadow_distance_m": SHADOW_DISTANCE_M,
    "cloud_shadow_buffer_m": MASK_BUFFER_M,
    "composite": "median of per-scene optical features; median linear SAR power then ratio",
    "gap_filling": "none; masked observations retained",
    "sar_spatial_filter": "none; temporal median only",
    "sar_radiometric_terrain_flattening": False,
    "resampling": "nearest for dynamic variables and QA; bilinear for static DEM/slope",
    "export_months": EXPORT_MONTHS,
    "exports_started": INICIAR_EXPORTACIONES,
    "task_ids": [t.id for t in tasks],
    "earthengine_api_version": ee.__version__,
}
(OUTPUT_DIR / "manifest.json").write_text(
    json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8"
)
monthly_table.to_csv(OUTPUT_DIR / "monthly_scene_counts.csv", index=False)
