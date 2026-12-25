# Inventario de la serie mensual

El archivo `archivos.json` identifica por tamaño y SHA-256 los 72 GeoTIFF originales de 2020 a 2025. `manifest.json` describe las 28 bandas, el orden y las unidades. Se retiraron los identificadores de cuenta, activos privados y tareas. Los binarios se distribuyen por separado de Git.

`LaIguana.geojson` conserva únicamente la geometría del polígono de estudio en WGS 84. La máscara de las exportaciones es la elevación finita tras leer NoData. El criterio de inclusión de píxeles de borde puede variar al volver a rasterizar.

Contiene datos modificados de Copernicus Sentinel (2020–2025), procesados con Google Earth Engine. Fuentes [Sentinel-1 GRD](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S1_GRD), [Sentinel-2 SR Harmonized](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED) y [probabilidad de nubes](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_CLOUD_PROBABILITY). Las bandas estáticas corresponden a elevación y pendiente del DEM asociado a AP_26112_FBS_F0110_RT1, distribuido por [ASF DAAC](https://search.asf.alaska.edu/). Se mantienen las condiciones de las fuentes originales.
