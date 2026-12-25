# Inventario de la serie mensual

El archivo `archivos.json` identifica por tamaño y SHA-256 los 72 GeoTIFF originales de 2020 a 2025. `manifest.json` describe las 28 bandas, el orden y las unidades. Se retiraron los identificadores de cuenta, activos privados y tareas. Los binarios se distribuyen por separado de Git.

`LaIguana.geojson` conserva únicamente la geometría del polígono de estudio en WGS 84. La máscara de las exportaciones es la elevación finita tras leer NoData. El criterio de inclusión de píxeles de borde puede variar al volver a rasterizar.

Contiene datos modificados de Copernicus Sentinel (2020–2025), procesados con Google Earth Engine. Fuentes [Sentinel-1 GRD](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S1_GRD), [Sentinel-2 SR Harmonized](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED) y [probabilidad de nubes](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_CLOUD_PROBABILITY). Las bandas estáticas corresponden a elevación y pendiente del DEM asociado a AP_26112_FBS_F0110_RT1, distribuido por [ASF DAAC](https://search.asf.alaska.edu/). Se mantienen las condiciones de las fuentes originales.

## Qué contiene cada insumo

| Archivo | Procedencia y uso |
|---|---|
| LaIguana.geojson | Límite del proyecto en Medellín. Solo geometría en EPSG:4326. |
| dem.tif | Recorte sin remuestrear del DEM local asociado al producto ASF RTC indicado arriba. Malla UTM de 12,5 m con margen suficiente para el piloto de 8 km. El espaciado de la grilla no establece su resolución efectiva ni la exactitud vertical. |
| igac.tif | Drenaje sencillo de IGAC, edición 2022, rasterizado en la grilla del estudio. 1 identifica los 5.793 píxeles de referencia y 0 el fondo. Se aplica después la máscara de cuenca. |
| monthly_scene_counts.csv | Conteos de escenas por mes y órbita. Los conteos por píxel pueden ser menores después de aplicar máscaras. |
| 08_muestras.csv | Una fila por interior de polígono seleccionado. Incluye clase municipal y atributos derivados, también las filas excluidas por falta de soporte. |
| metadatos.json | Orden de los 16 descriptores y las dos parejas de índices ópticos para julio de 2020 y 2021. Incluye conteos de dominio y referencia. |

Para reconstruir la capa de drenaje desde el vector, utiliza Drenaje_Sencillo de la [base vectorial nacional 1:100.000 de IGAC, edición 2022](https://www.datos.gov.co/dataset/Base-de-datos-vectorial-b-sica-Colombia-Escala-1-1/dktp-7nb7). Mantén juntos SHP, SHX, DBF y PRJ. El programa reproyecta las líneas y las rasteriza con el criterio original.

El [Departamento Administrativo de Planeación de Medellín](https://www.medellin.gov.co/servidormapas/rest/services/ambiente_dllo_sost/VM_CoberturasTerrestres2021/MapServer/0) publicó las coberturas terrestres rurales de 2021. El script de consulta usa la capa 0 y comprueba la recuperación de los identificadores. La versión usada para generar las muestras tenía 4.208 identificadores en la ventana de consulta y 3.539 objetos al intersectar el polígono. Se utiliza la categoría de cobertura, no el uso del suelo.

## Leer las tablas

En 08_muestras, las coordenadas x e y representan centros de píxel en EPSG:32618. fila y col empiezan en cero. objectid identifica el polígono municipal, nomenclat su código y clase la agrupación usada para clasificar. corredor indica H5/D100. Las columnas A, B, C y julio21 indican soporte de predictores. elegible indica soporte común en la prueba principal. No se usan como predictores las etiquetas, las coordenadas, el corredor, el identificador ni los indicadores de soporte.

En [las tablas de control](../referencia/), las zonas son cuenca, H5_D100 y resto. El corredor y el resto forman una partición. Para obtener la disponibilidad conjunta en todo el periodo divide la suma de ambos entre la suma de pixeles de la misma zona en 01_mensual.csv. Las columnas li95 y ls95 de 09_comparacion.csv son los percentiles del remuestreo por bloques. Las filas de las matrices representan clases de referencia y las columnas, predicciones.

Al reutilizar datos o resultados, conserva la atribución a las fuentes y registra la revisión de Git, los identificadores de las colecciones, el periodo y cualquier cambio en la delimitación.
