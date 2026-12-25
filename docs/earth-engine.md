# Exportar la serie con una cuenta propia

Esta ruta permite reconstruir SO1. Para trabajar con la versión exacta del estudio utiliza [la descarga del archivo mensual](../README.md#flujo-completo). La exportación nueva depende del estado del catálogo y de los activos que se utilicen.

## Preparar el proyecto

1. Desde la raíz del repositorio activa el entorno de Python del [inicio rápido](../README.md#inicio-rápido). Usa un proyecto de Google Cloud habilitado para Earth Engine con autorización para procesar y exportar imágenes. Sigue la [guía de autenticación](https://developers.google.com/earth-engine/guides/auth).
2. En el [editor de Earth Engine](https://code.earthengine.google.com/) abre **Assets → New → Image upload** y carga [dem.tif](../datos/dem.tif). Espera a que la tarea termine. Copia el identificador de imagen, por ejemplo `projects/mi-proyecto/assets/dem`. Consulta la [guía para cargar rásteres](https://developers.google.com/earth-engine/guides/image_upload).
3. El script lee [LaIguana.geojson](../datos/LaIguana.geojson) como geometría predeterminada. Si ya tienes el mismo polígono en una colección, puedes añadir `--aoi projects/mi-proyecto/assets/LaIguana`. Este flujo conserva la extensión, proyección y calendario del caso de estudio.
4. Ejecuta `earthengine authenticate` en la terminal y completa la autorización de Google con acceso a Drive. Mantén las credenciales en el almacén local de Earth Engine.

## Previsualizar y exportar

Sustituye los dos identificadores de ejemplo. La previsualización consulta metadatos de Google, comprueba las bandas y prepara la tarea de julio de 2020. Sin `--iniciar` no se envía ninguna tarea.

```bash
python src/exportar.py --proyecto mi-proyecto --dem projects/mi-proyecto/assets/dem --meses 2020-07
```

Verifica el área, la resolución del DEM y la órbita relativa 142. La previsualización escribe en `trabajo/previsualizacion/`. Para enviar los 72 meses a Drive, utiliza una carpeta de trabajo sin manifiesto previo y ejecuta una sola vez el siguiente comando.

```bash
python src/exportar.py --proyecto mi-proyecto --dem projects/mi-proyecto/assets/dem --iniciar
```

Se crean tareas individuales. Comprueba su estado en Earth Engine. El manifiesto local indica las tareas solicitadas y no certifica que hayan terminado. Si necesitas recuperar meses, usa otro directorio `IGUANA_WORK` y añade, por ejemplo, `--meses 2022-01 2022-02 --iniciar`. Conserva el manifiesto de la ejecución principal. Comprueba que Drive no genere duplicados con sufijos.

## Pasar al análisis local

Descarga o sincroniza la carpeta **SO1_LaIguana** de Drive. Coloca los 72 GeoTIFF junto al manifiesto generado por la exportación. Deben quedar directamente dentro de la carpeta indicada.

```text
trabajo/
└── SO1_salidas/
    ├── manifest.json
    ├── monthly_scene_counts.csv
    ├── SO1_LaIguana_2020-01.tif
    ├── ...
    └── SO1_LaIguana_2025-12.tif
```

Ejecuta `python src/flujo.py so1`. Continúa con [SO2 y SO3](../README.md#flujo-completo). El control del cubo revisa etiquetas, fechas, NoData, proyección, resolución y bandas estáticas. Si la máscara o la cuadrícula cambian, comprueba el activo y la proyección antes de comparar resultados. Para una grilla distinta hay que rasterizar de nuevo el drenaje desde el vector y revisar el resto del diseño.

Los compuestos pueden diferir si el catálogo se actualiza, si el polígono se interpreta de otra forma en los bordes o si cambian los métodos de ingestión del DEM. Registra esas diferencias y conserva cada ejecución por separado.
