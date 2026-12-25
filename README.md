# La Iguaná · Sentinel y terreno

**Medellín, Colombia · 2020–2025 · Python y Google Earth Engine**

Este repositorio permite investigar tres preguntas. ¿Cuándo hay observaciones suficientes de radar y óptica? ¿Cuánto cambia un corredor alrededor del drenaje al considerar la altura relativa del terreno? ¿Mejora la discriminación de coberturas al combinar sensores?

[Inicio rápido](#inicio-rápido) · [Flujo completo](#flujo-completo) · [Serie mensual](https://github.com/valizcanos2/la-iguana/releases/tag/so1-2020-2025) · [Métodos](docs/metodos.md) · [Datos y atribución](datos/README.md)

## Inicio rápido

Para empezar sin cuenta de Earth Engine y sin descargar imágenes, ejecuta la evaluación de SO3 con las 1.406 muestras de [datos/08_muestras.csv](datos/08_muestras.csv). El programa selecciona los mismos sitios válidos para los tres modelos y vuelve a entrenarlos.

Usa **Python 3.13 de 64 bits** y Git. Los comandos se ejecutan desde la raíz del proyecto. Puedes clonar [GitHub](https://github.com/valizcanos2/la-iguana) o [GitLab](https://gitlab.com/valizcanos/la-iguana).

```bash
git clone https://github.com/valizcanos2/la-iguana.git
cd la-iguana
python -m venv .venv
```

En Windows PowerShell activa el entorno con `.\.venv\Scripts\Activate.ps1`. En macOS o Linux usa `source .venv/bin/activate`. Si tu equipo usa `python3`, sustitúyelo en la creación del entorno.

```bash
python -m pip install -r requirements.txt
python src/flujo.py demo
```

Si prefieres Jupyter, instala `python -m pip install jupyterlab ipykernel` en el mismo entorno y ejecuta `python -m jupyterlab La_Iguana.ipynb`. El [cuaderno guiado](La_Iguana.ipynb) llama a los mismos scripts. La descarga y los cálculos extensos se activan por separado.

Abre `trabajo/demo/09_comparacion.csv`. Las filas de la prueba **principal** deben aproximarse a estos resultados.

| Modelo | Predictores | Macro-F1 |
|---|---|---:|
| A | NDVI y NDMI de julio de 2020 | 0,5159 |
| B | Diez descriptores ópticos de seis años | 0,6104 |
| C | Los anteriores y seis descriptores de radar | 0,6178 |

La serie óptica mejora la discriminación en los sitios estudiados. El cambio al añadir radar es +0,0074, con un intervalo pareado del 95 % de −0,0122 a +0,0272. El radar aporta observaciones durante vacíos ópticos. La mejora en clasificación sigue siendo incierta.

## Productos disponibles

Puedes inspeccionar las capas en QGIS antes de procesar la serie completa. Los ZIP contienen un inventario con el nombre de cada banda, proyección, dimensiones y SHA-256. Descomprímelos fuera de `trabajo/` para conservarlos como referencia independiente de tus ejecuciones.

| Objetivo | Descarga | Qué abrir primero |
|---|---|---|
| SO1 | [72 compuestos mensuales · 4,86 GB](https://github.com/valizcanos2/la-iguana/releases/tag/so1-2020-2025) | `SO1_LaIguana_2020-07.tif` para revisar la grilla y la calidad por sensor |
| SO2 | [Terreno y drenaje · 30 MB](https://github.com/valizcanos2/la-iguana/releases/download/v1.0.0/SO2_LaIguana.zip) | `hidro_SO1_10m.tif` y `frecuencia_seleccion.tif` |
| SO3 | [Series y evaluación · 146 MB](https://github.com/valizcanos2/la-iguana/releases/download/v1.0.0/SO3_LaIguana.zip) | `serie/04_descriptores.tif` y `evaluacion/09_comparacion.csv` |

## Cómo se conectan los objetivos

```mermaid
flowchart TD
    A["Sentinel-1 y Sentinel-2"] --> B["SO1 · 72 compuestos mensuales"]
    Z["DEM · 12,5 m"] --> B
    Z --> C["SO2 · Flujo D8 y red de drenaje"]
    B -->|"Grilla y máscara"| C
    D["Hidrografía IGAC"] -->|"Calibración"| C
    C --> E["HAND y distancia · 20 escenarios"]
    B --> F["SO3 · 16 descriptores temporales"]
    E -->|"Cuenca, corredor y resto"| F
    F --> G["Evaluación por bloques espaciales"]
    H["Coberturas de Medellín · 2021"] --> G
```

| Objetivo | Entrada y operación | Qué revisar |
|---|---|---|
| **SO1** | Armonizar observaciones mensuales y verificar la cuadrícula, las bandas y los indicadores de calidad | 72 meses, 28 bandas, 876 × 1.224 celdas, EPSG:32618 |
| **SO2** | Enrutar el flujo sobre el DEM, comparar seis umbrales de drenaje y aplicar HAND y distancia | 1.500 celdas nativas, 160 unidades de aporte directo y 3,5453 km² en H5/D100 |
| **SO3** | Calcular ciclos y pendientes, construir muestras y contrastar modelos por bloques | 403.602 celdas con 16 atributos, 1.202 sitios elegibles y 49 bloques |

## Flujo completo

### 1. Obtener y revisar los datos mensuales

**Ruta A · Reutilizar los GeoTIFF originales.** Es la ruta más directa para repetir las cifras. Los 72 archivos ocupan 4,86 GB y se distribuyen en [GitHub Releases](https://github.com/valizcanos2/la-iguana/releases/tag/so1-2020-2025). Los dos repositorios utilizan esta misma copia. Deja espacio adicional para los productos ráster y el entorno de Python.

```bash
python src/flujo.py descargar
python src/flujo.py verificar
python src/flujo.py so1
```

La descarga comprueba tamaño y SHA-256, omite archivos ya verificados y se puede reanudar repitiendo el comando. Para probar solo SO2 basta con `python src/flujo.py descargar --mes 2020-07`. Puedes completar los demás meses después.

**Ruta B · Procesar desde cero en Earth Engine.** Sigue [la guía de exportación](docs/earth-engine.md) con tu propio proyecto. Cuando tengas los 72 GeoTIFF en `trabajo/SO1_salidas/`, ejecuta `python src/flujo.py so1`. Las huellas de la ruta A son exclusivas del archivo original.

### 2. Calibrar la red y generar corredores

```bash
python src/flujo.py so2 --margenes
```

Incluye pruebas de márgenes de 2 y 8 km además de la corrida de 4 km. Si omites `--margenes`, se mantiene el análisis central. Se incluyen el recorte del DEM y la referencia IGAC rasterizada. Para partir de la capa vectorial original utiliza `--red ruta/Drenaje_Sencillo.shp` en la primera ejecución. Consulta [los insumos y sus fuentes](datos/README.md).

En `trabajo/SO2_03_red_calibrada/escenarios_riberenos.csv` busca H5_D100. Selecciona celdas a 100 m o menos del drenaje y a 5 m o menos de altura relativa. El corredor es exploratorio. La coincidencia con líneas de drenaje no valida límites ecológicos.

### 3. Caracterizar las series y evaluar las coberturas

```bash
python src/flujo.py so3
python src/descargar.py
python src/flujo.py evaluar
python src/comprobar.py --completo
```

- **so3** lee los 72 meses en ventanas, calcula 16 atributos y guarda la corrida completa activa en `trabajo/corrida.txt`. Puede tardar varios minutos. Los resultados se escriben en `trabajo/SO3_salidas/<corrida>/`.
- **descargar.py** consulta la cartografía municipal de 2021. Se guarda en `trabajo/fuente/`. Para usar solo la prueba rápida no necesitas consultar este servicio.
- **evaluar** reconstruye las muestras desde los polígonos y los rásteres, y guarda predicciones, matrices de confusión, intervalos y controles en `trabajo/resultados/`.
- **comprobar.py --completo** compara las tablas generadas con [los resultados de referencia](referencia/). Si la fuente municipal cambió, comprueba los identificadores y la cobertura antes de interpretar diferencias.

Para repetir SO2 sin sobrescribir una corrida, elige una carpeta vacía con la variable de entorno `IGUANA_WORK` antes de iniciar el flujo. En PowerShell usa `$env:IGUANA_WORK="D:/iguana_run2"` y en Bash `export IGUANA_WORK="$HOME/iguana_run2"`. Ese directorio sustituye a `trabajo/` para todas las etapas.

## Qué hace cada archivo

| Archivo | Función |
|---|---|
| [flujo.py](src/flujo.py) | Ejecuta las etapas y verifica las descargas. Usa `python src/flujo.py --help`. |
| [rutas.py](src/rutas.py) | Define entradas, directorio de trabajo, calendario y corrida activa. |
| [exportar.py](src/exportar.py) | Configura las colecciones Sentinel, máscaras, agregación y exportaciones a Drive. |
| [crear_cubo_xarray.py](src/crear_cubo_xarray.py) | Valida los GeoTIFF y abre el cubo de forma diferida con xarray y Dask. |
| [SO2_hidrogeomorfologia.py](src/SO2_hidrogeomorfologia.py) | Acondiciona el DEM y deriva flujo, acumulación, tramos, HAND y distancia. |
| [SO2_02_validacion_drenajes.py](src/SO2_02_validacion_drenajes.py) | Compara la red con IGAC por tolerancia y partición espacial. |
| [SO2_03_sensibilidad_riberena.py](src/SO2_03_sensibilidad_riberena.py) | Calcula áreas, solapamiento y frecuencia de selección. |
| [SO3_espectrotemporal.py](src/SO3_espectrotemporal.py) | Audita observaciones, calcula descriptores, tendencias y sensibilidad al soporte. |
| [descargar.py](src/descargar.py) y [preparar.py](src/preparar.py) | Recuperan polígonos municipales, contrastan la máscara y extraen muestras interiores. |
| [evaluar.py](src/evaluar.py) | Entrena las regresiones logísticas, reserva bloques y estima diferencias pareadas. |
| [probar_SO2.py](src/probar_SO2.py) y [comprobar.py](src/comprobar.py) | Prueban hidrología, soporte temporal y resultados esperados. Ejecuta `python src/comprobar.py` sin descargar la serie. |

## Alcance científico

La referencia municipal representa coberturas de 2021. La serie incluye fechas posteriores, por lo que la comparación es retrospectiva. Solo 67 sitios de la muestra principal pertenecen al corredor. Las métricas globales corresponden a interiores de polígonos cartografiados y no estiman la exactitud de toda la ribera. No se infiere degradación ni aptitud para restauración a partir de una tendencia espectral.

[Consultar métodos, ecuaciones y controles](docs/metodos.md) · [Protocolo de evaluación](docs/protocolo.md) · [Fuentes y diccionario de datos](datos/README.md)
