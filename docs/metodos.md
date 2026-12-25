# Métodos y verificaciones

## SO1 · Un píxel a través del tiempo

Una celda de 10 m representa una posición común entre capas. Las bandas originales pueden tener resoluciones diferentes. El producto mensual ocupa 876 filas por 1.224 columnas en WGS 84 / UTM 18N. Cada archivo representa un mes desde enero de 2020 hasta diciembre de 2025.

| Grupo | Bandas | Tratamiento |
|---|---:|---|
| Reflectancia Sentinel-2 | 10 | Reflectancia de superficie escalada, máscara de nubes y sombras |
| Índices ópticos | 6 | NDVI, EVI, NDMI, NDRE, CI_RE y NBR calculados por escena |
| Sentinel-1 | 5 | VV, VH, razón lineal, razón en dB y ángulo de incidencia |
| Calidad | 5 | Conteos por sensor y tres indicadores de validez |
| Terreno | 2 | Elevación y pendiente estáticas |

El índice de vegetación usa la banda del infrarrojo cercano B8 y la roja B4. El índice de humedad sustituye B4 por B11.

$$
NDVI=\frac{B8-B4}{B8+B4},\qquad NDMI=\frac{B8-B11}{B8+B11}
$$

En el radar se obtiene la potencia lineal de cada escena con $P=10^{dB/10}$. Se calcula la mediana mensual por polarización y después la razón $Q=\mathrm{mediana}(P_{VH})/\mathrm{mediana}(P_{VV})$. El análisis conserva una sola órbita descendente, la 142.

**Ejemplo didáctico.** Una celda con tres observaciones radar y una óptica alcanza el mínimo de dos solo para radar. Entra en la categoría de radar exclusivo. Su NDVI mensual se considera ausente. No se rellena con radar. Los conteos corresponden a escenas o gránulos y pueden incluir una misma fecha.

## SO2 · De la ladera al cauce

El algoritmo Priority-Flood acondiciona el DEM y D8 asigna una dirección de flujo. Se enruta en la malla nativa de 12,5 m antes de transferir los resultados a 10 m. Se mantienen 4 km de margen para evitar cortar aportes en el borde de la cuenca.

$$
A_i=F_i\,\frac{12.5^2}{10^6},\qquad HAND_i=\max(0,z_i^*-z_{c(i)}^*)
$$

$F_i$ incluye la propia celda. Con 1.500 celdas, el área aportante es 0,234375 km². El índice $c(i)$ corresponde al primer cauce alcanzado siguiendo el flujo. La distancia horizontal se mide hasta la celda de cauce más cercana en planta. Los dos cauces de referencia pueden diferir.

| Ejemplo ilustrativo | Distancia | HAND | Solo D100 | H5/D100 |
|---|---:|---:|---|---|
| Fondo de valle | 80 m | 3 m | Sí | Sí |
| Ladera alta | 80 m | 24 m | Sí | No |
| Terraza distante | 130 m | 4 m | No | No |

La elección de red compara umbrales de 250, 500, 750, 1.000, 1.500 y 2.000 celdas. La calibración maximiza F1 con tolerancia de 50 m en bloques alternos de 1 km. Los vecinos se buscan en todo el dominio antes de separar los bloques puntuados. El F1 de 0,5342 en la reserva indica concordancia cartográfica interna con la red IGAC a 1:100.000.

Los cuatro límites de HAND (2, 5, 10 y 15 m) y cinco de distancia (25, 50, 75, 100 y 150 m) forman veinte escenarios. La frecuencia de selección es la fracción de escenarios que retienen una celda. En el caso H5/D100 quedan 35.453 celdas, frente a 175.147 con D100. Esa diferencia mide sensibilidad al criterio de terreno.

## SO3 · De la serie a un contraste espacial

Para cada una de NDVI y NDMI se calculan mediana, rango intercuartílico, P10, P90 y pendiente anual. VV y VH en dB y la razón VH/VV lineal aportan dos atributos por variable, mediana y rango intercuartílico. Así se obtienen diez atributos ópticos y seis de radar.

Se requieren 48 meses válidos y al menos tres observaciones de cada mes del calendario. La pendiente exige seis meses en cada año extremo y usa solo pares del mismo mes en años distintos.

$$
\widehat{\beta}=\operatorname{mediana}_{m,\,a<b}\left(\frac{x_{b,m}-x_{a,m}}{b-a}\right)
$$

Cada enero se compara con otros eneros. Con seis años completos existen 15 pares por mes y 180 pares por celda. En el análisis zonal se conservan meses con al menos 50 % de cobertura válida. La pendiente de las medianas mensuales de una zona puede diferir de la mediana de sus pendientes locales.

El clasificador ajusta una regresión logística balanceada por clase. Para cada bloque de prueba se excluyen del entrenamiento las muestras a menos de 200 m de cualquiera de sus puntos. La estandarización se aprende dentro de cada pliegue. Se agrupan las predicciones fuera de muestra y se calcula la media simple del F1 de cada clase.

$$
F1_{macro}=\frac{1}{K}\sum_{k=1}^K\frac{2TP_k}{2TP_k+FP_k+FN_k}
$$

La incertidumbre se estima con 5.000 remuestreos pareados de los bloques, condicionados a las predicciones obtenidas. Consulta el [protocolo](protocolo.md) para el muestreo, las cuatro comparaciones y la interpretación.

## Qué comprobar si cambia un resultado

1. Compara primero las huellas de los GeoTIFF archivados. Una exportación nueva puede ser válida sin coincidir byte a byte.
2. Revisa la grilla y el dominio. El dominio exportado tiene 514.963 celdas. La rasterización del límite por centro tiene 512.370. Los 1.202 sitios de evaluación principal pertenecen a ambas máscaras.
3. Verifica que el umbral elegido sea 1.500 y que H5/D100 conserve 35.453 celdas. SO3 se detiene si cambia el diseño hidrológico de referencia.
4. Comprueba los 1.406 interiores de polígonos antes de imponer soporte común. El servicio municipal puede cambiar. La prueba rápida preserva los atributos y clases de la ejecución de referencia.
