# Grandes deslizamientos en la Região Serrana de Río de Janeiro

El proyecto estudia 488 deslizamientos de más de 9.000 m² registrados en enero de 2011 en la Região Serrana (Brasil). Incluye análisis exploratorio del relieve y modelación del tamaño de los movimientos mediante regresiones espaciales.

| Cuaderno | Contenido |
| --- | --- |
| [Analisis_Geoespacial.ipynb](Analisis_Geoespacial.ipynb) | Descripción geomorfométrica, K-Means, Ward, Moran, LISA, centrografía, KDE y contrastes topográficos. |
| [Modelacion_Espacial.ipynb](Modelacion_Espacial.ipynb) | Regresiones OLS, SLX, SAR y SEM, modelos jerárquicos, CAR de Leroux y combinación de niveles. Diagnósticos, comparación y validación por bloques geográficos. |

Los modelos se refieren al tamaño de los grandes movimientos del inventario seleccionado. El alcance es observacional y no estima la probabilidad de ocurrencia de deslizamientos.

## Ejecución local

Usa **Python 3.13 de 64 bits**. Después de clonar el repositorio, abre una terminal en la carpeta que contiene el cuaderno y `requirements.txt`. Solo necesitas internet para instalar las dependencias.

**Windows · PowerShell**

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m jupyterlab Analisis_Geoespacial.ipynb
```

**macOS o Linux**

```bash
python3.13 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -m jupyterlab Analisis_Geoespacial.ipynb
```

En JupyterLab, ejecuta todas las celdas del cuaderno elegido en orden. También puedes abrir `Modelacion_Espacial.ipynb` directamente. Cada cuaderno carga los insumos desde `data/` y funciona de manera independiente. Si usas VS Code, abre la carpeta del proyecto y selecciona el intérprete de `.venv` como kernel del cuaderno.

## Datos y resultados

| Carpeta | Contenido |
| --- | --- |
| [data/vector](data/vector/) | Inventario de 488 polígonos con área, pendiente media y elevación media. |
| [data/raster](data/raster/) | Modelo de elevación Copernicus GLO-30, pendiente y orientación clasificada. Las tres capas tienen píxeles de 30 m. |
| [docs](docs/) | [Artículo](docs/Articulo.pdf) y [presentación](docs/Presentacion.pptx) del estudio. |

El inventario y los rásteres ya están preparados en EPSG:31983. El cuaderno parte de esas capas y usa el modelo de elevación como fondo de los mapas. No requiere Google Drive ni QGIS.

El cuaderno de análisis exploratorio genera **14 tablas CSV** en `resultados/tablas/` y **12 figuras PNG** en `resultados/figuras_articulo/`. Para comprobar la ejecución, abre `10_superficies_raster.csv` y verifica que la fila `Deslizada` tenga 10.258 píxeles. Al volver a ejecutar el cuaderno se actualizan los archivos con el mismo nombre.

La ejecución del cuaderno de modelación genera **32 tablas CSV, 14 figuras PNG y un PDF vectorial** en `resultados/modelacion_espacial/`. Incluye VIF, diagnósticos de residuos, comparación frente a la media de entrenamiento, estabilidad de coeficientes, sensibilidad a la construcción del grafo, diagramas de caja de Moran y RMSE y gráficos de asociaciones geomorfométricas con intervalos de confianza aproximados del 95 %. Se utiliza PySAL para los modelos espaciales del curso y [modelos_espaciales.py](modelos_espaciales.py) para la estimación gaussiana marginal de CAR y la validación. La estructura CAR multinivel sigue el modelo de Leroux presentado en el taller del profesor, con estimación por máxima verosimilitud en Python.

## Material de referencia

[Curso Análisis Geoespacial, profesor Edier Aristizábal](https://github.com/edieraristizabal/AnalisisGeoespacial/tree/c071f743f22e8a17305368226dafd57f86598d90/Notebooks). Los cuadernos del proyecto enlazan los talleres consultados dentro de las respectivas secciones.
