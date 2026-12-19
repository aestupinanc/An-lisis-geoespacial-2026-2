# Grandes deslizamientos en la Região Serrana de Río de Janeiro

El [cuaderno de análisis](Analisis_Geoespacial.ipynb) estudia 488 deslizamientos de más de 9.000 m² registrados en enero de 2011. Compara su área, pendiente y elevación, identifica perfiles y examina cómo se agrupan en el espacio. El análisis es descriptivo y no estima el riesgo de futuros deslizamientos.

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

En JupyterLab, ejecuta todas las celdas en orden. Si usas VS Code, abre la carpeta del proyecto y selecciona el intérprete de `.venv` como kernel del cuaderno.

## Datos y resultados

| Carpeta | Contenido |
| --- | --- |
| [data/vector](data/vector/) | Inventario de 488 polígonos con área, pendiente media y elevación media. |
| [data/raster](data/raster/) | Modelo de elevación Copernicus GLO-30, pendiente y orientación clasificada. Las tres capas tienen píxeles de 30 m. |
| [docs](docs/) | [Artículo](docs/Articulo.pdf) y [presentación](docs/Presentacion.pptx) del estudio. |

El inventario y los rásteres ya están preparados en EPSG:31983. El cuaderno parte de esas capas y usa el modelo de elevación como fondo de los mapas. No requiere Google Drive ni QGIS.

Una ejecución completa genera **14 tablas CSV** en `resultados/tablas/` y **12 figuras PNG** en `resultados/figuras_articulo/`. Para comprobar la ejecución, abre `10_superficies_raster.csv` y verifica que la fila `Deslizada` tenga 10.258 píxeles. Al volver a ejecutar el cuaderno se actualizan los archivos con el mismo nombre.
