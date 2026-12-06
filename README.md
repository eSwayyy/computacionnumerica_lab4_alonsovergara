# Laboratorio 4 — Sistema frontal de junio 2023 en el Maule
Programa en Python que aplica métodos de interpolación, diferenciación e integración numérica a los datos de lluvia acumulada en Talca y caudal medio diario del río Maule durante el sistema frontal de junio de 2023.

**Autor**: Alonso Vergara\
**Asignatura**: Computación numérica (INF-321)\
**Sección**: S2\
Universidad Católica del Maule
***

### Requisitos
* **Lenguaje**: Python 3 (versión utilizada: 3.14.3)
* **Bibliotecas**: Matplotlib
* **Instalación de dependencias:**
```
pip install -r requirements.txt
```

### Ejecución
Desde la raíz del proyecto `./computacionnumerica_lab4_alonsovergara`:
```
python src/main.py
```
El programa ejecuta las cinco preguntas en orden y genera las tablas en Markdown y los gráficos en la carpeta `results/`.

### Estructura del proyecto
* `data/`: datos de lluvia acumulada (`lluvia_talca.csv`) y caudal medio diario (`caudal_maule.csv`).
* `src/`: implementación de los algoritmos y generación de resultados.
    * `main.py`: lectura de los datos y ejecución de las cinco preguntas.
    * `p1_newton.py`: interpolación de Newton y cálculo de errores.
    * `p2_vandermonde_lagrange.py`: interpolación mediante Vandermonde y Lagrange.
    * `p3_derivacion.py`: diferenciación numérica.
    * `p4_integracion.py`: integración mediante las reglas de Newton-Cotes.
    * `p5_volumenes.py`: cálculo de volúmenes y lluvia diaria.
    * `gauss.py`: eliminación gaussiana para resolver los sistemas de Vandermonde.
    * `generar_resultados.py`: generación de tablas y gráficos.
* `results/`: archivos generados durante la ejecución.
* `requirements.txt`: dependencias del proyecto.
* `.gitignore`: archivos excluidos del repositorio.
* `README.md`: descripción e instrucciones de ejecución.
* `informe.md`: desarrollo de las preguntas y análisis de los resultados.

### Herramientas de IA utilizadas
* **ChatGPT (GPT-6.2)**: explicación de los métodos numéricos, revisión de cálculos y generación de tablas y gráficos. El detalle de los prompts se encuentra en [informe.md](informe.md).
