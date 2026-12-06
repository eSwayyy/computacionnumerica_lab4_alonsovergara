## Identificación

* **Autor**: Alonso Vergara\
* **Asignatura**: Computación numérica (INF-321)\
* Universidad católica del Maule
* **Seccion**: S2
* [**Link del repositorio**](https://github.com/eSwayyy/computacionnumerica_lab4_alonsovergara)

***

## Pregunta 1 — Recuperar el dato perdido (Interpolación de Newton)

### 1.1. Tabla de diferencias divididas hasta orden 4

Utilizamos los nodos:
$$
S = {39 42, 45, 51, 54}
$$

Se usó la formula de orden general:
$$
f[x_k,..., x_{k+1}] = \frac{f[k+1]-f[x_k]}{x_{k+1}-x_k}
$$

#### Reemplazo de valores:
Diferencia de orden 1:
$$
f[39,42] = \frac{77.1-77.4}{42-39}=0.9000
$$

Diferencia de orden 2:
$$
f[39,42,45] = \frac{0.433333...-0.9}{45-39}=-0.0778
$$

#### Resultados:
|t(h)|Orden 0|Orden 1|Orden 2|Orden 3|Orden 4|
|---|---|---|---|---|---|
|39|74.4000|0.8999|-0.0777|0.02129|**-0.0023**|
|42|77.1000|0.4333|0.1777 |**-0.0145**|   |
|45|78.4000|2.0333|**0.0037** |   |   |
|51|90.6000|**2.0666**|   |   |   |
|54|**96.8000**|   |  |   |   |

Mediante las diferencias divididas obtenemos los coeficientes necesarios para construir el polinomio interpolante de Newton, incluso cuando los nodos no son equiespaciados.

### 1.2. Elección de la fórmula de Newton y estimación de P(48)

Primero comprobamos a qué extremo está más cerca el nodo perdido:
$$
|48-39|=9h
$$
$$
|48-54|=6h
$$
Por esta razón elegimos Newton regresivo, cuya formula es:
$$
N(t)=b_0+b_1(t-x_4)
+b_2(t-x_4)(t-x_3)
+b_3(t-x_4)(t-x_3)(t-x_2)
+b_4(t-x_4)(t-x_3)(t-x_2)(t-x_1)
$$
Los coeficientes los obtenemos de la diagonal regresiva de la tabla:
$$
B = \begin{pmatrix}96.8000\\2.0666\\0.0037\\-0.0145\\-0.0023\end{pmatrix}
$$
Resolviendo $N(48)$:
$$
N(48)=96.8+\frac{31}{15}(-6)
+\frac{1}{270}(-6)(-3)
-\frac{47}{3240}(-6)(-3)(3)
-\frac{29}{12150}(-6)(-3)(3)(6)
$$
Resultado:
$$
P(48) = 82.9100mm
$$

Esto quiere decir que a las 00:00 del 24 de junio se habían acumulado 82.91mm de lluvia. Utilizar newton progresivo no cambiaría el resultado debido al teorema de unicidad del polinomio interpolante.

### 1.3. Estimación del error incorporando el nodo t = 57

Agregamos un sexto nodo, $t=47$, cuyo valor de lluvia acumulada es 102.2mm

Para calcular error estimado utilizamos:
$$
E_{est}=f[x_0,...,x_5]\prod_{j=0}^4(t-x_j)
\tag{1}
$$
Calculamos la diferencia dividida de orden 5:
$$
b_5=f[39, 42, 45, 51, 54, 57] = \frac{1}{5832}
$$
Reemplazando en (1):
$$
E_{est}=\frac{1}{5832}(9)(6)(3)(-3)(-6) = +0.5mm
$$

El término adicional de Newton nos estima una corrección positiva de 0.5mm sobre el valor interpolado. Esto no nos garantiza una cota para el error.

### 1.4. Error absoluto, relativo y comparación con el error estimado

El valor exacto recuperado es 82.4mm

Para calcular que diferencia hay entre el valor aproximado y el valor real:
$$
E_{abs} = |v_{ex}- V_{ap}|
$$

$$
E_{rel} = \frac{E_{abs}}{|V_{ex}|}*100
$$

Reemplazando con nuestros valores:
$$
E_{abs} = |82.4- 82.9| = 0.5100mm
$$
$$
E_{rel} = \frac{0.51}{|82.4|}*100=0.6189\%
$$

El polinomio sobreestima la lluvia acumulada en 0.51mm, El error estimado y el real presentan magnitudes similares, pero signos opuesto. Esto puede deberse a que los datos de lluvia no garantiazan que la función sea 5 veces derivable, condición necesaria para la fórmula teória del error.

## Pregunta 2 — ¿Cuándo y cuánto fue el peak de la crecida? (Vandermonde y Lagrange)

### 2.1. Planteamiento y resolución del sistema de Vandermonde

Utilizamos los nodos:
$$
S={0,1,2,3}
$$
Planteamos el sistema de ecuaciones:
$$
AX=B
$$
$$
\begin{pmatrix}
0 & 0 & 0 & 0\\
1 & 1 & 1 & 1\\
8 & 4 & 2 & 1\\
27 & 9 & 3 & 1\\
\end{pmatrix}
\begin{pmatrix}
a_3\\
a_2\\
a_1\\
a_0\\
\end{pmatrix}=
\begin{pmatrix}
1072.99\\
3442.50\\
5481.77\\
5201.95\\
\end{pmatrix}
$$
Resolvimos el sistema reutilizando la eliminación gaussiana con pivoteo parcial del laboratorio anterior.

#### Resultados
|Coef.|Valor|
|---|---|
|a_3|-329.9750|
|a_2|824.8050|
|a_1|1874.6800|
|a_0|1072.9900|

Por lo tanto:
$$
P_3(t)=-329.9750t^3+824.8050t^2
+1874.6800t+1072.9900
$$
El polinomio obtenido pasa exactamente por los cuatro nodos conocidos y permite estimar el caudal en instantes intermedios.

### 2.2. Polinomio de Lagrange y verificación en t = 2,5
Para calcular los polinomios base de lagrange:
$$
L_k(t)=\prod_{i=0, \, i!=k}^n\frac{t-x_i}{x_k-x_i}
$$
Los cuatro polinomios base son:
$$
L_0(t)=\frac{(t-1)(t-2)(-t3)}{-6}
$$
$$
L_1(t)=\frac{t(t-2)(-t3)}{2}
$$
$$
L_2(t)=\frac{t(t-1)(-t3)}{-2}
$$
$$
L_3(t)=\frac{t(t-1)(t-2)}{6}
$$
Evaluando cada uno en $t=2.5$:
|k|L_k(2.5) |f(x_k)L_k(2.5)[m³/s]|
|---|---|---|
|0|0.0625|67.0619|
|1|−0.3125|−1075.7813|
|2|0.9375|5139.1594|
|3|0.3125|1628.4219|

Para armar el polinomio interpolante de Lagrange:
$$
P_n(t)=\sum_{k=0}^nf(x_k)L_k(t)
$$
Reemplazando:
$$
P_3(2.5)=1072.99(0.0625)+3442.50(-0.3125)+5481.77(0.9375)+5210.95(0.3125)
$$
Para Vandermonde:
$$
P_3(2.5)=-329.975(2.5)^3+824.805(2.5)^2+1874.68(2.5)+1072.99
$$

|Método|Caudal en \(t=2.5\) [m³/s]|
|---|---|
|Vandermonde|	5758.8619|
|Lagrange|	5758.8619|
|Diferencia|	0.0000|

Ambos métodos entregan el mismo resultado, ya que construyen el mismo polinomio interpolante, aunque mediante procedimientos distintos.

### 2.3. Derivación del polinomio cúbico y cálculo del peak

Al derivar el polinomio nos queda:
$$
P_3'(t)=-989.925t^2+1649.61t+1874.68 
$$
Podemos notar que para encontrar las raíces de esta funcion, podemos usar la formula general:
$$
t_{1,2}=\frac{-b\pm\sqrt{b^2-4ac}}{2a}
$$
Reemplazando
$$
\frac{-1649.61\pm\sqrt{1649.61^2-4(-989.925)(1874.68)}}
{2(-989.925)}
$$
Obtenemos las raíces:
$$
t_1=0.7755, t2=2.4419
$$
De forma inmediata descartamos la raíz negativa que no pertenece al intervalo $[0,3]$\
Comprobamos que sea un máximo mediante la segunda derivada:
$$
P_3''(t)=-1979.85t+1649.61
$$
$$
P_3''(2.4419)\approx 3185.0249<0
$$
Finalmente, evaluamos el polinomio original en el instante máximo:
$$
P_3(2.4419)=-329.975(2.4419)^3+824.805(2.4419)^2+1874.68(2.4419)+1072.99=5764.2986m^3/s
$$
Osea que en el instante máximo $2.4419$ hubo un caudal máximo de $5764.2986$, sin embargo, ese instante queda un poco ambiguo, para transformarlo a fecha:
$$
(2.4419-2)*24=10.6061\\
(10.6061-10)*60=36.3645
$$
Se estima que el máximo instante fue el 24 de junio a las 10:36, alcanzando un caudal de $5764.2986$. 
### 2.4. Polinomio de grado 2, comparación de peaks e interpolación o extrapolación

Repetimos el proceso usando los nodos:
$$
S={1,2,3}
$$
$$
\begin{pmatrix}
1 & 1 & 1\\
4 & 2 & 1\\
9 & 3 & 1
\end{pmatrix}
\begin{pmatrix}
a_2\\a_1\\a_0
\end{pmatrix}
=
\begin{pmatrix}
3442.50\\5481.77\\5210.95
\end{pmatrix}
$$
Aplicamos Gauss:
$$
P_2(t)=-1155.045t^2+5504.405t-906.86
$$
Derivamos:
$$
P_2'(t)=-2310.09t+5504.405
$$
Igualamos a cero y despejamos
$$
t=\frac{5504.4505}{2310.09}=2.3828 \ \text{dias}
$$
La segunda derivada es negativa ya que el factor que acompaña la incognita es menor a cero. Evaluamos el polinomio original en la raíz obtenida.
$$
P_3(2.3828)=-329.975(2.3828)^3+824.805(2.3828)^2+1874.68(2.3828)+1072.99=5650.9958m^3/s
$$
#### Tabla comparativa
|Indicador|	Grado 3| Grado 2|
|---|---|---|
|Instante [días]|2.4419	|2.3828|
|Caudal máximo [m³/s]|5764.2986|5650.9958|
|Fecha	|24/06/2023|	24/06/2023|
|Hora aproximada (GMT)|10:36|09:11|

|||
|---|---|
|![imagen1](results/p2_peak_grado2.png)|![imagen1](results/p2_peak_grado3.png)|
|Peak grado 2|Peak grado 3|

El polinomio de grado 3 estima un caudal máximo posible aproximadamente $113.3037m^3/s$ superior al de grado 2 y sitúa el peak unos 85 minutos después. 

## Pregunta 3 — Tasas de variación (Diferenciación numérica)

### 3.1. Tabla de intensidad de lluvia con h = 3 h

Utilizamos la formula de la primera derivada centrada del [Formulario Unidad 4](assets/formularioU4.pdf)
$$
f(x_i)\approx \frac{f_{i+1}-f_{i-1}}{2h} \ \text{con}\ h=3 \ \text{horas.}
$$
Por ejemplo, para $t=6$:
$$
P'(6)\approx \frac{P(9)-P(3)}{2*3}\\
P'(6)\approx \frac{26.3-1-4}{6}
$$
#### Resultados:
|t [h]|P(t-h) [mm]|P(t+h) [mm]|P'(t) [mm/h]|
|---|---|---|---|
|6|1.4000|23.6000|3.7000|
|18|36.7000|53.0000|2.7167|
|30|55.8000|70.7000|2.4833|
|54|90.6000|102.2000|1.9333|
|78|122.7000|149.7000|4.5000|

Entre los instantes evaluados, la mayor intensidad ocurrió en $t=78$, correspondiente al 25 de junio a las 06:00, con una intensidad  de $4.5mm/h$

### 3.2. Intensidad de lluvia con h = 1 h y comparación de resultados

Agregamos los datos adicionales de lluvia para utilizar $h=1$ hora.\
Reemplazando:
$$
P'(78)\approx \frac{148.7-141.5}{2*1}\\
$$

|Paso|Intensidad [mm/h]|
|---|---|
|h=3|horas|4.5000|
|h=1|hora|3.6000|
|Diferencia absoluta|0.9000|

Verificamos que el paso $h=1$ representa mejor la intensidad local porque utiliza mediciones más cercanas al instante de interés. Además el error de truncamiento de la fórmula centrada es de orden $O(h^2)$.

### 3.3. Conversión de la mayor intensidad a metros cúbicos por hora

Utilizamos la mayor intensidad obtenida en el inciso 3.1 y la superficie de Talca, que corresponde a 232 km².

Para calcular el volumen de agua por hora:

$$
V_h=I_{max}*A
$$

Convertimos la intensidad de mm/h a m/h y la superficie de km² a m²:

$$
I_{max}=\frac{4.5}{1000}=0.0045 \ \text{m/h}
$$

$$
A=232*10^6 \ \text{m}^2
$$

Reemplazando:

$$
V_h=0.0045*232*10^6=1044000.0000 \ \text{m}^3/\text{h}
$$

En el instante de mayor intensidad evaluado, se estima que sobre Talca caían aproximadamente 1.044 millones de metros cúbicos de agua por hora, suponiendo que la lluvia se distribuyó de manera uniforme sobre toda la comuna.

### 3.4. Tabla de variación del caudal, máximos, mínimos y cambio de signo

Utilizamos nuevamente la fórmula de la primera derivada centrada, pero esta vez con $h=1$ día.

$$
Q'(t)\approx\frac{Q(t+h)-Q(t-h)}{2h}
$$

Por ejemplo, para $t=1$:

$$
Q'(1)\approx\frac{Q(2)-Q(0)}{2*1}
$$

Reemplazando:

$$
Q'(1)\approx\frac{5481.77-1072.99}{2}=2204.3900
$$

Repetimos este procedimiento para los instantes desde $t=1$ hasta $t=7$.

#### Resultados:

|t [días]|Q(t-h) [m³/s]|Q(t+h) [m³/s]|Q'(t) [(m³/s)/día]|
|---|---|---|---|
|1|1072.9900|5481.7700|2204.3900|
|2|3442.5000|5210.9500|884.2250|
|3|5481.7700|3530.8300|-975.4700|
|4|5210.9500|2414.4600|-1398.2450|
|5|3530.8300|1980.5300|-775.1500|
|6|2414.4600|1658.5900|-377.9350|
|7|1980.5300|1457.8100|-261.3600|

Podemos notar que el caudal aumentó más rápidamente en $t=1$, correspondiente al 23 de junio, y disminuyó más rápidamente en $t=4$, correspondiente al 26 de junio.

El cambio de signo ocurre entre $t=2$ y $t=3$, lo que indica que el caudal pasó de aumentar a disminuir. Esto coincide con los instantes máximos estimados mediante los polinomios de grado 2 y 3 de la pregunta anterior, ya que ambos pertenecen a este intervalo.

![Variacion](results/p3_variacion_caudal.png)

## Pregunta 4 — ¿Cuántos metros cúbicos evacuó el Maule? (Integración de Newton-Cotes por tramos)

### 4.1. Regla del trapecio

Para calcular el volumen de agua que pasó por el río Maule entre el 22 de junio y el 4 de julio, utilizamos los nodos desde $t=0$ hasta $t=12$, obteniendo 12 subintervalos.

Como el caudal está expresado en m³/s, debemos convertir el paso de días a segundos:

$$
h=24*60*60=86400 \ \text{s}
$$

Utilizamos la fórmula del trapecio compuesto del [Formulario Unidad 4](assets/formularioU4.pdf):

$$
I_T\approx\frac{h}{2}\left[f_0+2\sum_{i=1}^{n-1}f_i+f_n\right]
$$

Reemplazando:

$$
I_T\approx\frac{86400}{2}[1072.99+2(3442.50+5481.77+...+1533.62)+1488.36]
$$

Para expresar el resultado en millones de metros cúbicos, dividimos por $10^6$.

#### Resultados:

|Intervalo [días]|Volumen [Mm³]|
|---|---:|
|[0,1]|195.0692|
|[1,2]|385.5285|
|[2,3]|461.9255|
|[3,4]|377.6449|
|[4,5]|256.8365|
|[5,6]|189.8636|
|[6,7]|157.2100|
|[7,8]|134.6285|
|[8,9]|120.4096|
|[9,10]|116.8845|
|[10,11]|125.7047|
|[11,12]|130.5495|
|**Total**|**2652.2549**|

Mediante la regla del trapecio aproximamos el comportamiento del caudal de forma lineal entre cada par de nodos consecutivos, obteniendo un volumen total estimado de 2652.2549 millones de metros cúbicos de agua durante los 12 días.

### 4.2. Regla de Simpson 1/3

Utilizamos la fórmula de Simpson 1/3 compuesta del [Formulario Unidad 4](assets/formularioU4.pdf):

$$
I_{S1/3}\approx\frac{h}{3}\left[f_0+4\sum_{\substack{i=1\\i\ impar}}^{n-1}f_i+2\sum_{\substack{i=2\\i\ par}}^{n-2}f_i+f_n\right]
$$

Como este método requiere una cantidad par de subintervalos, podemos dividir nuestros 12 subintervalos en 6 bloques de 2 subintervalos cada uno.

Por ejemplo, para el primer bloque $[0,2]$:

$$
I_0\approx\frac{h}{3}[f_0+4f_1+f_2]
$$

Reemplazando:

$$
I_0\approx\frac{86400}{3}[1072.99+4(3442.50)+5481.77]
$$

Repetimos el procedimiento para los 6 bloques y sumamos los resultados.

#### Resultados:

|Intervalo [días]|Volumen [Mm³]|
|---|---:|
|[0,2]|585.3531|
|[2,4]|859.8643|
|[4,6]|436.8730|
|[6,8]|290.0938|
|[8,10]|234.7724|
|[10,12]|259.1726|
|**Total**|**2666.1292**|

A diferencia del trapecio, Simpson 1/3 aproxima el comportamiento del caudal mediante polinomios de grado 2, obteniendo un volumen superior en 13.8743 Mm³ al del método anterior.

### 4.3. Regla de Simpson 3/8

Utilizamos la fórmula de Simpson 3/8 del [Formulario Unidad 4](assets/formularioU4.pdf):

$$
I_{S3/8}\approx\frac{3h}{8}[f_0+3f_1+3f_2+f_3]
$$

Este método requiere que la cantidad de subintervalos sea múltiplo de 3, por lo que dividimos nuestros 12 subintervalos en 4 bloques de 3 subintervalos cada uno.

Por ejemplo, para el primer bloque $[0,3]$, reemplazando:

$$
I_0\approx\frac{3*86400}{8}[1072.99+3(3442.50)+3(5481.77)+5210.95]
$$

Repetimos el procedimiento para los 4 bloques y sumamos los resultados.

#### Resultados:

|Intervalo [días]|Volumen [Mm³]|
|---|---:|
|[0,3]|1071.0387|
|[3,6]|810.8861|
|[6,9]|410.1574|
|[9,12]|374.1325|
|**Total**|**2666.2148**|

Simpson 3/8 aproxima el comportamiento del caudal mediante polinomios de grado 3. Podemos notar que el resultado es bastante similar al obtenido mediante Simpson 1/3, teniendo una diferencia de solamente 0.0856 Mm³.

### 4.4. Fórmula cerrada de Newton-Cotes de n = 4

Utilizamos la fórmula cerrada de Newton-Cotes de $n=4$:

$$
I_{NC4}\approx\frac{2h}{45}[7f_0+32f_1+12f_2+32f_3+7f_4]
$$

Como este método utiliza 5 nodos por bloque, dividimos nuestros 12 subintervalos en 3 bloques de 4 subintervalos cada uno.

Por ejemplo, para el primer bloque $[0,4]$, reemplazando:

$$
I_0\approx\frac{2*86400}{45}[7(1072.99)+32(3442.50)+12(5481.77)+32(5210.95)+7(3530.83)]
$$

Repetimos el procedimiento para los 3 bloques y sumamos los resultados.

#### Resultados:

|Intervalo [días]|Volumen [Mm³]|
|---|---:|
|[0,4]|1439.6866|
|[4,8]|725.8538|
|[8,12]|494.4228|
|**Total**|**2659.9633**|

#### Tabla comparativa de los métodos

|Método|Volumen [Mm³]|Orden del error compuesto|
|---|---:|---|
|Trapecio|2652.2549|$O(h^2)$|
|Simpson 1/3|2666.1292|$O(h^4)$|
|Simpson 3/8|2666.2148|$O(h^4)$|
|Newton-Cotes n=4|2659.9633|$O(h^6)$|

Podemos notar que los 4 métodos entregan resultados bastante similares, siendo el trapecio el que estima un menor volumen y Simpson 3/8 el que estima un mayor volumen. Newton-Cotes de $n=4$ entrega un resultado intermedio, aunque su mayor orden de error no nos garantiza que sea el más cercano al volumen real.
### 4.5. Exceso de volumen y comparación con la capacidad del embalse Colbún

En la pauta se establece que, en condiciones normales, el río habría mantenido un caudal de $286.15m^2/s$\
Por lo tanto, multiplicamos el caudal por el tiempo transcurrido:
$$
V_{normal} = \frac{268.15*12*86400}{10^6}\\
V_{normal} = 278.0179Mm^3
$$

Utilizamos el resultado obtenido en el inciso 2, y le restamos el volumen que habría transportado el río sin temporal.
$$
V_{exceso} = V_{S1/3} - V_{normal}
$$
Reemplazando:
$$
V_{exceso} = 2388.1113 \ \text{Mm}^3
$$
Además, según la pauta, la capacidad del embalse Colbún indica que es de 1544 millones de metros cúbicos.
$$
Porcentaje = \frac{V_{exceso}}{V_{Colbún}}*100\\
$$
Reemplazando:
$$
Porcentaje = \frac{2388.1113}{1544}*100 = 154.6704\%
$$
Oséa que el agua transportado por el río Maule durante el temporal habría sido suficiente para llenar aproximadamente ¡1.55 veces! el embalse Colbún, superando su capacidad por un 54.67%.\
Lo importante es que estamos comparando unicamente el volúmen adicional asociado al temporal, todo el volúmen transportado por el río. Estos datos nos ayudan a comprender la magnitud del temporal.

## Pregunta 5 — Metros cúbicos llovidos sobre Talca y análisis crítico

### 5.1. Volumen total de lluvia y piscinas olímpicas

Para calcular el volumen total de agua que cayó sobre Talca durante los 4 días, utilizamos la lluvia acumulada en $P(96)$ y la superficie de la comuna.

$$
V=P(96)*A
$$

Al igual que en el inciso 3.3, debemos convertir los mm a metros y los km² a m²:

$$
P(96)=\frac{155.8}{1000}=0.1558 \ \text{m}
$$

$$
A=232*10^6 \ \text{m}^2
$$

Reemplazando:

$$
V=0.155823210^6=36145600.0000 \ \text{m}^3
$$

Considerando que una piscina olímpica tiene una capacidad de 2500 m³, calculamos:

$$
N_{piscinas}=\frac{36145600}{2500}=14458.2400
$$

Se estima que durante los 4 días cayeron aproximadamente 36.15 millones de metros cúbicos de agua sobre Talca, lo que equivale a más de 14458 piscinas olímpicas, suponiendo que la lluvia se distribuyó de manera uniforme sobre toda la comuna.

### 5.2. Lluvia diaria utilizando P(48) estimado y real

Para calcular cuántos mm llovieron durante un día, debemos restar la lluvia acumulada al inicio del día a la acumulada al final de este.

$$
L=P(t_f)-P(t_i)
$$

Utilizando el valor estimado de la pregunta 1, $P(48)=82.9100$ mm:

Para el 23 de junio:

$$
L_{23}=P(48)-P(24)
$$

$$
L_{23}=82.91-54.6=28.3100 \ \text{mm}
$$

Para el 24 de junio:

$$
L_{24}=P(72)-P(48)
$$

$$
L_{24}=114.8-82.91=31.8900 \ \text{mm}
$$

Repetimos el procedimiento utilizando el valor real, $P(48)=82.4000$ mm:

$$
L_{23}=82.4-54.6=27.8000 \ \text{mm}
$$

$$
L_{24}=114.8-82.4=32.4000 \ \text{mm}
$$

#### Resultados:

|Fecha|Lluvia estimada [mm]|Lluvia real [mm]|Diferencia [mm]
|---|---|---|---|
|23 de junio|28.3100|27.8000|+0.5100|
|24 de junio|31.8900|32.4000|-0.5100
|Total|60.2000|60.2000|0.0000

Podemos notar que utilizando el valor estimado sobreestimamos la cantidad de lluvia del 23 de junio y subestimamos la del 24 de junio en 0.51 mm. Sin embargo, la cantidad total de lluvia acumulada durante ambos días no cambia, ya que las diferencias se compensan entre sí.

### 5.3. Teorema Fundamental del Cálculo y relación con las preguntas 3 y 4

Sabemos que la intensidad de lluvia corresponde a la tasa de variación de la lluvia acumulada respecto al tiempo:

$$
i(t)=P'(t)
$$

Según el Teorema Fundamental del Cálculo:

$$
\int_a^b P'(t)dt=P(b)-P(a)
$$

Por lo tanto:

$$
\int_0^{96}i(t)dt=P(96)-P(0)
$$

Reemplazando:

$$
\int_0^{96}i(t)dt=155.8-0=155.8000 \ \text{mm}
$$

Esto se relaciona directamente con la pregunta 3, donde mediante la derivación numérica obtuvimos la intensidad de lluvia a partir de los datos de lluvia acumulada. En la pregunta 4 realizamos el proceso inverso, donde mediante la integración numérica del caudal obtuvimos el volumen de agua transportado por el río.

### 5.4. Análisis crítico de los métodos de integración

Simpson 1/3 entrega una estimación razonable, ya que su orden de error $O(h^4)$ es superior al del trapecio, $O(h^2)$, y su resultado es bastante similar al de Simpson 3/8, también de orden $O(h^4)$. Aunque Newton-Cotes de $n=4$ tiene un orden $O(h^6)$, nuestros datos corresponden a promedios diarios y no a mediciones instantáneas, por lo que un mayor orden no nos garantiza una aproximación más cercana al volumen real

## Prompts utilizados

## Prompts utilizados

|N°|Pregunta e inciso|Herramienta y modelo|Prompt (textual)|Qué usó de la respuesta|Cómo lo verificó|
|---|---|---|---|---|---|
|1|P1|ChatGPT (GPT-6.2)|según estos dos pdf, y solo estos dos pdf, como hago para encontrar un valor perdido(pregunta 1 del laboratorio)|Explicación del método de interpolación de Newton y diferencias divididas.|Comparando las fórmulas con el material de clases.|
|2|P1.3|ChatGPT (GPT-6.2)|cuanto te dio el error?|Resultado de referencia del error estimado.|Comparando con el resultado obtenido mediante el código propio.|
|3|P1-P5|ChatGPT (GPT-6.2)|todos estos resultados tienes que estar en /resultados como tablas o gráficos, elige lo mas conveniente para cada uno y mete los datos calculados|Organización y representación de los resultados mediante tablas y gráficos.|Comparando los valores de las tablas con los resultados obtenidos por consola.|
|4|Documentación|ChatGPT (GPT-6.2)|haz el esqueleto de se secciones e incisos para el informe.md|Organización de las preguntas e incisos del informe.|Comparando el orden de los incisos con el enunciado.|