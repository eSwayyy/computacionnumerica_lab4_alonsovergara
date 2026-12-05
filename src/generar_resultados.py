from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# Se ejecuta main.py desde la raiz del repositorio.
resultados = Path('results')


def formato(valor):
    if isinstance(valor, float):
        return f'{valor:.4f}'
    return str(valor)


def escribir(nombre, texto, modo='a'):
    resultados.mkdir(exist_ok=True, parents=True)
    with open(resultados / nombre, modo, encoding='utf-8') as ar:
        ar.write(texto)


def tabla_md(nombre, encabezados, filas):
    texto = '| ' + ' | '.join(encabezados) + ' |\n'
    texto += '| ' + ' | '.join(['---'] * len(encabezados)) + ' |\n'
    for fila in filas:
        valores = []
        for valor in fila:
            valores.append(formato(valor))
        texto += '| ' + ' | '.join(valores) + ' |\n'
    escribir(nombre, texto + '\n')


def guardar_grafico(nombre):
    resultados.mkdir(exist_ok=True, parents=True)
    plt.tight_layout()
    plt.savefig(resultados / nombre, dpi=160)
    plt.close()


# Pregunta 1

def p1_tabla(x, tabla, k):
    nombre = 'p1_newton.md'
    escribir(nombre, '# P1 - Interpolación de Newton\n\n## (1) Diferencias divididas\n\n', 'w')
    filas = []
    for i in range(len(tabla)):
        fila = [x[k+i]]
        for j in tabla[i]:
            fila.append(j)
        while len(fila) < 6:
            fila.append('')
        filas.append(fila)
    tabla_md(nombre, ['t [h]', 'Orden 0 [mm]', 'Orden 1 [mm/h]', 'Orden 2 [mm/h²]',
                      'Orden 3 [mm/h³]', 'Orden 4 [mm/h⁴]'], filas)


def p1_interpolacion(x, y, vap):
    nombre = 'p1_newton.md'
    escribir(nombre, f'## (2) Interpolación regresiva\n\nP(48) = **{vap:.4f} mm**.\n\n')
    # Solo se dibujan los nodos y el valor ya calculado, sin recalcular Newton.
    plt.figure()
    plt.scatter(x[13:18], y[13:18], label='Nodos conocidos')
    plt.scatter([48], [vap], marker='x', s=80, label='Valor estimado')
    plt.xlabel('Tiempo [h]')
    plt.ylabel('Lluvia acumulada [mm]')
    plt.title('P1 - Dato perdido y nodos de interpolación')
    plt.legend()
    plt.grid(alpha=0.3)
    guardar_grafico('p1_interpolacion.png')
    escribir(nombre, '![Nodos y dato estimado](p1_interpolacion.png)\n\n')


def p1_error_estimado(b5, error):
    nombre = 'p1_newton.md'
    escribir(nombre, '## (3) Error estimado\n\n')
    tabla_md(nombre, ['Concepto', 'Valor', 'Unidad'], [
        ['b5', f'{b5:.4e}', 'mm/h⁵'], ['Error estimado', error, 'mm']])


def p1_errores(vex, absoluto, relativo, real):
    nombre = 'p1_newton.md'
    escribir(nombre, '## (4) Comparación con el dato real\n\n')
    tabla_md(nombre, ['Concepto', 'Valor', 'Unidad'], [
        ['P(48) real', vex, 'mm'], ['Error absoluto', absoluto, 'mm'],
        ['Error relativo', relativo, '%'], ['Error real', real, 'mm']])


# Pregunta 2

def p2_vandermonde(a, b, xev, xvm):
    nombre = 'p2_vandermonde_lagrange.md'
    escribir(nombre, '# P2 - Vandermonde y Lagrange\n\n## (1) Sistema de Vandermonde\n\n', 'w')
    filas = []
    for i in range(len(a)):
        filas.append(a[i] + [b[i]])
    tabla_md(nombre, ['t³', 't²', 't', '1', 'B [m³/s]'], filas)
    tabla_md(nombre, ['Coeficiente', 'Valor'], [['a3', xvm[0]], ['a2', xvm[1]],
                                               ['a1', xvm[2]], ['a0', xvm[3]]])
    escribir(nombre, f'P(2.5) por Vandermonde = **{xev:.4f} m³/s**.\n\n')


def p2_lagrange(xlg, fx, lk, total, xev):
    nombre = 'p2_vandermonde_lagrange.md'
    escribir(nombre, '## (2) Lagrange\n\n')
    filas = []
    for i in range(len(xlg)):
        filas.append([xlg[i], fx[i], lk[i]])
    tabla_md(nombre, ['t [días]', 'Q(t) [m³/s]', 'Q(t) · L(2.5) [m³/s]'], filas)
    tabla_md(nombre, ['Método', 'P(2.5) [m³/s]'], [['Vandermonde', xev], ['Lagrange', total]])
    if abs(xev-total) > 0.0001:
        escribir(nombre, '**Advertencia:** las evaluaciones no coinciden. Se conservan los datos y los resultados recibidos del main.\n\n')


def p2_peak(grado, xvm, dx, ddx, xddv, t, peak, fecha, hora, minutos):
    nombre = 'p2_vandermonde_lagrange.md'
    inciso = 3 if grado == 3 else 4
    escribir(nombre, f'## ({inciso}) Peak del polinomio de grado {grado}\n\n')
    for etiqueta, coef in [('P(t)', xvm), ("P'(t)", dx), ("P''(t)", ddx)]:
        escribir(nombre, f'- Coeficientes de {etiqueta}: ' + ', '.join(formato(v) for v in coef) + '\n')
    escribir(nombre, '\n')
    tabla_md(nombre, ['Concepto', 'Resultado'], [
        ['Instante máximo [días]', t], ['Caudal máximo [m³/s]', peak],
        ["P''(t*)", xddv], ['Fecha y hora (GMT)', f'{fecha} {hora:02d}:{minutos:02d}']])
    # Grafico de la forma del polinomio usando los coeficientes recibidos.
    # Esta evaluacion es solo para dibujar la curva, no para recalcular el peak.
    tx = []
    q = []
    inicio = 0 if grado == 3 else 1
    for i in range(201):
        ti = inicio + (3-inicio)*i/200
        valor = 0
        for coef in xvm:
            valor = valor*ti + coef
        tx.append(ti)
        q.append(valor)
    plt.figure()
    plt.plot(tx, q, label=f'Polinomio de grado {grado}')
    plt.scatter([t], [peak], marker='x', s=80, label='Peak calculado')
    plt.xlabel('Tiempo [días]')
    plt.ylabel('Caudal [m³/s]')
    plt.title(f'P2 - Peak de grado {grado}')
    plt.legend()
    plt.grid(alpha=0.3)
    grafico = f'p2_peak_grado{grado}.png'
    guardar_grafico(grafico)
    escribir(nombre, f'![Peak de grado {grado}]({grafico})\n\n')


# Pregunta 3

def p3_intensidad(t, dpt, tmax, imax):
    nombre = 'p3_derivacion.md'
    escribir(nombre, '# P3 - Diferenciación numérica\n\n## (1) Intensidad con h = 3 h\n\n', 'w')
    filas = []
    for i in range(len(t)):
        filas.append([t[i], dpt[i]])
    tabla_md(nombre, ['t [h]', "P'(t) [mm/h]"], filas)
    escribir(nombre, f'Mayor intensidad: **{imax:.4f} mm/h**, en t = {tmax} h.\n\n')
    plt.figure()
    plt.bar([str(v) for v in t], dpt)
    plt.xlabel('Tiempo [h]')
    plt.ylabel('Intensidad [mm/h]')
    plt.title('P3 - Intensidad de lluvia')
    guardar_grafico('p3_intensidad.png')
    escribir(nombre, '![Intensidad de lluvia](p3_intensidad.png)\n\n')


def p3_pasos(dpt78, dp78):
    nombre = 'p3_derivacion.md'
    escribir(nombre, '## (2) Comparación de pasos en t = 78 h\n\n')
    tabla_md(nombre, ['h [h]', "P'(78) [mm/h]"], [[3, dpt78], [1, dp78]])


def p3_volumen(volumen):
    escribir('p3_derivacion.md', f'## (3) Volumen por hora\n\n**{volumen:.4f} m³/h**.\n\n')


def p3_caudal(t, dqt, subida, bajada):
    nombre = 'p3_derivacion.md'
    escribir(nombre, '## (4) Variación del caudal con h = 1 día\n\n')
    filas = []
    for i in range(len(t)):
        filas.append([t[i], dqt[i]])
    tabla_md(nombre, ['t [días]', "Q'(t) [(m³/s)/día]"], filas)
    escribir(nombre, f'- Subió más rápido: día {subida}.\n- Bajó más rápido: día {bajada}.\n\n')
    plt.figure()
    plt.bar([str(v) for v in t], dqt)
    plt.axhline(0, linewidth=0.8)
    plt.xlabel('Tiempo [días]')
    plt.ylabel('Variación del caudal [(m³/s)/día]')
    plt.title('P3 - Tasas de variación del caudal')
    guardar_grafico('p3_variacion_caudal.png')
    escribir(nombre, '![Variación del caudal](p3_variacion_caudal.png)\n\n')


def p3_cambio_signo(t1, t2):
    escribir('p3_derivacion.md', f'Cambio de signo entre t = {t1} y t = {t2}.\n\n')


# Pregunta 4

def p4_trapecio(it):
    nombre = 'p4_integracion.md'
    escribir(nombre, '# P4 - Integración de Newton-Cotes\n\n## (1)-(4) Volúmenes\n\n', 'w')
    escribir(nombre, '| Método | Volumen [Mm³] |\n| --- | --- |\n')
    escribir(nombre, f'| Trapecio | {it/10**6:.4f} |\n')


def p4_simpson13(is13):
    escribir('p4_integracion.md', f'| Simpson 1/3 | {is13/10**6:.4f} |\n')


def p4_simpson38(is38):
    escribir('p4_integracion.md', f'| Simpson 3/8 | {is38/10**6:.4f} |\n')


def p4_newton_cotes4(inc4):
    escribir('p4_integracion.md', f'| Newton-Cotes n=4 | {inc4/10**6:.4f} |\n\n')


def p4_colbun(vnormal, vexceso, porcentaje):
    nombre = 'p4_integracion.md'
    escribir(nombre, '## (5) Comparación con Colbún\n\n')
    tabla_md(nombre, ['Concepto', 'Valor', 'Unidad'], [
        ['Volumen normal', vnormal/10**6, 'Mm³'], ['Volumen exceso', vexceso/10**6, 'Mm³'],
        ['Porcentaje respecto a Colbún', porcentaje, '%']])


# Pregunta 5

def p5_volumen(v, piscinas):
    nombre = 'p5_volumenes.md'
    escribir(nombre, '# P5 - Volúmenes de lluvia\n\n## (1) Volumen total y piscinas\n\n', 'w')
    tabla_md(nombre, ['Concepto', 'Resultado', 'Unidad'], [
        ['Volumen total', v, 'm³'], ['Piscinas olímpicas', piscinas, 'piscinas']])


def p5_lluvia_diaria(l23ap, l23ex, l24ap, l24ex):
    nombre = 'p5_volumenes.md'
    escribir(nombre, '## (2) Lluvia diaria\n\n')
    tabla_md(nombre, ['Fecha', 'Estimada [mm]', 'Real [mm]', 'Diferencia [mm]'], [
        ['23 de junio', l23ap, l23ex, l23ap-l23ex],
        ['24 de junio', l24ap, l24ex, l24ap-l24ex]])
