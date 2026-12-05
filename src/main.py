import p1_newton
import p2_vandermonde_lagrange
import p3_derivacion
import p4_integracion
import p5_volumenes

def obtener_datos(ruta, columnas, tipos):
    datos = []
    for i in range(len(columnas)): datos.append([])
    with open(ruta  ) as ar:
        ar.readline()
        for linea in ar:
            linea = linea.rstrip().split(',')
            if any(linea[c] == '' for c in columnas):
                continue
            for i in range(len(columnas)):
                datos[i].append(tipos[i](linea[columnas[i]]))
    return datos

def p1_resolucion(x, y):
    # (1) Tabla 1 de diferencias divididas hasta orden 4
    tabla = p1_newton.iterar_diferencias(x, y, 13, 4)
    for i in tabla: 
        for j in i:
            print(j,end='\t')
        print()

    # (2) t=40 esta mas cerca de {39, 42, 45, 51, 54} t=54 que de t=39
    vap = p1_newton.newton_regresivo(x, tabla, 13, 48)
    print("\nP(48) = ", vap)

    # (3) agregamos t=57, estimamos el error en P(48)
    b5 = p1_newton.diferencias_divididas(x, y, 13, 5)
    error = p1_newton.error_estimado(b5, x, 13, 5, 48)    
    print("\nError estimado:", error)

    # (4) encontramos el valor exacto P(48)=82.4
    vex = 82.4
    print(f"\nError absoluto: {p1_newton.error_absoluto(vex, vap):.4f} mm")
    print(f"Error relativo: {p1_newton.error_relativo(vex, vap):.4f} %")
    print(f"Error real: {p1_newton.error_real(vex, vap):.4f} mm")

def p2_resolucion(fecha, x, y):
    # (1) Armar y resolver vandermonde
    a = [
        [0, 0, 0, 1],
        [1,1, 1, 1],
        [8, 4, 2, 1],
        [27, 9, 3, 1]
    ]
    b = [1072.99, 3442.50, 5481.77, 5210.95]
    xvm = p2_vandermonde_lagrange.gauss.gauss(a, b, 'parcial')[0]
    xev = p2_vandermonde_lagrange.evaluar(xvm, 2.5)
    print(xev)

    # (2) Resolver con lagrange
    xlg = [0, 1, 2, 3]
    fx = [1072.99, 3442.50, 5481.77, 5201.95]
    lk = p2_vandermonde_lagrange.lagrange(xlg, fx, 2.5)
    print(sum(lk))
    print(xvm)

    # (3) Derivar
    dx = p2_vandermonde_lagrange.derivar(xvm)
    soluciones = p2_vandermonde_lagrange.formula_general(dx)
    soluciones = p2_vandermonde_lagrange.pertenece(soluciones, xlg)
    ddx = p2_vandermonde_lagrange.derivar(dx)
    xddv = p2_vandermonde_lagrange.evaluar(ddx, soluciones[0])
    if xddv < 0: 
        peak = p2_vandermonde_lagrange.evaluar(xvm, soluciones[0])
        dia, hora, minutos = p2_vandermonde_lagrange.instante_a_fecha(soluciones[0])
        print(f'{fecha[x.index(dia)]} {hora}:{minutos}')
        print('instante maximo: ', soluciones[0])
        print('caudal maximo: ', peak)

    # (4) Polinomio de grado 2
        a = [
        [1, 1, 1],
        [4, 2, 1],
        [9, 3, 1]
    ]
    b = [3442.50, 5481.77, 5210.95]
    xvm2 = p2_vandermonde_lagrange.gauss.gauss(a, b, 'parcial')[0]
    dx = p2_vandermonde_lagrange.derivar(xvm2)
    # Igualar la primera derivada a cero: ax + b = 0
    t = -dx[1] / dx[0]
    ddx = p2_vandermonde_lagrange.derivar(dx)
    xddv = p2_vandermonde_lagrange.evaluar(ddx, t)
    if 1 <= t <= 3 and xddv < 0:
        peak = p2_vandermonde_lagrange.evaluar(xvm2, t)
        dia, hora, minutos = p2_vandermonde_lagrange.instante_a_fecha(t)
        print(f'{fecha[x.index(dia)]} {hora}:{minutos}')
        print('Instante maximo:', t)
        print('Caudal maximo:', peak)

def p3_resolucion(x:list, y:list, fecha, x2:list, y2:list):
    x = x.copy()
    y = y.copy()
    # (1) Diferenciacion centrada
    t = [6, 18, 30, 54, 78]
    dpt = p3_derivacion.derivacion_centrada(x, y, t, 3)
    print(f'\nLluvia mas intensa: t={t[dpt.index(max(dpt))]} con {max(dpt)}mm/h')

    # (2) Dato adicional
    indice = x.index(78)
    x.insert(indice, 77)
    y.insert(indice, 141.5)

    indice = x.index(78) + 1
    x.insert(indice, 79)
    y.insert(indice, 148.7)
    dp78 = p3_derivacion.derivacion_centrada(x, y, [78], 1)
    print(round(dp78[0], 4))

    # (3) Convertir a metros cubicos
    imax = max(dpt)/1000#m/h
    a = 232*10**6#m²
    volumen = imax * a#m³/h
    print(f'm³/h {round(volumen, 4)}')

    # (4) tabla 2 con h = 24h
    t = [1, 2, 3, 4, 5, 6, 7]
    dqt = p3_derivacion.derivacion_centrada(x2, y2, t, 1)
    print(f'Subio más rápido: dia {t[dqt.index(max(dqt))]}')
    print(f'Bajo más rápido: dia {t[dqt.index(min(dqt))]}')
    for i in range(len(dqt)-1):
        if dqt[i] * dqt[i+1] < 0: print(f'Cambio de signo entre t={t[i]} y t={t[i+1]}')

def p4_resolucion(fecha, x, y):
    t=[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]
    h = 86400
    # (1)
    it = p4_integracion.trapecio(x, y, t, h)
    print(f'\nTrapecio: {it/10**6:.4f} Mm³')
    # (2)
    is13 = p4_integracion.simpson13(x, y, t, h)
    print(f'Simpson1/3: {is13/10**6:.4f} Mm³')
    # (3)
    is38 = p4_integracion.simpson38(x, y, t, h)
    print(f'Simpson3/8: {is38/10**6:.4f} Mm³')
    # (4)
    inc4 = p4_integracion.newton_cotes4(x, y, t, h)
    print(f'Newton-Cotes n=4: {inc4/10**6:.4f} Mm³')
    # (5) Comparacion con embalse Colbun
    vnormal = 268.15*12*h
    vexceso = is13 - vnormal
    vcolbun = 1544*10**6
    porcentaje = (vexceso/vcolbun)*100
    print(f'Volumen normal: {vnormal/10**6:.4f} Mm³')
    print(f'Volumen exceso: {vexceso/10**6:.4f} Mm³')
    print(f'Porcentaje respecto a Colbun: {porcentaje:.4f}%')

def p5_resolucion(x, y):
    # (1) Volumen total y piscinas olimpicas
    v = p5_volumenes.volumen_lluvia(y[x.index(96)], 232)
    piscinas = p5_volumenes.piscinas(v)

    print(f'\nVolumen total: {v:.4f} m³')
    print(f'Piscinas olimpicas: {piscinas:.4f}')

    # (2) Obtener P(48) estimado
    tabla = p1_newton.iterar_diferencias(x, y, 13, 4)
    vap = p1_newton.newton_regresivo(x, tabla, 13, 48)
    vex = 82.4

    p24 = y[x.index(24)]
    p72 = y[x.index(72)]

    l23ap = p5_volumenes.lluvia_diaria(p24, vap)
    l24ap = p5_volumenes.lluvia_diaria(vap, p72)

    l23ex = p5_volumenes.lluvia_diaria(p24, vex)
    l24ex = p5_volumenes.lluvia_diaria(vex, p72)

    print(f'23 junio estimado: {l23ap:.4f} mm')
    print(f'23 junio real: {l23ex:.4f} mm')
    print(f'Diferencia: {l23ap-l23ex:.4f} mm')

    print(f'24 junio estimado: {l24ap:.4f} mm')
    print(f'24 junio real: {l24ex:.4f} mm')
    print(f'Diferencia: {l24ap-l24ex:.4f} mm')
    
if __name__ == '__main__':
    x1, y1 = obtener_datos('./data/lluvia_talca.csv', [0, 1], [float, float])
    fecha, x2, y2 = obtener_datos('./data/caudal_maule.csv', [0, 1, 2], [str,  float, float])

    p1_resolucion(x1, y1)
    p2_resolucion(fecha, x2, y2)
    p3_resolucion(x1, y1, fecha, x2, y2)
    p4_resolucion(fecha, x2, y2)
    p5_resolucion(x1, y1)