import p1_newton
import p2_vandermonde_lagrange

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


    
if __name__ == '__main__':
    x1, y1 = obtener_datos('./data/lluvia_talca.csv', [0, 1], [float, float])
    fecha, x2, y2 = obtener_datos('./data/caudal_maule.csv', [0, 1, 2], [str,  float, float])

    p1_resolucion(x1, y1)
    p2_resolucion(fecha, x2, y2)