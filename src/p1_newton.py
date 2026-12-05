'''
k = indice del nodo inicial
i = orden de la diferencia dividida
'''
def diferencias_divididas(x, y, k, i):
    if i == 0:
        return y[k]
    return (
        diferencias_divididas(x, y, k+1, i-1) - diferencias_divididas(x, y, k, i-1)
    ) / (x[k + i] - x[k])

def iterar_diferencias(x, y, k, i):
    tabla = []
    for j in range(k, k+i+1):
        fila = []
        for orden in range(k+i-j+1):
            fila.append(round(diferencias_divididas(x, y, j, orden), 4))
        tabla.append(fila)
    return tabla

def newton_regresivo(x, tabla, k, t):
    n = len(tabla)
    b = []

    for i in range(n):
        b.append(tabla[n-1-i][i])

    resultado = b[0]
    producto = 1

    for i in range(1, n):
        producto *= t - x[k+n-i]
        resultado += b[i] * producto

    return round(resultado, 4)

def error_estimado(b, x, k, i, t):
    producto = 1
    for j in range(i):
        producto *= t - x[k+j]
    return round(b*producto, 4)

def error_absoluto(vex, vap):
    return abs(vex - vap)

def error_relativo(vex, vap):
    return error_absoluto(vex, vap) / abs(vex) * 100

def error_real(vex, vap):
    return vex - vap