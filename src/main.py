import p1_newton

def obtener_datos(ruta):
    x, y = [], []
    with open(ruta) as ar:
        ar.readline()
        for linea in ar:
            linea = linea.rstrip().split(',')
            if linea[0] == '' or linea[1] == '':
                continue
            x.append(float(linea[0]))            
            y.append(float(linea[1]))
    return x, y

if __name__ == '__main__':
    ruta = './data/lluvia_talca.csv'
    x, y = obtener_datos(ruta)
    tabla = p1_newton.iterar_diferencias(x, y, 13, 4)

    b5 = p1_newton.diferencias_divididas(x, y, 13, 5)
    error = p1_newton.error_estimado(b5, x, 13, 5, 48)    

    vex = 82.4
    vap = p1_newton.newton_regresivo(x, tabla, 13, 48)

    print(f"Error absoluto: {p1_newton.error_absoluto(vex, vap):.4f} mm")
    print(f"Error relativo: {p1_newton.error_relativo(vex, vap):.4f} %")
    print(f"Error real: {p1_newton.error_real(vex, vap):.4f} mm")