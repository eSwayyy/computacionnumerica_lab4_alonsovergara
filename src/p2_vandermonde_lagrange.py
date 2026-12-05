import gauss
import math

def evaluar(polinomio, t):
    res = 0
    n = len(polinomio) - 1
    for i in polinomio:
        res += (t**n)*i
        n -= 1
    return res

def derivar(polinomio: list):
    polinomio = polinomio.copy()
    n = len(polinomio) - 1
    polinomio.pop()

    for i in range(len(polinomio)):
        polinomio[i] = polinomio[i] * n
        n -= 1
    return polinomio

def formula_general(polinomio:list):
    return ((-polinomio[1] + (polinomio[1]**2-4*polinomio[0]*polinomio[2])**0.5)/(2*polinomio[0]), 
        (-polinomio[1] - (polinomio[1]**2-4*polinomio[0]*polinomio[2])**0.5)/(2*polinomio[0]))

def pertenece(soluciones, x):
    aux = []
    for t in soluciones:
        if min(x) <= t <= max(x):
            aux.append(t)
    return aux

def instante_a_fecha(t):
    dia = int(t)
    hora = (t - int(t))*24
    minutos = (hora - int(hora))*60
    return dia, int(hora), int(minutos)



def lagrange(x:list, fxk:list, t:float):
    lk = []

    for k in range(len(x)):
        lki = fxk[k]
        for i in range(len(x)):
            if i!=k: lki *= ((t - x[i]) / (x[k] - x[i]))
        lk.append(lki)
    return lk

