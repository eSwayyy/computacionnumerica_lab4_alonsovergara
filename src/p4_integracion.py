def trapecio(x, y, t, h):
    it = 0
    it += y[x.index(t[0])] + y[x.index(t[-1])]
    aux = 0
    for i in t[1:-1]:
        aux += y[x.index(i)]
    aux *= 2
    it += aux
    return (h/2)*it

def simpson13(x, y, t, h):
    it = 0
    it += y[x.index(t[0])] + y[x.index(t[-1])]
    aux = 0
    for i in range(1, len(t)-1, 2):
        aux += y[x.index(t[i])]
    aux *= 4
    aux2 = 0
    for i in range(2, len(t)-1, 2):
        aux2 += y[x.index(t[i])]
    aux2 *= 2
    it += aux + aux2
    return (h/3)*it

def simpson38(x, y, t, h):
    it = y[x.index(t[0])] + y[x.index(t[-1])]
    aux = 0
    aux2 = 0
    for i in range(1, len(t)-1):
        if i % 3 == 0:
            aux2 += y[x.index(t[i])]
        else:
            aux += y[x.index(t[i])]
    aux *= 3
    aux2 *= 2
    it += aux + aux2
    return (3*h/8)*it

def newton_cotes4(x, y, t, h):
    it = 7*(y[x.index(t[0])] + y[x.index(t[-1])])
    aux = 0
    aux2 = 0
    aux3 = 0
    for i in range(1, len(t)-1):
        if i % 4 == 0:
            aux3 += y[x.index(t[i])]
        elif i % 2 == 0:
            aux2 += y[x.index(t[i])]
        else:
            aux += y[x.index(t[i])]
    aux *= 32
    aux2 *= 12
    aux3 *= 14
    it += aux + aux2 + aux3
    return (2*h/45)*it