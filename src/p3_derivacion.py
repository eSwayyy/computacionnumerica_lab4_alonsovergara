def derivacion_centrada(x:list, y:list, t, h):
    dt = []
    for i in t:
        dti = (y[x.index(i+h)] - y[x.index(i-h)])/(2*h)
        dt.append(dti)
    return dt