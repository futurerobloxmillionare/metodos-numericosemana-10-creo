import numpy as np

# =============================================
# LABORATORIO 12 - Metodos Numericos
# =============================================

# Ingreso de la funcion por el usuario
print("Ingresa la funcion a integrar (usa 'x' como variable)")
print("Ejemplos: 1/np.sqrt(2*np.pi) * np.e**(-x**2/2)  |  np.cos(x**2)  |  x**5 - 2*x**3 + 4")
func_str = input("f(x) = ")

def f(x):
    return eval(func_str)

# Limites de integracion
a = float(input("Limite inferior a: "))
b = float(input("Limite superior b: "))

# Valor exacto para calcular error
valor_exacto = float(input("Valor exacto de la integral (para calcular error): "))

# =============================================
# DETECCION SI ES POLINOMICA
# =============================================
def es_polinomica(func_str):
    # si no tiene funciones trigonometricas ni exponenciales probablemente es polinomio
    funciones_especiales = ['sin', 'cos', 'tan', 'exp', 'log', 'sqrt', 'pi']
    for fn in funciones_especiales:
        if fn in func_str:
            return False
    return True

def grado_polinomio(func_str):
    # busca el mayor exponente en la funcion
    import re
    exponentes = re.findall(r'\*\*(\d+)', func_str)
    if exponentes:
        return max(int(e) for e in exponentes)
    return 1

es_poli = es_polinomica(func_str)

if es_poli:
    grado = grado_polinomio(func_str)
    print(f"\n>> Funcion detectada como POLINOMICA de grado {grado}")
else:
    print("\n>> Funcion NO polinomica detectada")

# =============================================
# REGLA DEL TRAPECIO COMPUESTA  (N=12)
# =============================================
def trapecio_compuesto(f, a, b, N=12):
    h = (b - a) / N
    suma = f(a) + f(b)
    puntos = 0
    for i in range(1, N):
        suma += 2 * f(a + i*h)
        puntos += 1
    puntos += 2  # extremos
    return (h/2) * suma, puntos

# =============================================
# SIMPSON 1/3 COMPUESTA (N=12)
# =============================================
def simpson13_compuesto(f, a, b, N=12):
    # N debe ser par
    if N % 2 != 0:
        N += 1
    h = (b - a) / N
    suma = f(a) + f(b)
    puntos = 0
    for i in range(1, N):
        if i % 2 == 0:
            suma += 2 * f(a + i*h)
        else:
            suma += 4 * f(a + i*h)
        puntos += 1
    puntos += 2
    return (h/3) * suma, puntos

# =============================================
# SIMPSON 3/8 COMPUESTA (N=12)
# =============================================
def simpson38_compuesto(f, a, b, N=12):
    # N debe ser multiplo de 3
    while N % 3 != 0:
        N += 1
    h = (b - a) / N
    suma = f(a) + f(b)
    puntos = 0
    for i in range(1, N):
        if i % 3 == 0:
            suma += 2 * f(a + i*h)
        else:
            suma += 3 * f(a + i*h)
        puntos += 1
    puntos += 2
    return (3*h/8) * suma, puntos

# =============================================
# GAUSS-LEGENDRE (calculo algoritmico de nodos y pesos)
# =============================================
def gauss_legendre_nodos_pesos(n):
    # calcula raices del polinomio de Legendre con metodo de Newton
    nodos = []
    pesos = []
    
    for i in range(1, n//2 + 1):
        # estimacion inicial
        xi = np.cos(np.pi * (i - 0.25) / (n + 0.5))
        
        # iteracion de Newton para encontrar la raiz
        for _ in range(100):
            p0 = 1.0
            p1 = xi
            for k in range(2, n+1):
                p2 = ((2*k - 1) * xi * p1 - (k-1) * p0) / k
                p0 = p1
                p1 = p2
            # derivada
            dp = n * (p0 - xi * p1) / (1 - xi**2)
            dx = p1 / dp
            xi -= dx
            if abs(dx) < 1e-15:
                break
        
        nodos.append(-xi)
        nodos.append(xi)
        
        # calcular peso
        p0 = 1.0
        p1 = xi
        for k in range(2, n+1):
            p2 = ((2*k-1)*xi*p1 - (k-1)*p0) / k
            p0 = p1
            p1 = p2
        dp = n * (p0 - xi*p1) / (1 - xi**2)
        w = 2.0 / ((1 - xi**2) * dp**2)
        pesos.append(w)
        pesos.append(w)
    
    # si n es impar agregar el nodo 0
    if n % 2 != 0:
        nodos.append(0.0)
        p0, p1 = 1.0, 0.0
        for k in range(2, n+1):
            p2 = ((2*k-1)*0.0*p1 - (k-1)*p0) / k
            p0 = p1
            p1 = p2
        dp = n * p0  # derivada en 0
        w = 2.0 / (dp**2)
        pesos.append(w)
    
    return np.array(nodos), np.array(pesos)

def gauss_legendre(f, a, b, n=5):
    # cambio de variable de [-1,1] a [a,b]
    nodos, pesos = gauss_legendre_nodos_pesos(n)
    
    # transformacion
    t = 0.5 * (b - a) * nodos + 0.5 * (b + a)
    resultado = 0.5 * (b - a) * np.sum(pesos * f(t))
    puntos = n
    return resultado, puntos

# =============================================
# SELECCION AUTOMATICA DE n PARA GAUSS-LEGENDRE
# si es polinomica de grado g, necesitamos n = ceil((g+1)/2)
# =============================================
if es_poli:
    grado = grado_polinomio(func_str)
    n_optimo = int(np.ceil((grado + 1) / 2))
    print(f">> Para polinomio grado {grado}: n optimo de Gauss-Legendre = {n_optimo}")
    n_gauss = n_optimo
else:
    n_gauss = 5  # usar 5 nodos para no polinomicas

# =============================================
# CALCULAR TODO
# =============================================
trap_res, trap_pts = trapecio_compuesto(f, a, b)
simp13_res, simp13_pts = simpson13_compuesto(f, a, b)
simp38_res, simp38_pts = simpson38_compuesto(f, a, b)
gauss_res, gauss_pts = gauss_legendre(f, a, b, n_gauss)

# errores absolutos
trap_err = abs(trap_res - valor_exacto)
simp13_err = abs(simp13_res - valor_exacto)
simp38_err = abs(simp38_res - valor_exacto)
gauss_err = abs(gauss_res - valor_exacto)

# =============================================
# MOSTRAR RESULTADOS
# =============================================
print("\n")
print("=" * 70)
print(f"  Integral de f(x) en [{a}, {b}]")
print(f"  Valor exacto: {valor_exacto}")
print("=" * 70)
print(f"{'Metodo':<25} | {'Puntos F(x)':>11} | {'Aproximacion':>14} | {'Error Absoluto':>14}")
print("-" * 70)
print(f"{'Trapecio Compuesto':<25} | {trap_pts:>11} | {trap_res:>14.10f} | {trap_err:>14.2e}")
print(f"{'Simpson 1/3 Compuesto':<25} | {simp13_pts:>11} | {simp13_res:>14.10f} | {simp13_err:>14.2e}")
print(f"{'Simpson 3/8 Compuesto':<25} | {simp38_pts:>11} | {simp38_res:>14.10f} | {simp38_err:>14.2e}")
print(f"{'Gauss-Legendre':<25} | {gauss_pts:>11} | {gauss_res:>14.10f} | {gauss_err:>14.2e}")
print("=" * 70)


# =============================================
# EJEMPLOS DE USO:
# =============================================
# Integral 1: 1/np.sqrt(2*np.pi) * np.e**(-x**2/2)
#   a=0, b=3, valor_exacto=0.603474480406291
#
# Integral 2: np.cos(x**2)
#   a=0, b=2, valor_exacto=0.46146146243321634
#
# Integral 3: x**5 - 2*x**3 + 4
#   a=-2, b=3, valor_exacto=98.33333333333333
# =============================================
