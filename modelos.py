import numpy as np
import matplotlib.pyplot as plt
#Formula para el mapa logisitico
def X(n, x0, r):
    Datos = [x0]
        
    for i in range(n):
        siguiente = r * (Datos[-1] * (1 - Datos[-1]))
        Datos.append(siguiente)
    return Datos

#Formula para calcular el factorial de un numero
def factorial(n: int) -> int:
    resultado = 1
    # Multiplica secuencialmente desde 2 hasta n
    for i in range(2, n + 1):
        resultado *= i
    return resultado

#Metodo de la biseccion
def biseccion(funcion, xl:float, xu:float, tolerancia, max_iter = 100):
    #Para verificar si los puntos escogidos estan bien
    if funcion(xl) * funcion(xu) > 0:
        print("Error: El intervalo inicial no garantiza una raíz.")
        return None, None, None

    #Declarando las varibales a ultizar
    iteracion:int = 0
    ea:float = 1.0
    xr_old:float = 0.0
    errores_historial = []

    while ea > tolerancia and iteracion < max_iter:
        #calculando el punto medio del intervalo
        xr = (xl + xu)/2.0
        
        #Obteniendo el error relativo
        if iteracion > 0:
            ea = abs((xr - xr_old)/xr)
            errores_historial.append(ea)
        
        #determinando en que lado del intervalo se encuentra la raiz
        test = funcion(xl) * funcion(xr)
        
        if test < 0:
            xu = xr
        elif test > 0:
            xl = xr
        else: 
            ea = 0.0
            
        xr_old = xr
        iteracion += 1
    
    return xr, errores_historial, iteracion

#Metodo de la falsa posicion
def falsaPosicion(funcion, xl:float, xu:float, tolerancia, max_iter = 100):
    #Para verificar si los puntos escogidos estan bien
    if funcion(xl) * funcion(xu) > 0:
        print("Error: El intervalo inicial no garantiza una raíz.")
        return None, None, None

    #Declarando las varibales a ultizar
    iteracion:int = 0
    ea:float = 1.0
    xr_old:float = 0.0
    errores_historial = []

    while ea > tolerancia and iteracion < max_iter:
        #para reducir calculo inecesario
        fl = funcion(xl)
        fu = funcion(xu)

        # Nueva fórmula para hallar xr (la recta secante)
        xr = xu - (fu * (xl - xu)) / (fl - fu)
        
        #Obteniendo el error relativo
        if iteracion > 0:
            ea = abs((xr - xr_old)/xr)
            errores_historial.append(ea)
        
        #determinando en que lado del intervalo se encuentra la raiz
        test = funcion(xl) * funcion(xr)
        
        if test < 0:
            xu = xr
        elif test > 0:
            xl = xr
        else: 
            ea = 0.0
            
        xr_old = xr
        iteracion += 1
    
    return xr, errores_historial, iteracion

#Metodo del punto fijo
def puntoFijo(funcion, x0:float , tolerancia ,max_iter = 100):
    #Variables a utilizar
    iteracion:int = 0
    ea:float = 1.0
    xr:float = x0
    errores_historial = []

    #implementando un bucle para hacer el metodo
    while ea > tolerancia and iteracion < max_iter:
        #Guardando el primer punto para luego medir el error
        xr_old = xr 

        #Asignando el punto siguiente mediante la funcion
        xr = funcion(xr_old)

        #Calculando el error desde la primera vuelta
        if xr != 0: #Esto lo hacemos para cuidarnos de la division por cero
            ea = abs((xr - xr_old)/ xr)
            errores_historial.append(ea)

        iteracion += 1

    return xr, errores_historial, iteracion

#Metodo de Newton-Raphson
def newtonRaphson(funcion, Dfuncion , x0:float , tolerancia ,max_iter = 100):
    #Variables a utilizar
    iteracion:int = 0
    ea:float = 1.0
    xr:float = x0
    errores_historial = []

    #implementando un bucle para hacer el metodo
    while ea > tolerancia and iteracion < max_iter:
        #Guardando el primer punto para luego medir el error
        xr_old = xr 
        df = Dfuncion(xr_old)
        
        #Verificando que la derivada no sea 0 para evitar errores
        if df == 0:
            print("Error: La derivada es cero. El método ha colapsado.")
            return None, None, None  #Abortamos sin usar break

        #Asignando el punto siguiente mediante la regla
        xr = xr_old - ((funcion(xr_old))/(df))

        #Calculando el error desde la primera vuelta
        # if xr != 0: #Esto lo hacemos para cuidarnos de la division por cero
        #     ea = abs((xr - xr_old)/ xr)
        #     errores_historial.append(ea)
        
        #Mejorando el calculo del error con un mejor comparacion, para utilizarlo en casos mas generales
        if abs(xr) > 1e-12:
            ea = abs((xr - xr_old) / xr)
        else:
            ea = abs(xr - xr_old)
        errores_historial.append(ea)

        iteracion += 1

    return xr, errores_historial, iteracion

#Metodo de la secante
#IDEA: Es similar al metodo de la falsa posicion, solo que utilizando un metodo abierto
def secante(funcion, x0:float, x1:float, tolerancia, max_iter = 100):
    iteracion: int = 0
    ea: float = 1.0
    errores_historial = []
    
    while ea > tolerancia and iteracion < max_iter:
        f0 = funcion(x0)
        f1 = funcion(x1)
        
        #Evitando la división por cero 
        if (f0 - f1) == 0.0:
            print("Error: División por cero. Pendiente nula.")
            return None, None, None

        # Fórmula de la secante
        x2 = x1 - (f1 * (x0 - x1)) / (f0 - f1)

        # Calculando el error
        if x2 != 0:
            ea = abs((x2 - x1) / x2)
            errores_historial.append(ea)

        # Deslizando los puntos para la siguiente vuelta
        x0 = x1
        x1 = x2
        
        iteracion += 1

    return x2, errores_historial, iteracion


#Métodos para solucionar sistemas lineales

#Sustitución forward
def sustitucion_forward(L, b):
    #Resolviendo Lx = b para L triangular inferior
    n = len(b)
    x = np.zeros(n, dtype=float)
    for k in range(n):
        if abs(L[k][k]) < 1e-15:
            raise ValueError(f"Elemento diagonal nulo en fila {k}.")
        suma = 0
        for i in range(k):
            suma = suma + L[k][i]*x[i]
        x[k] = (b[k] - suma) / L[k][k]
    return x

#sustitucion backward
def sustitucion_backward(U, b):
    ##Resolviendo Ux = b para U triangular superior
    n = len(b)
    x = np.zeros(n, dtype=float)
    for k in range(n - 1, -1, -1):
        if abs(U[k][k]) < 1e-15:
            raise ValueError(f"Elemento diagonal nulo en fila {k}.")
        suma = 0
        for i in range (k+1, n):
            suma = suma + U[k][i] * x[i]
        x[k] = (b[k] - suma) / U[k][k]
    return x

#Metodo de gauss con pivote
def gauss_pivoteo (A, b):
    n = len(b)
    A_copy = [fila[:] for fila in A]
    b_copy = b[:]

    #Etapa 1: Eliminacion hacia delante con pivoteo parcial
    for k in range(n-1):
        #Asumiendo inicialmente que el valor maximo esta en la fila actual k
        p = k 
        max_valor = abs(A_copy[k][k])
        #Buscando si hay un valor mas grande debajo en la misma columna k
        for i in range(k+1, n):
            if abs(A_copy[i][k]) > max_valor:
                max_valor = abs(A_copy[i][k])
                p = i
        #Si el maximo no esta en la fila k, intercambiamos la fila k con la fila p
        if p != k:
            #Intercambiamos de la fila completa en A
            for j in range(k, n): #Solo necesitamos intercambiar desde la columna k en adelante
                temp = A_copy[k][j]
                A_copy[k][j] = A_copy[p][j]
                A_copy[p][j] = temp
            #Intercambiamos la columna b tambien
            temp_b = b_copy[k]
            b_copy[k] = b_copy[p]
            b_copy[p] = temp_b
        #Verificando si es que toda la columan es cero
        if abs(A_copy[k][k]) < 1e-15:
            raise ValueError("El sistema no tiene solucion única")
        #Aplicando la eliminación gausiana
        for i in range(k+1, n):
            factor = A_copy[i][k]/A_copy[k][k]
            for j in range(k+1, n):
                A_copy[i][j] = A_copy[i][j] - factor*A_copy[k][j]
            b_copy[i] = b_copy[i] - factor*b_copy[k]
    #Finalemnte usamos el metodo sustitucion backward
    return sustitucion_backward(A_copy, b_copy)

#metodo de factorizacion LU (crout)
def factorizacion_lu_crout(A):
    n = len(A)
    #Creamos matrices L y U llenas de ceros
    L = [[0.0] * n for _ in range(n)]
    U = [[0.0] * n for _ in range(n)]
    #llenamos la diagonal de L con unos
    for i in range(n):
        L[i][i] = 1.0
    #Recorremos cada columna j, para resolver lA sumatoria
    for j in range(n):
        #PASO 1: Calculando los elementos de U (filas i <= j)
        for i in range(j + 1):
            suma = 0.0
            #La sumatoria va desde k = 0 hasta i - 1
            for k in range(i):
                suma += L[i][k] * U[k][j]    
            U[i][j] = A[i][j] - suma
        #Comprobación de seguridad: Si el pivote en U es cero, el método falla
        if abs(U[j][j]) < 1e-15:
            raise ValueError(f"Pivote cero detectado en U[{j}][{j}].")
        #PASO 2: Calculando los elementos de L (filas i > j)
        for i in range(j + 1, n):
            suma = 0.0
            # La sumatoria va desde k = 0 hasta j - 1
            for k in range(j):
                suma += L[i][k] * U[k][j]
            L[i][j] = (A[i][j] - suma) / U[j][j]
    #Finalemnte retornamos las matrices L y U        
    return L, U

#Ahora creamos la funcion para resolver el LU
def resolver_lu_simple(A, b):
    #Factorizamos la matriz A
    L, U = factorizacion_lu_crout(A)
    #Resolvemos L * d = b (Sustitución Forward)
    # Como L es triangular inferior, usamos sustitución hacia adelante
    d = sustitucion_forward(L, b)
    #Resolviendo U * x = d (Sustitución Backward)
    # Como U es triangular superior, usamos sustitución hacia atrás
    x = sustitucion_backward(U, d)
    
    return x

#Haciendo el metodo de cholesky
import math

def cholesky(A):
    n = len(A)
    #Creando una matriz G llena de ceros
    G = [[0.0] * n for _ in range(n)]
    #Recorremos fila por fila
    for i in range(n):
        #PASO 1: Calculando el elemento de la diagonal G[i][i]
        suma_cuadrados = 0.0
        #haciendo que k recorra las filas estrictamente por encima de i
        for k in range(i):
            suma_cuadrados += G[k][i] * G[k][i]
        valor_raiz = A[i][i] - suma_cuadrados
        #Validando: si es negativo o cero, no es Positiva Definida
        if valor_raiz <= 0:
            raise ValueError("La matriz no es Simétrica Positiva Definida.")
        G[i][i] = math.sqrt(valor_raiz)
        #PASO 2: Calculamos el resto de los elementos en la fila i (a la derecha)
        for j in range(i + 1, n):
            suma_cruzada = 0.0
            for k in range(i):
                #Multiplicando el elemento de la columna i por el de la columna j
                suma_cruzada += G[k][i] * G[k][j]    
            G[i][j] = (A[i][j] - suma_cruzada) / G[i][i]
            
    return G

#Codigo para la transpuesta de una matriz
def transponer_matriz(G):
    n = len(G)
    #Creando una nueva matriz llena de ceros
    G_T = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            #Asignamos invirtiendo los indices
            G_T[i][j] = G[j][i]
    return G_T

#Resolviendo cholesky
def resolver_cholesky(A, b):
    #Obtenemos G usando nuestro algoritmo de Cholesky
    G = cholesky(A)
    #Calculamos la transpuesta G^T
    G_T = transponer_matriz(G)
    #Resolvemos (G^T) * d = b
    d = sustitucion_forward(G_T, b)
    #Resolvemos G * x = d
    x = sustitucion_backward(G, d)
    
    return x

#Algoritmo para calcular la inversa de una matriz
def calcular_inversa(A):
    n = len(A)
    #Creando una matriz vacia para guardar la inversa
    A_inv = [[0.0] * n for _ in range(n)]
    #Resolvemos el sistema n veces (una por cada columna)
    for j in range(n):
        #Construimos la columna j de la matriz Identidad (vector I_j)
        I_j = [0.0] * n
        I_j[j] = 1.0
        #Usando nuestro metodo de Gauss para resolver A * x = I_j
        columna_solucion = gauss_pivoteo(A, I_j)
        #Guardamos esa solución como la columna j de nuestra matriz inversa
        for i in range(n):
            A_inv[i][j] = columna_solucion[i]
            
    return A_inv

#metodo para la norma de un vector
def norma_vec(v, tipo=2):
    #Calculando la norma vectorial 1, 2 o infinito ('inf')
    v = np.asarray(v, dtype=float)
    if tipo == 1:
        return float(np.sum(np.abs(v)))
    elif tipo == 2:
        return float(np.sqrt(np.sum(v ** 2)))
    elif tipo == 'inf':
        return float(np.max(np.abs(v)))
    else:
        raise ValueError("Tipo de norma no soportado. Use 1, 2 o 'inf'.")

#Metodo para la norma de una matriz
#axis=1: Suma horizontalmente (por filas)
#axis=0: Suma verticalmente (por columnas)
def norma_mat(A, tipo='F'):
    A = np.asarray(A, dtype=float)
    if tipo == 'F':
        #Suma el cuadrado de absolutamente todos los elementos y saca la raiz
        return float(np.sqrt(np.sum(A ** 2)))   
    elif tipo == 'inf':
        #1. np.abs(A) vuelve todo positivo.
        #2. np.sum(..., axis=1) suma cada fila individualmente, creando un vector de sumas.
        #3. np.max() saca el valor más grande de ese vector de sumas.
        return float(np.max(np.sum(np.abs(A), axis=1)))  
    elif tipo == 1:
        #Igual, pero axis=0 suma verticalmente (cada columna).
        return float(np.max(np.sum(np.abs(A), axis=0)))    
    else:
        raise ValueError("Tipo de norma no soportado. Use 'F', 'inf' o 1.")    

#Calculando el numero de condicion
def numero_condicion(A, tipo='F'):
    #Calculando kappa(A) = ||A|| * ||A^{-1}|| en la norma indicada
    A_inv = calcular_inversa(A)
    return norma_mat(A, tipo=tipo) * norma_mat(A_inv, tipo=tipo)

##########################################
#Metodos iterativos

#Producto escalar de dos vectores
def producto_escalar(u, v):
    n = len(u)
    suma = 0.0
    for i in range(n):
        suma = suma + u[i]*v[i]
    return suma

#Producto matriz por un vector
def matriz_por_vector(A, x):
    n = len(x)
    resultado = np.zeros(n, dtype = float)
    for i in range(n):
        suma = 0.0
        for j in range(n):
            suma = suma + A[i][j]*x[j]
        resultado[i] = suma
    return resultado

#Calculando el residuo r = Ax - b
def residuo(A, x, b):
    n = len(b)
    Ax = matriz_por_vector(A, x)
    r = np.zeros(n, dtype=float)
    for i in range(n):
        r[i] = Ax[i] - b[i]
    return r

# Calculando el delta entre dos iteraciones
def calcular_delta(x_nuevo, x_anterior):
    n = len(x_nuevo)
    delta = 0.0
    for i in range(n):
        diferencia = abs(x_nuevo[i] - x_anterior[i])
        if diferencia > delta:
            delta = diferencia
    return delta

def es_simetrica(A, tol=1e-12):
    n = len(A)

    for i in range(n):
        for j in range(i + 1, n):
            if abs(A[i][j] - A[j][i]) > tol:
                return False

    return True

#Metodo jacobi
def jacobi(A, b, tol=1e-8, max_iter=1000):
    n = len(b)
    x = np.zeros(n, dtype=float)
    #Verificando la diagonal
    for i in range(n):
        if abs(A[i][i]) < 1e-15:
            raise ValueError("Elemento diagonal nulo")
    #Una vez verificado, comenzamos con las iteraciones
    for k in range(max_iter):
        x_nuevo = np.zeros(n, dtype=float)#Creando el vector donde se guardarn los nuevos valores
        for i in range(n):
            suma = 0.0
            for j in range(n):
                if j != i:
                    suma  = suma + A[i][j]*x[j]
            x_nuevo[i] = (b[i] - suma)/A[i][i]
        #Calculamos la delta
        delta = calcular_delta(x_nuevo, x)
        #Actualizamos el vector
        x = x_nuevo
        #Comprobando la convergencia
        r = residuo(A, x, b)
        if delta < tol and norma_vec(r, 'inf') < tol:
            return x, k + 1, delta

    raise ValueError("Jacobi no alcanzo la convergencia")

#Metodo de SOR
def sor(A, b, omega =1.2, tol= 1e-8, max_iter=1000):
    n = len(b)
    x = np.zeros(n, dtype=float)
    #Verificando el parametro w
    if omega<=0 or omega >=2:
        raise ValueError("Omega debe estar entre 0 y 2")
    #verificando la diagonal
    for i in range(n):
            if abs(A[i][i]) < 1e-15:
                raise ValueError("Elemento diagonal nulo")
    #Comenzando las iteraciones
    for k in range(max_iter):
        # Guardamos los valores anteriores
        x_anterior = x.copy()
        for i in range (n):
            suma = 0.0
            for j in range(n):
                if j != i:
                    suma = suma + A[i][j]*x[j]
            #Calculamos el valor de Gauss-Seidel
            x_gs = (b[i] - suma)/A[i][i]
            #Aplicamos la relajacion
            x[i] = (1 - omega)*x[i] + omega*x_gs
        # Calculamos delta
        delta = calcular_delta(x, x_anterior)
        # Calculando el residuo
        r = residuo(A, x, b)
        #comprobando la convergencia
        if delta < tol and norma_vec(r, 'inf') < tol:
            return x, k + 1, delta

    raise ValueError("SOR no alcanzo la convergencia")

#Metodo Gauss- seidel
def gauss_seidel(A, b, tol=1e-8, max_iter=1000):
    return sor(A, b, omega=1.0, tol=tol, max_iter=max_iter)

# Metodo de maximo descenso
def maximo_descenso(A, b, tol=1e-8, max_iter=1000):
    n = len(b)
    x = np.zeros(n, dtype=float)
    # Calculando el residuo inicial
    r = residuo(A, x, b)
    if norma_vec(r, 'inf') < tol:
        return x, 0
    # Comenzando las iteraciones
    for k in range(max_iter):
        x_anterior = x.copy()
        # Calculamos A*r
        Ar = matriz_por_vector(A, r)
        # Calculamos alpha
        numerador = producto_escalar(r, r)
        denominador = producto_escalar(r, Ar)
        if denominador <= 0:
            raise ValueError("Denominador no positivo")
        alpha = numerador/denominador
        # Actualizamos x y r
        for i in range(n):
            x[i] = x[i] - alpha*r[i]
            r[i] = r[i] - alpha*Ar[i]
        # Calculamos delta
        delta = calcular_delta(x, x_anterior)
        # Comprobamos la convergencia
        if delta < tol and norma_vec(r, 'inf') < tol:
            return x, k + 1, delta

    raise ValueError("Maximo descenso no alcanzo la convergencia")

# Metodo de gradiente conjugado
def gradiente_conjugado(A, b, tol=1e-8, max_iter=1000):
    n = len(b)
    x = np.zeros(n, dtype=float)
    # Calculando residuo inicial
    r = residuo(A, x, b)
    # Calculando la direccion inicial p = -r
    p = np.zeros(n, dtype=float)
    for i in range(n):
        p[i] = -r[i]
    if norma_vec(r, 'inf') < tol:
        return x, 0
    # Calculamos r^T*r
    rr = producto_escalar(r, r)
    # Comenzando las iteraciones
    for k in range(max_iter):
        x_anterior = x.copy()
        # Calculamos A*p
        Ap = matriz_por_vector(A, p)
        # Calculamos alpha
        denominador = producto_escalar(p, Ap)
        if denominador <= 0:
            raise ValueError("Denominador no positivo")
        alpha = rr/denominador
        # Actualizamos x y r
        for i in range(n):
            x[i] = x[i] + alpha*p[i]
            r[i] = r[i] + alpha*Ap[i]
        # Calculamos delta
        delta = calcular_delta(x, x_anterior)
        # Comprobamos la convergencia
        if norma_vec(r, 'inf') < tol:
            return x, k + 1, delta
        # Calculamos el nuevo r^T*r
        rr_nuevo = producto_escalar(r, r)
        # Calculamos beta
        beta = rr_nuevo/rr
        # Actualizamos la direccion p
        for i in range(n):
            p[i] = -r[i] + beta*p[i]
        # Guardamos el nuevo valor
        rr = rr_nuevo
    raise ValueError("Gradiente conjugado no alcanzo la convergencia")

#Interpolaciones

#Codigo para saber las soluciones de un sistema
def es_diagonal_dominante(A):
    n = len(A)
    dominante = True
    for i in range(n):
        suma = 0.0
        for j in range(n):
            if i != j:
                suma = suma + abs(A[i][j])
        if abs(A[i][i]) <= suma:
            dominante = False
    return dominante

def solucionador_automatico(A, b):
    condicion = numero_condicion(A)
    
    if condicion > 10000:
        return gauss_pivoteo(A, b)
        
    simetrica = es_simetrica(A)
    
    if simetrica:
        es_positiva = True
        try:
            cholesky(A)
        except:
            es_positiva = False
            
        if es_positiva:
            return resolver_cholesky(A, b)
            
    dominante = es_diagonal_dominante(A)
    
    if dominante:
        return gauss_seidel(A, b)
        
    return resolver_lu_simple(A, b)

#Polinomios de lagrange
class InterpolacionMonomios:
    def __init__(self, x_datos, y_datos):
        self.x = x_datos
        self.y = y_datos
        self.n = len(x_datos)

        #Construyendo la matriz de Vandermonde
        self.A = [[0.0]* self.n for _ in range (self.n)]
        for i in range(self.n):
            for j in range(self.n):
                self.A[i][j] = (self.x[i]**j)

        #Resolviendo el sistema A*lambda = y
        self.lambdas = solucionador_automatico(self.A, self.y)
        
    def evaluar(self, t):
        resultado = 0.0
        for j in range(self.n):
            resultado = resultado + self.lambdas[j] * (t ** j)
        return resultado
    
    def graficar(self):
        x_min = min(self.x)
        x_max = max(self.x)
        margen = (x_max - x_min) * 0.1
        t_vector = np.linspace(x_min - margen, x_max + margen, 100)
        y_vector = np.zeros(100)
        for i in range(100):
            y_vector[i] = self.evaluar(t_vector[i])
            
        plt.figure(figsize=(8, 5))
        plt.plot(t_vector, y_vector, 'b-', label="Monomios")
        plt.plot(self.x, self.y, 'ro', markersize=8)
        plt.grid(True)
        plt.legend()
        plt.show()
        

class InterpolacionLagrange:
    def __init__(self, x_datos, y_datos):
        self.x = x_datos
        self.y = y_datos
        self.n = len(x_datos)
        self.w = []
        
        log_pesos = []
        signos = []
        for j in range(self.n):
            suma = 0.0
            signo = 1.0
            for k in range(self.n):
                if j != k:
                    dif = self.x[j] - self.x[k]
                    if dif < 0.0:
                        signo = signo * -1.0
                    suma = suma + np.log(abs(dif))
            log_pesos.append(-suma)
            signos.append(signo)
            
        max_log = max(log_pesos)
        for j in range(self.n):
            peso_real = signos[j] * np.exp(log_pesos[j] - max_log)
            self.w.append(peso_real)
        
    # def evaluar(self, t):
    #     resultado = 0.0
    #     for i in range(self.n):
    #         l_i = 1.0
    #         # Este bucle es para construir la productoria
    #         for j in range(self.n):
    #             if i != j:
    #                 l_i = l_i * (t - self.x[j])/(self.x[i] - self.x[j])
    #         resultado += self.y[i] * l_i
    #     return resultado

    def evaluar(self, t):
        for i in range(self.n):
            if abs(t - self.x[i]) < 1e-12:
                return self.y[i]
        
        num = 0.0
        den = 0.0
        for j in range(self.n):
            termino = self.w[j] / (t - self.x[j])
            num = num + termino * self.y[j]
            den = den + termino
            
        return num / den
    
    def graficar(self):
        x_min = min(self.x)
        x_max = max(self.x)
        margen = (x_max - x_min) * 0.1
        t_vector = np.linspace(x_min - margen, x_max + margen, 100)
        y_vector = np.zeros(100)
        for i in range(100):
            y_vector[i] = self.evaluar(t_vector[i])
            
        plt.figure(figsize=(8, 5))
        plt.plot(t_vector, y_vector, color='orange', linestyle='-', label="Lagrange")
        plt.plot(self.x, self.y, 'ro', markersize=8)
        plt.grid(True)
        plt.legend()
        plt.show()
    
class InterpolacionNewton:
    def __init__(self, x_datos, y_datos):
        self.x = x_datos
        self.y = y_datos
        self.n = len(x_datos)
        self.A = [[0.0]*self.n for _ in range(self.n)]
        
        for i in range(self.n):
            for j in range(self.n):
                if j == 0:
                    self.A[i][j] = 1.0
                elif j <= i:
                    producto = 1.0
                    for k in range(j):
                        producto = producto * (self.x[i] - self.x[k])
                    self.A[i][j] = producto
        self.lambdas = sustitucion_forward(self.A, self.y)
        
    def evaluar(self, t):
        resultado = 0.0
        for j in range(self.n):
            pi_j = 1.0
            for k in range(j):
                pi_j = pi_j * (t - self.x[k])
            resultado = resultado + self.lambdas[j] * pi_j
        return resultado
    
    def graficar(self):
        x_min = min(self.x)
        x_max = max(self.x)
        margen = (x_max - x_min) * 0.1
        t_vector = np.linspace(x_min - margen, x_max + margen, 100)
        y_vector = np.zeros(100)
        for i in range(100):
            y_vector[i]= self.evaluar(t_vector[i])
        
        plt.figure(figsize=(8, 5))
        plt.plot(t_vector, y_vector, 'g-', label="Newton")
        plt.plot(self.x, self.y, 'ro', markersize=8)
        plt.grid(True)
        plt.legend()
        plt.show()
    
def graficar_comparacion(x_datos, y_datos, ver_mono=True, ver_lagr=True, ver_newt=True):
    x_min = min(x_datos)
    x_max = max(x_datos)
    margen = (x_max - x_min) * 0.1
    t_vector = np.linspace(x_min - margen, x_max + margen, 100)
    
    plt.figure(figsize=(10, 6))
    
    if ver_mono:
        metodo_mono = InterpolacionMonomios(x_datos, y_datos)
        y_mono = np.zeros(100)
        for i in range(100):
            y_mono[i] = metodo_mono.evaluar(t_vector[i])
        plt.plot(t_vector, y_mono, color='blue', linestyle='-', linewidth=4, label='Monomios')
        
    if ver_lagr:
        metodo_lagr = InterpolacionLagrange(x_datos, y_datos)
        y_lagr = np.zeros(100)
        for i in range(100):
            y_lagr[i] = metodo_lagr.evaluar(t_vector[i])
        plt.plot(t_vector, y_lagr, color='orange', linestyle='--', linewidth=3, label='Lagrange')
        
    if ver_newt:
        metodo_newt = InterpolacionNewton(x_datos, y_datos)
        y_newt = np.zeros(100)
        for i in range(100):
            y_newt[i] = metodo_newt.evaluar(t_vector[i])
        plt.plot(t_vector, y_newt, color='green', linestyle=':', linewidth=2, label='Newton')
        
    plt.plot(x_datos, y_datos, 'ro', markersize=8, label='Datos Experimentales')
    plt.grid(True)
    plt.legend()
    plt.show()

def puntosChebyshev(a, b, n):
    puntos = []
    for j in range(n+1):
        angulo = (j * np.pi)/n
        x_j = a + ((b-a)/ 2.0) * (1.0 + np.cos(angulo))
        puntos.append(x_j)
    return puntos

class InterpolacionSplineCubica:
    def __init__(self, x_datos, y_datos):
        self.x = x_datos
        self.y = y_datos
        self.n = len(x_datos) - 1
        
        #Vector a: La curva pasa exactamente por los puntos experimentales Y
        self.a = []
        for i in range(self.n + 1):
            self.a.append(self.y[i])
            
        #Vector h: El ancho físico de cada tramo (distancia entre puntos X)
        self.h = []
        for i in range(self.n):
            self.h.append(self.x[i+1] - self.x[i])
            
        #Construcción del sistema matricial
        # Vector alfa: Vector de términos independientes del sistema de derivadas
        self.alfa = [0.0] * (self.n + 1)
        for i in range(1, self.n):
            termino1 = (3.0 / self.h[i]) * (self.a[i+1] - self.a[i])
            termino2 = (3.0 / self.h[i-1]) * (self.a[i] - self.a[i-1])
            self.alfa[i] = termino1 - termino2
            
        #Resolviendo la matriz (Algoritmo de Thomas)
        # Parte 3.1: Eliminación hacia adelante (Vectores temporales l, mu, z)
        self.l = [1.0] * (self.n + 1)
        self.mu = [0.0] * (self.n + 1)
        self.z = [0.0] * (self.n + 1)
        
        for i in range(1, self.n):
            self.l[i] = 2.0 * (self.x[i+1] - self.x[i-1]) - self.h[i-1] * self.mu[i-1]
            self.mu[i] = self.h[i] / self.l[i]
            self.z[i] = (self.alfa[i] - self.h[i-1] * self.z[i-1]) / self.l[i]
            
        # Parte 3.2: Sustitución hacia atrás (Despejando coeficientes finales c, b, d)
        self.c = [0.0] * (self.n + 1)
        self.b = [0.0] * self.n
        self.d = [0.0] * self.n
        
        j = self.n - 1
        while j >= 0:
            self.c[j] = self.z[j] - self.mu[j] * self.c[j+1]
            self.b[j] = (self.a[j+1] - self.a[j]) / self.h[j] - self.h[j] * (self.c[j+1] + 2.0 * self.c[j]) / 3.0
            self.d[j] = (self.c[j+1] - self.c[j]) / (3.0 * self.h[j])
            j = j - 1

    def evaluar(self, t):
        #La lógica de Evaluación
        indice = 0
        encontrado = False
        
        #Filtro lógico para encontrar el tramo correcto sin instrucción de ruptura
        for i in range(self.n):
            if not encontrado:
                if t >= self.x[i] and t <= self.x[i+1]:
                    indice = i
                    encontrado = True
                    
        #si el punto está fuera, se asigna al tramo más cercano
        if not encontrado:
            if t < self.x[0]:
                indice = 0
            else:
                indice = self.n - 1
                
        # Evaluación en el polinomio cúbico del tramo hallado
        dx = t - self.x[indice]
        resultado = self.a[indice] + self.b[indice] * dx + self.c[indice] * (dx ** 2) + self.d[indice] * (dx ** 3)
        return resultado

    def graficar(self):
        x_min = min(self.x)
        x_max = max(self.x)
        margen = (x_max - x_min) * 0.1
        
        t_vector = []
        y_vector = []
        
        pasos = 100
        paso_t = (x_max + margen - (x_min - margen)) / pasos
        
        t_actual = x_min - margen
        for i in range(pasos + 1):
            t_vector.append(t_actual)
            y_vector.append(self.evaluar(t_actual))
            t_actual = t_actual + paso_t
            
        plt.figure(figsize=(8, 5))
        plt.plot(t_vector, y_vector, 'm-', label="Spline Cúbica")
        plt.plot(self.x, self.y, 'ro', markersize=8, label="Nodos")
        plt.title("Interpolación por Splines Cúbicas")
        plt.grid(True)
        plt.legend()
        plt.show()

#Ajuste de Curvas

class RegresionLineal:
    def __init__(self, x_datos, y_datos):
        self.x = x_datos
        self.y = y_datos
        self.n = len(x_datos)

        self.a0 = 0.0
        self.a1 = 0.0
        self.r2 = 0.0
        self.syx = 0.0

        self._calcularAjuste()

    def _calcularAjuste(self):
        suma_x = 0.0
        suma_y = 0.0
        suma_xy = 0.0
        suma_x2 = 0.0

        for i in range(self.n):
            suma_x = suma_x + self.x[i]
            suma_y = suma_y + self.y[i]
            suma_xy = suma_xy + (self.x[i] * self.y[i])
            suma_x2 = suma_x2 + (self.x[i] * self.x[i])

        promedio_x = suma_x / self.n
        promedio_y = suma_y / self.n

        #Aplicando las formulas para hallar los coeficientes
        numerador_a1 = (self.n * suma_xy) - (suma_x * suma_y)
        denominador_a1 = (self.n * suma_x2) - (suma_x * suma_x)
        self.a1 = numerador_a1 / denominador_a1
        self.a0 = promedio_y - (self.a1 * promedio_x)

        #Calculando los errores
        st = 0.0
        sr = 0.0
        for i in range(self.n):
            st = st + (self.y[i] - promedio_y)**2
            modelo_y = self.a0 + self.a1 * self.x[i]
            sr = sr + (self.y[i] - modelo_y)**2

        self.syx = np.sqrt(sr /(self.n - 2))
        self.r2 = (st - sr) / st

    def evaluar(self, x_val):
        return self.a0 + self.a1 * x_val

class RegresionPolinomial:
    def __init__(self, x_datos, y_datos, grado):
        self.x = x_datos
        self.y = y_datos
        self.n = len(x_datos)
        self.m = grado
        self.coeficientes = []
        self.syx = 0.0
        self.r2 = 0.0
        self._calcularAjuste()

    def _calcularAjuste(self):
        filas = self.m + 1
        matriz = []
        for i in range(filas):
            fila_actual = []
            for j in range(filas):
                fila_actual.append(0.0)
            matriz.append(fila_actual)

        vector_b = []
        for i in range(filas):
            vector_b.append(0.0)

        for i in range(filas):
            for j in range(i + 1):
                k = i + j
                suma = 0.0
                for l in range(self.n):
                    suma = suma + (self.x[l] ** k)
                matriz[i][j] = suma
                matriz[j][i] = suma

            suma_y = 0.0
            for l in range(self.n):
                suma_y = suma_y + self.y[l] * (self.x[l] ** i)
            vector_b[i] = suma_y

        self.coeficientes = solucionador_automatico(matriz, vector_b)

        st = 0.0
        sr = 0.0
        suma_y_total = 0.0
        for i in range(self.n):
            suma_y_total = suma_y_total + self.y[i]
        promedio_y = suma_y_total / self.n

        for i in range(self.n):
            st = st + (self.y[i] - promedio_y)**2
            estimado = 0.0
            for j in range(filas):
                estimado = estimado + self.coeficientes[j] * (self.x[i]**j)
            sr = sr + (self.y[i] - estimado)**2

        self.syx = np.sqrt(sr / (self.n - (self.m + 1)))
        self.r2 = (st - sr) / st

    def evaluar(self, x_val):
        resultado = 0.0
        for j in range(self.m + 1):
            resultado = resultado + self.coeficientes[j] * (x_val ** j)
        return resultado

class RegresionNoLineal:
    def __init__(self, x_datos, y_datos, paramIni, funcion, derivadas):
        self.x = x_datos
        self.y = y_datos
        self.n = len(x_datos)
        self.parametros = paramIni
        self.num_parametros = len(paramIni)
        self.modelo = funcion
        self.derivadas = derivadas
        self.tolerancia = 1e-6
        self._optimizar()

    def _optimizar(self):
        continuar = True
        while continuar:
            z = []
            d = []

            for i in range(self.n):
                fila_z = self.derivadas(self.x[i], self.parametros)
                z.append(fila_z)

                valor_modelo = self.modelo(self.x[i], self.parametros)
                residuo = self.y[i] - valor_modelo
                d.append(residuo)

            z_transpuesta = self._transponer(z)

            zT_z = self._multiplicar_matrices(z_transpuesta, z)
            zT_d = self._multiplicar_matriz_vector(z_transpuesta, d)

            delta_a = solucionador_automatico(zT_z, zT_d)

            max_error = 0.0
            for j in range(self.num_parametros):
                if self.parametros[j] != 0:
                    error_actual = abs(delta_a[j] / self.parametros[j])
                    if error_actual > max_error:
                        max_error = error_actual
                self.parametros[j] = self.parametros[j] + delta_a[j]

            if max_error < self.tolerancia:
                continuar = False

    def _transponer(self, matriz):
        filas = len(matriz)
        columnas = len(matriz[0])
        resultado = []
        for j in range(columnas):
            nueva_fila = []
            for i in range(filas):
                nueva_fila.append(matriz[i][j])
            resultado.append(nueva_fila)
        return resultado

    def _multiplicar_matrices(self, m1, m2):
        f1 = len(m1)
        c1 = len(m1[0])
        c2 = len(m2[0])
        resultado = []
        for i in range(f1):
            fila = []
            for j in range(c2):
                suma = 0.0
                for k in range(c1):
                    suma = suma + m1[i][k] * m2[k][j]
                fila.append(suma)
            resultado.append(fila)
        return resultado

    def _multiplicar_matriz_vector(self, m, v):
        filas = len(m)
        columnas = len(m[0])
        resultado = []
        for i in range(filas):
            suma = 0.0
            for j in range(columnas):
                suma = suma + m[i][j] * v[j]
            resultado.append(suma)

        return resultado
    
#Integracion numerica
class IntegracionTrapecio:
    def __init__(self, f=None, a=None, b=None, n=1, x_datos=None, y_datos=None):
        self.f = f
        self.a = a
        self.b = b
        self.n = n
        self.x = x_datos
        self.y = y_datos
        self.resultado = 0.0
        
        #Verificando los tipos de datos entregados y resolviendo segun esa informacion
        if self.f is not None:
            self.resultado = self.calcular_funcion()
        elif self.x is not None and self.y is not None:
            self.resultado = self.calcular_datos()

    def calcular_funcion(self):
        h = (self.b - self.a) / self.n
        suma = self.f(self.a) + self.f(self.b)
        
        for i in range(1, self.n):
            x_i = self.a + i * h
            suma = suma + 2.0 * self.f(x_i)
            
        return (h / 2.0) * suma

    def calcular_datos(self):
        n_tramos = len(self.x) - 1
        suma = 0.0
        
        for i in range(1, n_tramos + 1):
            base = self.x[i] - self.x[i - 1]
            altura_promedio = (self.y[i - 1] + self.y[i]) / 2.0
            suma = suma + base * altura_promedio
            
        return suma
    
class IntegracionSimpson13:
    def __init__(self, f, a, b, n=2):
        self.f = f
        self.a = a
        self.b = b
        self.n = n
        self.resultado = 0.0
        
        if self.n % 2 == 0:
            self.resultado = self.calcular()
        else:
            print("Error: Para Simpson 1/3, el número de segmentos n debe ser par.")

    def calcular(self):
        h = (self.b - self.a) / self.n
        suma = self.f(self.a) + self.f(self.b)
        
        for i in range(1, self.n):
            x_i = self.a + i * h
            if i % 2 != 0:
                suma = suma + 4.0 * self.f(x_i)
            else:
                suma = suma + 2.0 * self.f(x_i)
                
        return (h / 3.0) * suma
    
class IntegracionSimpson38:
    def __init__(self, f, a, b, n=3):
        self.f = f
        self.a = a
        self.b = b
        self.n = n
        self.resultado = 0.0
        
        if self.n % 3 == 0:
            self.resultado = self.calcular()
        else:
            print("Error: Para Simpson 3/8, el número de segmentos n debe ser múltiplo de 3.")

    def calcular(self):
        h = (self.b - self.a) / self.n
        suma = self.f(self.a) + self.f(self.b)
        
        for i in range(1, self.n):
            x_i = self.a + i * h
            if i % 3 == 0:
                suma = suma + 2.0 * self.f(x_i)
            else:
                suma = suma + 3.0 * self.f(x_i)
                
        return (3.0 * h / 8.0) * suma
    
class ExtrapolacionRichardson:
    def __init__(self, f, a, b, n1, n2):
        self.f = f
        self.a = a
        self.b = b
        self.n1 = n1
        self.n2 = n2
        
        self.h1 = (b - a) / n1
        self.h2 = (b - a) / n2
        
        self.I1 = IntegracionTrapecio(f=f, a=a, b=b, n=n1).resultado
        self.I2 = IntegracionTrapecio(f=f, a=a, b=b, n=n2).resultado
        
        self.resultado = self.calcular()

    def calcular(self):
        relacion = (self.h1 / self.h2) ** 2
        return self.I2 + (1.0 / (relacion - 1.0)) * (self.I2 - self.I1)
      

class IntegracionRomberg:
    def __init__(self, f, a, b, tolerancia=0.5, max_iter=10):
        self.f = f
        self.a = a
        self.b = b
        self.tolerancia = tolerancia
        self.max_iter = max_iter
        self.tabla = []
        self.error = 100.0
        self.resultado = 0.0
        
        self.calcular()

    def calcular(self):
        i = 0
        continuar = True
        
        while continuar and i < self.max_iter:
            n = 2 ** i
            fila = [0.0] * (i + 1)
            
            # Nivel 0: Regla del trapecio compuesto con n = 2^i segmentos
            fila[0] = IntegracionTrapecio(f=self.f, a=self.a, b=self.b, n=n).resultado
            
            # Niveles 1 en adelante: Extrapolación de Richardson
            for k in range(1, i + 1):
                factor = 4 ** k
                I_mas_exacta = fila[k - 1]
                I_menos_exacta = self.tabla[i - 1][k - 1]
                fila[k] = (factor * I_mas_exacta - I_menos_exacta) / (factor - 1.0)
                
            self.tabla.append(fila)
            self.resultado = fila[i]
            
            # Cálculo del error relativo porcentual aproximado (desde la fila 1)
            if i > 0:
                anterior = self.tabla[i - 1][i - 1]
                self.error = abs((self.resultado - anterior) / self.resultado) * 100.0
                if self.error < self.tolerancia:
                    continuar = False
                    
            i = i + 1

    def mostrar_tabla(self):
        print("Tabla de Romberg:")
        for i in range(len(self.tabla)):
            fila_texto = f"n={2**i:<3} | "
            for valor in self.tabla[i]:
                fila_texto = fila_texto + f"{valor:10.6f}  "
            print(fila_texto)
            
#Integracion numerica por cuadratura de gauss

class CuadraturaGaussLegendre:
    def __init__(self, f, a, b, num_nodos):
        self.f = f
        self.a = a
        self.b = b
        self.num_nodos = num_nodos
        
        self.nodos = []
        self.pesos = []
        self.resultado = 0.0
        
        self.calcular_nodos_y_pesos()
        self.resultado = self.integrar()

    def evaluar_legendre(self, n, x):
        if n == 0:
            return 1.0, 0.0
        if n == 1:
            return x, 1.0
            
        p_ant = 1.0
        p_act = x
        
        for k in range(1, n):
            p_sig = ((2 * k + 1) * x * p_act - k * p_ant) / (k + 1)
            p_ant = p_act
            p_act = p_sig
            
        derivada = n * (p_ant - x * p_act) / (1.0 - x * x)
        return p_act, derivada

    def calcular_nodos_y_pesos(self):
        # Funciones puente para pasarle a tu newtonRaphson
        def P(x):
            val, _ = self.evaluar_legendre(self.num_nodos, x)
            return val
            
        def dP(x):
            _, der = self.evaluar_legendre(self.num_nodos, x)
            return der
        
        # Aislamiento de raíces en (-1, 1)
        pasos = 200 * self.num_nodos
        x_min = -0.99999
        x_max = 0.99999
        dx = (x_max - x_min) / pasos
        
        for i in range(pasos):
            x_izq = x_min + i * dx
            x_der = x_izq + dx
            
            p_izq = P(x_izq)
            p_der = P(x_der)
            
            if p_izq == 0.0:
                self.nodos.append(x_izq)
            elif p_izq * p_der < 0.0:
                x0 = (x_izq + x_der) / 2.0
                raiz, _, _ = newtonRaphson(P, dP, x0, tolerancia=1e-12)
                self.nodos.append(raiz)
                
        # Cálculo de pesos con la fórmula cerrada
        for x_j in self.nodos:
            dp = dP(x_j)
            w_j = 2.0 / ((1.0 - x_j * x_j) * (dp * dp))
            self.pesos.append(w_j)

    def integrar(self):
        mitad_ancho = (self.b - self.a) / 2.0
        centro = (self.a + self.b) / 2.0
        suma = 0.0
        
        for j in range(len(self.nodos)):
            x_real = mitad_ancho * self.nodos[j] + centro
            suma = suma + self.pesos[j] * self.f(x_real)
            
        return mitad_ancho * suma

class CuadraturaGaussRadauLegendre:
    def __init__(self, f, a, b, num_nodos):
        self.f = f
        self.a = a
        self.b = b
        self.num_nodos = num_nodos
        self.N = num_nodos - 1
        
        self.nodos = []
        self.pesos = []
        self.resultado = 0.0
        
        self.calcular_nodos_y_pesos()
        self.resultado = self.integrar()

    def evaluar_legendre(self, n, x):
        if n == 0:
            return 1.0, 0.0
        if n == 1:
            return x, 1.0
            
        p_ant = 1.0
        p_act = x
        
        for k in range(1, n):
            p_sig = ((2 * k + 1) * x * p_act - k * p_ant) / (k + 1)
            p_ant = p_act
            p_act = p_sig
            
        # Si x = -1, evitamos dividir entre (1 - x^2) = 0
        if abs(1.0 - x * x) < 1e-14:
            derivada = 0.0
        else:
            derivada = n * (p_ant - x * p_act) / (1.0 - x * x)
            
        return p_act, derivada

    def calcular_nodos_y_pesos(self):
        # 1. El primer nodo siempre es el extremo izquierdo
        self.nodos.append(-1.0)
        
        # 2. Funciones puente para g(x) = L_N(x) + L_{N+1}(x) y su derivada
        def g(x):
            p_n, _ = self.evaluar_legendre(self.N, x)
            p_n1, _ = self.evaluar_legendre(self.N + 1, x)
            return p_n + p_n1
            
        def dg(x):
            _, dp_n = self.evaluar_legendre(self.N, x)
            _, dp_n1 = self.evaluar_legendre(self.N + 1, x)
            return dp_n + dp_n1

        # Aislamiento de las N raíces interiores en (-1, 1)
        pasos = 200 * self.num_nodos
        x_min = -0.99999
        x_max = 0.99999
        dx = (x_max - x_min) / pasos
        
        for i in range(pasos):
            x_izq = x_min + i * dx
            x_der = x_izq + dx
            
            g_izq = g(x_izq)
            g_der = g(x_der)
            
            if g_izq == 0.0:
                self.nodos.append(x_izq)
            elif g_izq * g_der < 0.0:
                x0 = (x_izq + x_der) / 2.0
                raiz, _, _ = newtonRaphson(g, dg, x0, tolerancia=1e-12)
                self.nodos.append(raiz)
                
        # 3. Cálculo de pesos de GRL
        for x_j in self.nodos:
            p_n, _ = self.evaluar_legendre(self.N, x_j)
            w_j = (1.0 / (self.num_nodos ** 2)) * ((1.0 - x_j) / (p_n * p_n))
            self.pesos.append(w_j)

    def integrar(self):
        mitad_ancho = (self.b - self.a) / 2.0
        centro = (self.a + self.b) / 2.0
        suma = 0.0
        
        for j in range(len(self.nodos)):
            x_real = mitad_ancho * self.nodos[j] + centro
            suma = suma + self.pesos[j] * self.f(x_real)
            
        return mitad_ancho * suma

class CuadraturaGaussLobattoLegendre:
    def __init__(self, f, a, b, num_nodos):
        self.f = f
        self.a = a
        self.b = b
        self.num_nodos = num_nodos
        self.N = num_nodos - 1
        
        self.nodos = []
        self.pesos = []
        self.resultado = 0.0
        
        if self.num_nodos < 2:
            print("Error: GLL requiere al menos 2 nodos (los dos extremos).")
        else:
            self.calcular_nodos_y_pesos()
            self.resultado = self.integrar()

    def evaluar_legendre(self, n, x):
        if n == 0:
            return 1.0, 0.0, 0.0
        if n == 1:
            return x, 1.0, 0.0
            
        p_ant = 1.0
        p_act = x
        
        for k in range(1, n):
            p_sig = ((2 * k + 1) * x * p_act - k * p_ant) / (k + 1)
            p_ant = p_act
            p_act = p_sig
            
        # Evitamos división por cero en los extremos x = -1 y x = 1
        if abs(1.0 - x * x) < 1e-14:
            dp = 0.0
            d2p = 0.0
        else:
            dp = n * (p_ant - x * p_act) / (1.0 - x * x)
            d2p = (2.0 * x * dp - n * (n + 1) * p_act) / (1.0 - x * x)
            
        return p_act, dp, d2p

    def calcular_nodos_y_pesos(self):
        # 1. Extremo izquierdo fijo
        self.nodos.append(-1.0)
        
        # 2. Si hay más de 2 nodos, buscamos las N-1 raíces interiores de L'_N(x)
        if self.num_nodos > 2:
            def dL(x):
                _, dp, _ = self.evaluar_legendre(self.N, x)
                return dp
                
            def d2L(x):
                _, _, d2p = self.evaluar_legendre(self.N, x)
                return d2p

            pasos = 200 * self.num_nodos
            x_min = -0.99999
            x_max = 0.99999
            dx = (x_max - x_min) / pasos
            
            for i in range(pasos):
                x_izq = x_min + i * dx
                x_der = x_izq + dx
                
                val_izq = dL(x_izq)
                val_der = dL(x_der)
                
                if val_izq == 0.0:
                    self.nodos.append(x_izq)
                elif val_izq * val_der < 0.0:
                    x0 = (x_izq + x_der) / 2.0
                    raiz, _, _ = newtonRaphson(dL, d2L, x0, tolerancia=1e-12)
                    self.nodos.append(raiz)
                    
        # Extremo derecho fijo
        self.nodos.append(1.0)
        
        # 3. Cálculo de pesos de GLL
        for x_j in self.nodos:
            p_n, _, _ = self.evaluar_legendre(self.N, x_j)
            w_j = 2.0 / (self.N * (self.N + 1) * (p_n * p_n))
            self.pesos.append(w_j)

    def integrar(self):
        mitad_ancho = (self.b - self.a) / 2.0
        centro = (self.a + self.b) / 2.0
        suma = 0.0
        
        for j in range(len(self.nodos)):
            x_real = mitad_ancho * self.nodos[j] + centro
            suma = suma + self.pesos[j] * self.f(x_real)
            
        return mitad_ancho * suma

class CuadraturaGaussLaguerre:
    def __init__(self, g, num_nodos):
        self.g = g
        self.num_nodos = num_nodos
        self.N = num_nodos - 1
        
        self.nodos = []
        self.pesos = []
        self.resultado = 0.0
        
        self.calcular_nodos_y_pesos()
        self.resultado = self.integrar()

    def evaluar_laguerre(self, n, x):
        if n == 0:
            return 1.0, 0.0
        if n == 1:
            return 1.0 - x, -1.0
            
        l_ant = 1.0
        l_act = 1.0 - x
        
        for k in range(1, n):
            l_sig = ((2 * k + 1 - x) * l_act - k * l_ant) / (k + 1)
            l_ant = l_act
            l_act = l_sig
            
        derivada = (n / x) * (l_act - l_ant)
        return l_act, derivada

    def calcular_nodos_y_pesos(self):
        def L(x):
            val, _ = self.evaluar_laguerre(self.num_nodos, x)
            return val
            
        def dL(x):
            _, der = self.evaluar_laguerre(self.num_nodos, x)
            return der

        # Aislamiento de raíces en (0, 4N + 6)
        x_min = 1e-6
        x_max = 4.0 * self.N + 6.0
        pasos = 250 * self.num_nodos
        dx = (x_max - x_min) / pasos
        
        for i in range(pasos):
            x_izq = x_min + i * dx
            x_der = x_izq + dx
            
            l_izq = L(x_izq)
            l_der = L(x_der)
            
            if l_izq == 0.0:
                self.nodos.append(x_izq)
            elif l_izq * l_der < 0.0:
                x0 = (x_izq + x_der) / 2.0
                raiz, _, _ = newtonRaphson(L, dL, x0, tolerancia=1e-12)
                self.nodos.append(raiz)
                
        # Cálculo de pesos de Gauss-Laguerre
        for x_j in self.nodos:
            dl = dL(x_j)
            w_j = 1.0 / (x_j * dl * dl)
            self.pesos.append(w_j)

    def integrar(self):
        suma = 0.0
        for j in range(len(self.nodos)):
            suma = suma + self.pesos[j] * self.g(self.nodos[j])
        return suma
    
#Diferenciacion numerica

class DiferenciacionFuncion:
    def __init__(self, f, h):
        self.f = f
        self.h = h

    def forward(self, x, orden_derivada=1, error="O(h2)", h=None):
        if h is None:
            h = self.h
        f = self.f

        if orden_derivada == 1:
            if error == "O(h)":
                return (f(x + h) - f(x)) / h
            elif error == "O(h2)":
                return (-f(x + 2.0 * h) + 4.0 * f(x + h) - 3.0 * f(x)) / (2.0 * h)

        elif orden_derivada == 2:
            if error == "O(h)":
                return (f(x + 2.0 * h) - 2.0 * f(x + h) + f(x)) / (h * h)
            elif error == "O(h2)":
                return (-f(x + 3.0 * h) + 4.0 * f(x + 2.0 * h) - 5.0 * f(x + h) + 2.0 * f(x)) / (h * h)

        print("Error: combinación de orden_derivada y error no soportada.")
        return None

    def backward(self, x, orden_derivada=1, error="O(h2)", h=None):
        if h is None:
            h = self.h
        f = self.f

        if orden_derivada == 1:
            if error == "O(h)":
                return (f(x) - f(x - h)) / h
            elif error == "O(h2)":
                return (3.0 * f(x) - 4.0 * f(x - h) + f(x - 2.0 * h)) / (2.0 * h)

        elif orden_derivada == 2:
            if error == "O(h)":
                return (f(x) - 2.0 * f(x - h) + f(x - 2.0 * h)) / (h * h)
            elif error == "O(h2)":
                return (2.0 * f(x) - 5.0 * f(x - h) + 4.0 * f(x - 2.0 * h) - f(x - 3.0 * h)) / (h * h)

        print("Error: combinación de orden_derivada y error no soportada.")
        return None

    def centrada(self, x, orden_derivada=1, error="O(h2)", h=None):
        if h is None:
            h = self.h
        f = self.f

        if orden_derivada == 1:
            if error == "O(h2)":
                return (f(x + h) - f(x - h)) / (2.0 * h)
            elif error == "O(h4)":
                return (-f(x + 2.0 * h) + 8.0 * f(x + h) - 8.0 * f(x - h) + f(x - 2.0 * h)) / (12.0 * h)

        elif orden_derivada == 2:
            if error == "O(h2)":
                return (f(x + h) - 2.0 * f(x) + f(x - h)) / (h * h)
            elif error == "O(h4)":
                return (-f(x + 2.0 * h) + 16.0 * f(x + h) - 30.0 * f(x) + 16.0 * f(x - h) - f(x - 2.0 * h)) / (12.0 * h * h)

        print("Error: combinación de orden_derivada y error no soportada.")
        return None

    def richardson(self, x, orden_derivada=1):
        # Combina centrada O(h^2) con paso h y con paso h/2 para obtener O(h^4)
        d_h = self.centrada(x, orden_derivada=orden_derivada, error="O(h2)", h=self.h)
        d_h2 = self.centrada(x, orden_derivada=orden_derivada, error="O(h2)", h=self.h / 2.0)
        return (4.0 / 3.0) * d_h2 - (1.0 / 3.0) * d_h
    
class DiferenciacionDatos:
    def __init__(self, x, y):
        self.x = x
        self.y = y
        self.n = len(y)
        self.h = x[1] - x[0]

    def primera_derivada(self, error="O(h2)"):
        if self.n < 3 and error == "O(h2)":
            print("Error: se necesitan al menos 3 datos para O(h2).")
            return None

        y = self.y
        h = self.h
        n = self.n
        dy = []

        for i in range(n):
            if i == 0:
                if error == "O(h)":
                    val = (y[1] - y[0]) / h
                else:
                    val = (-y[2] + 4.0 * y[1] - 3.0 * y[0]) / (2.0 * h)
            elif i == n - 1:
                if error == "O(h)":
                    val = (y[n - 1] - y[n - 2]) / h
                else:
                    val = (3.0 * y[n - 1] - 4.0 * y[n - 2] + y[n - 3]) / (2.0 * h)
            else:
                val = (y[i + 1] - y[i - 1]) / (2.0 * h)

            dy.append(val)

        return dy

    def segunda_derivada(self, error="O(h2)"):
        if self.n < 4 and error == "O(h2)":
            print("Error: se necesitan al menos 4 datos para O(h2).")
            return None

        y = self.y
        h = self.h
        n = self.n
        d2y = []

        for i in range(n):
            if i == 0:
                if error == "O(h)":
                    val = (y[2] - 2.0 * y[1] + y[0]) / (h * h)
                else:
                    val = (-y[3] + 4.0 * y[2] - 5.0 * y[1] + 2.0 * y[0]) / (h * h)
            elif i == n - 1:
                if error == "O(h)":
                    val = (y[n - 1] - 2.0 * y[n - 2] + y[n - 3]) / (h * h)
                else:
                    val = (2.0 * y[n - 1] - 5.0 * y[n - 2] + 4.0 * y[n - 3] - y[n - 4]) / (h * h)
            else:
                val = (y[i + 1] - 2.0 * y[i] + y[i - 1]) / (h * h)

            d2y.append(val)

        return d2y

#Metodos para la solucion de ecuaciones diferenciales ordinarias

class SolucionadorEDO:
    def __init__(self, f, x0, y0, xf, h):
        self.f = f
        self.x0 = x0
        self.y0 = y0
        self.xf = xf
        self.h = h
        self.num_pasos = int(round((xf - x0) / h))

    def paso_euler(self, x, y, h):
        pendiente_inicial = self.f(x, y)
        return y + pendiente_inicial * h

    def paso_heun(self, x, y, h):
        pendiente_inicial = self.f(x, y)
        y_predicho = y + pendiente_inicial * h
        pendiente_final = self.f(x + h, y_predicho)
        pendiente_promedio = 0.5 * (pendiente_inicial + pendiente_final)
        return y + pendiente_promedio * h

    def paso_heun_iter(self, x, y, h, tolerancia=0.01, max_iteraciones=20):
        pendiente_inicial = self.f(x, y)
        y_predicho = y + pendiente_inicial * h
        error_aprox = 100.0
        iteracion = 0

        while error_aprox > tolerancia and iteracion < max_iteraciones:
            y_anterior = y_predicho
            pendiente_final = self.f(x + h, y_predicho)
            pendiente_promedio = 0.5 * (pendiente_inicial + pendiente_final)
            y_predicho = y + pendiente_promedio * h
            iteracion = iteracion + 1

            if y_predicho != 0.0:
                error_aprox = abs((y_predicho - y_anterior) / y_predicho) * 100.0
            else:
                error_aprox = 0.0

        return y_predicho

    def paso_punto_medio(self, x, y, h):
        pendiente_inicial = self.f(x, y)
        y_medio = y + pendiente_inicial * (0.5 * h)
        pendiente_media = self.f(x + 0.5 * h, y_medio)
        return y + pendiente_media * h

    def paso_ralston(self, x, y, h):
        pendiente_inicial = self.f(x, y)
        y_tres_cuartos = y + pendiente_inicial * (0.75 * h)
        pendiente_tres_cuartos = self.f(x + 0.75 * h, y_tres_cuartos)
        pendiente_ponderada = (1.0 / 3.0) * pendiente_inicial + (2.0 / 3.0) * pendiente_tres_cuartos
        return y + pendiente_ponderada * h

    def paso_rk3(self, x, y, h):
        pendiente_1 = self.f(x, y)
        pendiente_2 = self.f(x + 0.5 * h, y + 0.5 * pendiente_1 * h)
        pendiente_3 = self.f(x + h, y - pendiente_1 * h + 2.0 * pendiente_2 * h)
        pendiente_ponderada = (1.0 / 6.0) * (pendiente_1 + 4.0 * pendiente_2 + pendiente_3)
        return y + pendiente_ponderada * h

    def paso_rk4(self, x, y, h):
        pendiente_1 = self.f(x, y)
        pendiente_2 = self.f(x + 0.5 * h, y + 0.5 * pendiente_1 * h)
        pendiente_3 = self.f(x + 0.5 * h, y + 0.5 * pendiente_2 * h)
        pendiente_4 = self.f(x + h, y + pendiente_3 * h)
        pendiente_ponderada = (1.0 / 6.0) * (pendiente_1 + 2.0 * pendiente_2 + 2.0 * pendiente_3 + pendiente_4)
        return y + pendiente_ponderada * h

    def paso_rk5(self, x, y, h):
        pendiente_1 = self.f(x, y)
        pendiente_2 = self.f(x + 0.25 * h, y + 0.25 * pendiente_1 * h)
        pendiente_3 = self.f(x + 0.25 * h, y + (1.0 / 8.0) * pendiente_1 * h + (1.0 / 8.0) * pendiente_2 * h)
        pendiente_4 = self.f(x + 0.5 * h, y - 0.5 * pendiente_2 * h + pendiente_3 * h)
        pendiente_5 = self.f(x + 0.75 * h, y + (3.0 / 16.0) * pendiente_1 * h + (9.0 / 16.0) * pendiente_4 * h)
        pendiente_6 = self.f(
            x + h,
            y - (3.0 / 7.0) * pendiente_1 * h
              + (2.0 / 7.0) * pendiente_2 * h
              + (12.0 / 7.0) * pendiente_3 * h
              - (12.0 / 7.0) * pendiente_4 * h
              + (8.0 / 7.0) * pendiente_5 * h
        )
        pendiente_ponderada = (1.0 / 90.0) * (
            7.0 * pendiente_1
            + 32.0 * pendiente_3
            + 12.0 * pendiente_4
            + 32.0 * pendiente_5
            + 7.0 * pendiente_6
        )
        return y + pendiente_ponderada * h

    def resolver(self, metodo="rk4", tolerancia=0.01, max_iteraciones=20):
        x = self.x0
        y = self.y0
        lista_x = [x]
        lista_y = [y]

        for _ in range(self.num_pasos):
            if metodo == "euler":
                y = self.paso_euler(x, y, self.h)
            elif metodo == "heun":
                y = self.paso_heun(x, y, self.h)
            elif metodo == "heun_iter":
                y = self.paso_heun_iter(x, y, self.h, tolerancia=tolerancia, max_iteraciones=max_iteraciones)
            elif metodo == "punto_medio":
                y = self.paso_punto_medio(x, y, self.h)
            elif metodo == "ralston":
                y = self.paso_ralston(x, y, self.h)
            elif metodo == "rk3":
                y = self.paso_rk3(x, y, self.h)
            elif metodo == "rk4":
                y = self.paso_rk4(x, y, self.h)
            elif metodo == "rk5":
                y = self.paso_rk5(x, y, self.h)
            else:
                print("Error: método no reconocido.")
                return None, None

            x = x + self.h
            lista_x.append(x)
            lista_y.append(y)

        return lista_x, lista_y

class SolucionadorSistemaEDO:
    def __init__(self, t_inicial, estado_inicial, t_final, paso_h):
        self.t_inicial = t_inicial
        self.estado_inicial = list(estado_inicial)
        self.t_final = t_final
        self.paso_h = paso_h
        self.num_pasos = int(round((t_final - t_inicial) / paso_h))
        self.dimension = len(estado_inicial)

    def resolver_euler_explicito(self, funcion_derivadas):
        t = self.t_inicial
        estado = list(self.estado_inicial)
        lista_t = [t]
        lista_estados = [list(estado)]

        for _ in range(self.num_pasos):
            derivadas = funcion_derivadas(t, estado)
            for j in range(self.dimension):
                estado[j] = estado[j] + derivadas[j] * self.paso_h

            t = t + self.paso_h
            lista_t.append(t)
            lista_estados.append(list(estado))

        return lista_t, lista_estados

    def resolver_euler_implicito_lineal(self, matriz_A, resolvedor_lineal=solucionador_automatico):
        matriz_M = []
        for i in range(self.dimension):
            fila = []
            for j in range(self.dimension):
                identidad = 1.0 if i == j else 0.0
                fila.append(identidad - self.paso_h * matriz_A[i][j])
            matriz_M.append(fila)

        t = self.t_inicial
        estado = list(self.estado_inicial)
        lista_t = [t]
        lista_estados = [list(estado)]

        for _ in range(self.num_pasos):
            estado = list(resolvedor_lineal(matriz_M, estado))
            t = t + self.paso_h
            lista_t.append(t)
            lista_estados.append(list(estado))

        return lista_t, lista_estados

#Metodos para soluciones de EDOS con condiciones de fronteras

class SolucionadorFronteraDF:
    """
    Resuelve ecuaciones de la forma:  u''(x) + factor_u * u(x) = funcion_fuente(x)
    en el intervalo [inicio_x, fin_x] mediante Diferencias Finitas.
    """

    def __init__(self, funcion_fuente, inicio_x, fin_x, cantidad_divisiones, factor_u=0.0):
        self.funcion_fuente = funcion_fuente            # f(x)
        self.inicio_x = inicio_x                        # Extremo izquierdo 'a'
        self.fin_x = fin_x                              # Extremo derecho 'b'
        self.cantidad_divisiones = cantidad_divisiones   # Número de tramos 'n'
        self.factor_u = factor_u                        # Coeficiente que acompaña a u(x)

        self.ancho_paso = (fin_x - inicio_x) / cantidad_divisiones  # Paso 'h'
        self.posiciones_x = [
            inicio_x + indice * self.ancho_paso
            for indice in range(cantidad_divisiones + 1)
        ]

    def resolver_dirichlet(self, valor_borde_izquierdo, valor_borde_derecho):
        """Resuelve cuando se conocen los valores en ambos extremos: u(a) y u(b)."""
        cantidad_incognitas = self.cantidad_divisiones - 1
        matriz_sistema = [[0.0] * cantidad_incognitas for _ in range(cantidad_incognitas)]
        vector_derecho = [0.0] * cantidad_incognitas

        coeficiente_centro = (-2.0 / (self.ancho_paso ** 2)) + self.factor_u
        coeficiente_vecino = 1.0 / (self.ancho_paso ** 2)

        for fila in range(cantidad_incognitas):
            indice_nodo = fila + 1
            posicion_actual = self.posiciones_x[indice_nodo]

            matriz_sistema[fila][fila] = coeficiente_centro
            vector_derecho[fila] = self.funcion_fuente(posicion_actual)

            if fila > 0:
                matriz_sistema[fila][fila - 1] = coeficiente_vecino
            if fila < cantidad_incognitas - 1:
                matriz_sistema[fila][fila + 1] = coeficiente_vecino

        # Pasamos al lado derecho los valores conocidos de los bordes izquierdo y derecho
        vector_derecho[0] = vector_derecho[0] - valor_borde_izquierdo * coeficiente_vecino
        vector_derecho[cantidad_incognitas - 1] = (
            vector_derecho[cantidad_incognitas - 1] - valor_borde_derecho * coeficiente_vecino
        )

        resultado = gauss_pivoteo(matriz_sistema, vector_derecho)
        valores_interiores = [float(valor) for valor in resultado]

        solucion_completa = [valor_borde_izquierdo] + valores_interiores + [valor_borde_derecho]
        return self.posiciones_x, solucion_completa

    def resolver_neumann_izquierda(self, derivada_borde_izquierdo, valor_borde_derecho, orden=2):
        """Resuelve cuando se conoce la derivada u'(a) a la izquierda y el valor u(b) a la derecha."""
        cantidad_incognitas = self.cantidad_divisiones
        matriz_sistema = [[0.0] * cantidad_incognitas for _ in range(cantidad_incognitas)]
        vector_derecho = [0.0] * cantidad_incognitas

        coeficiente_centro = (-2.0 / (self.ancho_paso ** 2)) + self.factor_u
        coeficiente_vecino = 1.0 / (self.ancho_paso ** 2)

        # Primera fila: condición de derivada en el borde izquierdo x_0
        if orden == 1:
            matriz_sistema[0][0] = -1.0 / (self.ancho_paso ** 2)
            matriz_sistema[0][1] = 1.0 / (self.ancho_paso ** 2)
            vector_derecho[0] = derivada_borde_izquierdo / self.ancho_paso
        else:
            # Orden 2 usando punto fantasma x_{-1}
            matriz_sistema[0][0] = (-1.0 / (self.ancho_paso ** 2)) + (0.5 * self.factor_u)
            matriz_sistema[0][1] = 1.0 / (self.ancho_paso ** 2)
            vector_derecho[0] = (0.5 * self.funcion_fuente(self.posiciones_x[0])) + (
                derivada_borde_izquierdo / self.ancho_paso
            )

        # Filas siguientes: nodos interiores x_1, x_2, ..., x_{n-1}
        for fila in range(1, cantidad_incognitas):
            posicion_actual = self.posiciones_x[fila]
            matriz_sistema[fila][fila - 1] = coeficiente_vecino
            matriz_sistema[fila][fila] = coeficiente_centro
            vector_derecho[fila] = self.funcion_fuente(posicion_actual)

            if fila < cantidad_incognitas - 1:
                matriz_sistema[fila][fila + 1] = coeficiente_vecino

        # Última fila: pasamos el valor conocido del borde derecho u(b)
        vector_derecho[cantidad_incognitas - 1] = (
            vector_derecho[cantidad_incognitas - 1] - valor_borde_derecho * coeficiente_vecino
        )

        resultado = gauss_pivoteo(matriz_sistema, vector_derecho)
        valores_calculados = [float(valor) for valor in resultado]

        solucion_completa = valores_calculados + [valor_borde_derecho]
        return self.posiciones_x, solucion_completa

class MetodoPotencias:
    """Calcula el autovalor dominante y su autovector asociado mediante el método de potencias."""

    def __init__(self, matriz):
        self.matriz = [list(fila) for fila in matriz]

    def calcular_dominante(self, vector_inicial, tolerancia=1e-12, max_iteraciones=200):
        norma_inicial = max(abs(float(valor)) for valor in vector_inicial)
        vector_actual = [float(valor) / norma_inicial for valor in vector_inicial]

        autovalor_anterior = 0.0
        autovalor_actual = 0.0
        error_relativo = 1.0
        iteracion = 0
        historial_autovalores = []

        while iteracion < max_iteraciones and error_relativo > tolerancia:
            vector_multiplicado = matriz_por_vector(self.matriz, vector_actual)

            # Estimación del autovalor usando el cociente de Rayleigh
            numerador = producto_escalar(vector_multiplicado, vector_actual)
            denominador = producto_escalar(vector_actual, vector_actual)
            autovalor_actual = float(numerador / denominador)
            historial_autovalores.append(autovalor_actual)

            # Normalización por la componente de mayor valor absoluto
            norma_infinita = max(abs(float(valor)) for valor in vector_multiplicado)
            vector_actual = [float(valor) / norma_infinita for valor in vector_multiplicado]

            iteracion = iteracion + 1
            if iteracion > 1 and autovalor_actual != 0.0:
                error_relativo = abs((autovalor_actual - autovalor_anterior) / autovalor_actual)

            autovalor_anterior = autovalor_actual

        return autovalor_actual, vector_actual, historial_autovalores