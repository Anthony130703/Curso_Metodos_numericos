#Ejercicios de integracion numerica II
import math
import matplotlib.pyplot as plt
from modelos import CuadraturaGaussLaguerre, CuadraturaGaussLobattoLegendre, CuadraturaGaussRadauLegendre, CuadraturaGaussLegendre, DiferenciacionDatos

#Definimos la función del integrando
def f_pi(x):
    return 4.0 / (1.0 + x * x)

def ejercicio1():
    puntos = [3, 4, 5]

    errores_gl = []
    errores_grl = []
    errores_gll = []

    print(f"{'Nodos':<6} | {'Regla':<5} | {'Valor obtenido (I)':<18} | {'Error absoluto |I - pi|'}")
    print("-" * 62)

    for n in puntos:
        gl = CuadraturaGaussLegendre(f_pi, 0.0, 1.0, num_nodos=n)
        grl = CuadraturaGaussRadauLegendre(f_pi, 0.0, 1.0, num_nodos=n)
        gll = CuadraturaGaussLobattoLegendre(f_pi, 0.0, 1.0, num_nodos=n)
        
        err_gl = abs(gl.resultado - math.pi)
        err_grl = abs(grl.resultado - math.pi)
        err_gll = abs(gll.resultado - math.pi)
        
        errores_gl.append(err_gl)
        errores_grl.append(err_grl)
        errores_gll.append(err_gll)
        
        print(f"{n:<6} | {'GL':<5} | {gl.resultado:<18.10f} | {err_gl:.2e}")
        print(f"{n:<6} | {'GRL':<5} | {grl.resultado:<18.10f} | {err_grl:.2e}")
        print(f"{n:<6} | {'GLL':<5} | {gll.resultado:<18.10f} | {err_gll:.2e}")
        print("-" * 62)

    # Gráfica del error en escala semilogarítmica
    plt.figure(figsize=(7, 4.5))
    plt.semilogy(puntos, errores_gl, 'o-', label='GL (exactitud 2N+1)')
    plt.semilogy(puntos, errores_grl, 's-', label='GRL (exactitud 2N)')
    plt.semilogy(puntos, errores_gll, '^-', label='GLL (exactitud 2N-1)')

    plt.xticks(puntos)
    plt.xlabel('Número de nodos (N + 1)')
    plt.ylabel('Error absoluto $|I - \\pi|$')
    plt.title('Convergencia para $\\pi = \\int_0^1 \\frac{4}{1+x^2} dx$')
    plt.grid(True, which='both', linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.show()
    
#Función g(x) para Gauss-Laguerre
def g_planck(x):
    return (x ** 3) / (1.0 - math.exp(-x))

# Integrando transformado a [-1, 1] para Gauss-Legendre con x = (1 + xi) / (1 - xi)
def f_planck_gl(xi):
    x = (1.0 + xi) / (1.0 - xi)
    dx_dxi = 2.0 / ((1.0 - xi) ** 2)
    return ((x ** 3) * math.exp(-x) / (1.0 - math.exp(-x))) * dx_dxi

def ejercicio2():
    #solucion Item b
    print("Item (b): ")
    for n in [2, 3, 4, 5]:
        glag = CuadraturaGaussLaguerre(g_planck, num_nodos=n)
        print(f"N+1 = {n} | Suma de pesos = {sum(glag.pesos):.10f}")
        print("   Nodos:", [round(x, 6) for x in glag.nodos])
        print("   Pesos:", [round(w, 6) for w in glag.pesos])
        
    #Solucion item c
    print("Item (c): ")
    valor_exacto = (math.pi ** 4) / 15.0
    lista_n = list(range(2, 21))
    errores_lag = []
    errores_gl = []

    for n in lista_n:
        glag = CuadraturaGaussLaguerre(g_planck, num_nodos=n)
        gl = CuadraturaGaussLegendre(f_planck_gl, -1.0, 1.0, num_nodos=n)
        
        errores_lag.append(abs(glag.resultado - valor_exacto))
        errores_gl.append(abs(gl.resultado - valor_exacto))

    plt.figure(figsize=(8, 4.8))
    plt.semilogy(lista_n, errores_lag, 'o-', label='Gauss-Laguerre')
    plt.semilogy(lista_n, errores_gl, 's--', label='Gauss-Legendre con $x=(1+\\xi)/(1-\\xi)$')
    plt.xticks(lista_n)
    plt.xlabel('Número de nodos (N + 1)')
    plt.ylabel('Error absoluto $|I_N - \\pi^4/15|$')
    plt.title('Convergencia: Integral de radiación de cuerpo negro')
    plt.grid(True, which='both', linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.show()
    
    #Solucion item d
    h = 6.62607015e-34      # J*s
    k_B = 1.380649e-23      # J/K
    c = 299792458.0         # m/s
    sigma_codata = 5.670374419e-8

    # Usamos el resultado con 20 nodos de Gauss-Laguerre
    glag_20 = CuadraturaGaussLaguerre(g_planck, num_nodos=20)
    I_num = glag_20.resultado

    sigma_num = (2.0 * math.pi * (k_B ** 4)) / ((c ** 2) * (h ** 3)) * I_num
    err_rel_sigma = abs(sigma_num - sigma_codata) / sigma_codata

    print("Item (d): ")
    print(f"Integral numérica (20 nodos): {I_num:.12f}")
    print(f"Valor exacto (pi^4 / 15)    : {valor_exacto:.12f}")
    print(f"sigma calculada : {sigma_num:.10e} W m^-2 K^-4")
    print(f"sigma CODATA    : {sigma_codata:.10e} W m^-2 K^-4")
    print(f"Error relativo  : {err_rel_sigma:.2e}")
    
    #Solucion item e
    R_sol = 6.957e8   # m
    T_sol = 5772.0    # K
    L_sol = 4.0 * math.pi * (R_sol ** 2) * sigma_num * (T_sol ** 4)

    print("Item (e): ")
    print(f"L_sol = {L_sol:.6e} W")
    
def ejercicio3():

    # 1. Datos del radar (espaciados cada h = 2 s)
    t = [200.0, 202.0, 204.0, 206.0, 208.0, 210.0]
    theta = [0.75, 0.72, 0.70, 0.68, 0.67, 0.66]
    r = [5120.0, 5370.0, 5560.0, 5800.0, 6030.0, 6240.0]

    # 2. Derivadas usando la clase general DiferenciacionDatos
    dif_r = DiferenciacionDatos(t, r)
    dif_th = DiferenciacionDatos(t, theta)

    dr_dt = dif_r.primera_derivada("O(h2)")
    ddr_dtt = dif_r.segunda_derivada("O(h2)")

    dth_dt = dif_th.primera_derivada("O(h2)")
    ddth_dtt = dif_th.segunda_derivada("O(h2)")

    # 3. Cálculo de velocidad y aceleración (polares -> cartesianas)
    x_list, y_list = [], []
    vx_list, vy_list = [], []
    ax_list, ay_list = [], []

    print(f"{'t(s)':<5} | {'v_r (m/s)':<10} | {'v_th (m/s)':<10} | {'|v| (m/s)':<10} | {'a_r (m/s2)':<11} | {'a_th (m/s2)':<11} | {'|a| (m/s2)'}")
    print("-" * 82)

    for i in range(len(t)):
        # Componentes en coordenadas polares
        vr = dr_dt[i]
        vth = r[i] * dth_dt[i]
        v_mag = math.sqrt(vr**2 + vth**2)

        ar = ddr_dtt[i] - r[i] * (dth_dt[i]**2)
        ath = r[i] * ddth_dtt[i] + 2.0 * dr_dt[i] * dth_dt[i]
        a_mag = math.sqrt(ar**2 + ath**2)

        print(f"{t[i]:<5.0f} | {vr:<10.2f} | {vth:<10.2f} | {v_mag:<10.2f} | {ar:<11.2f} | {ath:<11.2f} | {a_mag:.2f}")

        # Conversión a coordenadas cartesianas (x, y) para graficar
        c = math.cos(theta[i])
        s = math.sin(theta[i])

        x_list.append(r[i] * c)
        y_list.append(r[i] * s)

        vx_list.append(vr * c - vth * s)
        vy_list.append(vr * s + vth * c)

        ax_list.append(ar * c - ath * s)
        ay_list.append(ar * s + ath * c)

    # 4. Gráfica de trayectoria y vectores
    plt.figure(figsize=(8, 6))
    plt.plot(x_list, y_list, 'ko-', label='Trayectoria del avión')
    
    #Estos es para colocar los tiempos en cada punto
    for i in range(len(t)):
        plt.annotate(f"t={int(t[i])}s", (x_list[i], y_list[i]),
                    textcoords="offset points", xytext=(6, -12), fontsize=9)
    
    #Dibuja los vectores en cada punto
    plt.quiver(x_list, y_list, vx_list, vy_list, color='blue',
            angles='xy', scale_units='xy', scale=0.8, label='Velocidad $\\vec{v}$')
    #Dibuja los vectores en cada punto
    plt.quiver(x_list, y_list, ax_list, ay_list, color='red',
            angles='xy', scale_units='xy', scale=0.08, label='Aceleración $\\vec{a}$')

    plt.xlabel('x (m)')
    plt.ylabel('y (m)')
    plt.title('Trayectoria del avión con vectores $\\vec{v}$ y $\\vec{a}$')
    plt.axis('equal')
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.show()


#ejercicio1()
#ejercicio2()
ejercicio3()