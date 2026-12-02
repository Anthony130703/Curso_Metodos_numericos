import math
import matplotlib.pyplot as plt
from modelos import SolucionadorEDO, SolucionadorSistemaEDO, solucionador_automatico

# 1. Definimos la EDO y la solución analítica
def ecuacion_diferencial(t, y):
    return y * (t ** 3) - 1.5 * y

def solucion_analitica(t):
    return math.exp(0.25 * (t ** 4) - 1.5 * t)

def ejercicio1():
    # 2. Instanciamos el solucionador en t ∈ [0, 2] con y(0) = 1 y paso h = 0.25
    t_inicial = 0.0
    y_inicial = 1.0
    t_final = 2.0
    paso_h = 0.25

    solucionador = SolucionadorEDO(ecuacion_diferencial, t_inicial, y_inicial, t_final, paso_h)

    # 3. Resolvemos con cada método solicitado
    lista_t, y_euler = solucionador.resolver(metodo="euler")
    _, y_heun = solucionador.resolver(metodo="heun")
    _, y_ralston = solucionador.resolver(metodo="ralston")
    _, y_rk4 = solucionador.resolver(metodo="rk4")

    y_exacta = [solucion_analitica(t) for t in lista_t]

    # 4. Imprimimos la tabla comparativa
    print(f"{'t':<6} | {'Exacta':<10} | {'Euler':<10} | {'Heun':<10} | {'Ralston':<10} | {'RK4':<10}")
    print("-" * 68)

    for i in range(len(lista_t)):
        print(
            f"{lista_t[i]:<6.2f} | "
            f"{y_exacta[i]:<10.6f} | "
            f"{y_euler[i]:<10.6f} | "
            f"{y_heun[i]:<10.6f} | "
            f"{y_ralston[i]:<10.6f} | "
            f"{y_rk4[i]:<10.6f}"
        )

    # 5. Graficamos para comparar visualmente
    t_fino = [i * 0.02 for i in range(101)]
    y_fino = [solucion_analitica(t) for t in t_fino]

    plt.figure(figsize=(8, 5))
    plt.plot(t_fino, y_fino, "k-", linewidth=2, label="Analítica (Exacta)")
    plt.plot(lista_t, y_euler, "o--", label="Euler")
    plt.plot(lista_t, y_heun, "s--", label="Heun")
    plt.plot(lista_t, y_ralston, "^--", label="Ralston")
    plt.plot(lista_t, y_rk4, "d-", label="RK4")

    plt.xlabel("t")
    plt.ylabel("y(t)")
    plt.title("Comparación de métodos para dy/dt = y·t³ - 1.5y")
    plt.grid(True, linestyle="--", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.show()

def ejercicio2():
    # 1. Definición del sistema matricial y derivadas
    matriz_A = [
        [999.0, 1999.0],
        [-1000.0, -2000.0]
    ]

    def derivadas_sistema(t, estado):
        x1, x2 = estado[0], estado[1]
        dx1_dt = 999.0 * x1 + 1999.0 * x2
        dx2_dt = -1000.0 * x1 - 2000.0 * x2
        return [dx1_dt, dx2_dt]

    def solucion_exacta(t):
        x1 = (3998.0 / 999.0) * math.exp(-t) - (2999.0 / 999.0) * math.exp(-1000.0 * t)
        x2 = (-2000.0 / 999.0) * math.exp(-t) + (2999.0 / 999.0) * math.exp(-1000.0 * t)
        return x1, x2

    # 2. Resolución con Euler explícito e implícito (h = 0.05)
    sistema = SolucionadorSistemaEDO(
        t_inicial=0.0,
        estado_inicial=[1.0, 1.0],
        t_final=0.2,
        paso_h=0.05
    )

    lista_t, estados_exp = sistema.resolver_euler_explicito(derivadas_sistema)
    _, estados_imp = sistema.resolver_euler_implicito_lineal(matriz_A, solucionador_automatico)

    # 3. Tabla comparativa
    print(f"{'t':<6} | {'x1 Exacta':<11} | {'x1 Implícito':<13} | {'x1 Explícito':<15} | {'x2 Exacta':<11} | {'x2 Implícito':<13} | {'x2 Explícito'}")
    print("-" * 98)

    for i in range(len(lista_t)):
        t = lista_t[i]
        x1_ex, x2_ex = solucion_exacta(t)
        x1_imp, x2_imp = estados_imp[i]
        x1_exp, x2_exp = estados_exp[i]
        print(
            f"{t:<6.2f} | "
            f"{x1_ex:<11.5f} | {x1_imp:<13.5f} | {x1_exp:<15.2f} | "
            f"{x2_ex:<11.5f} | {x2_imp:<13.5f} | {x2_exp:.2f}"
        )

    # 4. Gráfica de Euler implícito vs. Solución exacta
    t_fino = [i * 0.002 for i in range(101)]
    x1_fino = [solucion_exacta(t)[0] for t in t_fino]
    x2_fino = [solucion_exacta(t)[1] for t in t_fino]

    plt.figure(figsize=(8, 5))
    plt.plot(t_fino, x1_fino, "b-", label="x1(t) Exacta")
    plt.plot(lista_t, [e[0] for e in estados_imp], "bo--", label="x1(t) Euler Implícito")
    plt.plot(t_fino, x2_fino, "r-", label="x2(t) Exacta")
    plt.plot(lista_t, [e[1] for e in estados_imp], "rs--", label="x2(t) Euler Implícito")

    plt.xlabel("t")
    plt.ylabel("x1(t), x2(t)")
    plt.title("Sistema rígido (h = 0.05): Euler Implícito vs. Exacta")
    plt.grid(True, linestyle="--", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.show()

#ejercicio1()
ejercicio2()