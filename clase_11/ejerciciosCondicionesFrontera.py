import math
import matplotlib.pyplot as plt
from modelos import SolucionadorFronteraDF, MetodoPotencias

def ejercicio1():
    # 1. Parámetros físicos del problema
    longitud_barra = 10.0       # L (m)
    coef_conveccion = 0.01      # h' (m^-2)
    temp_izquierda = 40.0       # T1 (°C)
    temp_derecha = 200.0        # T2 (°C)
    temp_ambiente = 20.0        # Ta (°C)

    # 2. Definición de la función fuente constante y la solución analítica
    def fuente_calor(posicion_x):
        return -coef_conveccion * temp_ambiente

    def temperatura_analitica(posicion_x):
        raiz_h = math.sqrt(coef_conveccion)
        exponencial_pos = math.exp(raiz_h * longitud_barra)
        exponencial_neg = math.exp(-raiz_h * longitud_barra)

        constante_1 = (
            (temp_derecha - temp_ambiente) - (temp_izquierda - temp_ambiente) * exponencial_neg
        ) / (exponencial_pos - exponencial_neg)
        constante_2 = (temp_izquierda - temp_ambiente) - constante_1

        return (
            temp_ambiente
            + constante_1 * math.exp(raiz_h * posicion_x)
            + constante_2 * math.exp(-raiz_h * posicion_x)
        )

    # 3. Resolución numérica con Δx = 1 m (10 divisiones)
    divisiones_base = int(longitud_barra / 1.0)
    problema_base = SolucionadorFronteraDF(
        funcion_fuente=fuente_calor,
        inicio_x=0.0,
        fin_x=longitud_barra,
        cantidad_divisiones=divisiones_base,
        factor_u=-coef_conveccion
    )

    posiciones_base, temp_numerica_base = problema_base.resolver_dirichlet(
        valor_borde_izquierdo=temp_izquierda,
        valor_borde_derecho=temp_derecha
    )

    print(f"{'x (m)':<8} | {'T Analítica (°C)':<18} | {'T Numérica (°C)':<18} | {'Error Absoluto'}")
    print("-" * 68)
    for indice in range(len(posiciones_base)):
        pos = posiciones_base[indice]
        exacta = temperatura_analitica(pos)
        numerica = temp_numerica_base[indice]
        error_abs = abs(numerica - exacta)
        print(f"{pos:<8.2f} | {exacta:<18.6f} | {numerica:<18.6f} | {error_abs:.6e}")

    # 4. Estudio de convergencia del error global al refinar la malla
    lista_divisiones = [5, 10, 20, 40, 80]
    lista_pasos_dx = []
    errores_norma_infinita = []
    errores_norma_2 = []

    for num_div in lista_divisiones:
        problema_refinado = SolucionadorFronteraDF(
            funcion_fuente=fuente_calor,
            inicio_x=0.0,
            fin_x=longitud_barra,
            cantidad_divisiones=num_div,
            factor_u=-coef_conveccion
        )
        posiciones, temp_num = problema_refinado.resolver_dirichlet(
            valor_borde_izquierdo=temp_izquierda,
            valor_borde_derecho=temp_derecha
        )

        paso_dx = longitud_barra / num_div
        error_maximo = 0.0
        suma_cuadrados = 0.0

        # Evaluamos solo en los nodos interiores (indices 1 hasta num_div - 1)
        for indice in range(1, num_div):
            diferencia = abs(temp_num[indice] - temperatura_analitica(posiciones[indice]))
            if diferencia > error_maximo:
                error_maximo = diferencia
            suma_cuadrados = suma_cuadrados + (diferencia ** 2)

        norma_2 = math.sqrt(paso_dx * suma_cuadrados)

        lista_pasos_dx.append(paso_dx)
        errores_norma_infinita.append(error_maximo)
        errores_norma_2.append(norma_2)

    # 5. Gráficas: Perfil de temperatura y Error global vs. Δx (escala log-log)
    fig, (panel_temp, panel_error) = plt.subplots(1, 2, figsize=(12, 5))

    # Panel izquierdo: Perfil de temperatura para Δx = 1 m
    x_continuo = [i * 0.1 for i in range(101)]
    t_continuo = [temperatura_analitica(x) for x in x_continuo]

    panel_temp.plot(x_continuo, t_continuo, "k-", linewidth=2, label="Solución Analítica")
    panel_temp.plot(posiciones_base, temp_numerica_base, "ro--", label="Diferencias Finitas (Δx = 1 m)")
    panel_temp.set_xlabel("Posición x (m)")
    panel_temp.set_ylabel("Temperatura T (°C)")
    panel_temp.set_title("Distribución de temperatura en la barra")
    panel_temp.grid(True, linestyle="--", alpha=0.6)
    panel_temp.legend()

    # Panel derecho: Convergencia del error global en escala log-log
    referencia_orden_2 = [
        errores_norma_infinita[0] * ((dx / lista_pasos_dx[0]) ** 2)
        for dx in lista_pasos_dx
    ]

    panel_error.loglog(lista_pasos_dx, errores_norma_infinita, "bo-", linewidth=2, label="Norma Infinita ||E||∞")
    panel_error.loglog(lista_pasos_dx, errores_norma_2, "gs--", linewidth=2, label="Norma L2 ||E||₂")
    panel_error.loglog(lista_pasos_dx, referencia_orden_2, "k:", linewidth=1.5, label="Pendiente teórica O(Δx²)")
    panel_error.set_xlabel("Tamaño de paso Δx (m)")
    panel_error.set_ylabel("Error Global ||E||")
    panel_error.set_title("Convergencia del error global por refinamiento")
    panel_error.grid(True, which="both", linestyle="--", alpha=0.6)
    panel_error.legend()

    plt.tight_layout()
    plt.show()

def ejercicio2():
    # 1. Datos físicos
    unidad_masa_atomica = 1.6605e-27        # kg
    masa_oxigeno = 16.0 * unidad_masa_atomica
    masa_carbono = 12.0 * unidad_masa_atomica
    constante_resorte = 1420.0              # N/m
    frecuencia_experimental = 7.04e13       # Hz

    # 2. Matriz dinámica D = M^(-1) * K
    matriz_dinamica = [
        [constante_resorte / masa_oxigeno, -constante_resorte / masa_oxigeno, 0.0],
        [-constante_resorte / masa_carbono, 2.0 * constante_resorte / masa_carbono, -constante_resorte / masa_carbono],
        [0.0, -constante_resorte / masa_oxigeno, constante_resorte / masa_oxigeno]
    ]

    # Autovalores exactos de referencia para el análisis de error
    lambda_1_exacto = constante_resorte * (1.0 / masa_oxigeno + 2.0 / masa_carbono)
    lambda_2_exacto = constante_resorte / masa_oxigeno

    # 3. Inciso (b): Aplicación del método de potencias con normalización
    buscador = MetodoPotencias(matriz_dinamica)
    vector_partida = [1.0, 0.0, 0.0]

    autovalor_dominante, modo_normal, historial_autovalores = buscador.calcular_dominante(
        vector_inicial=vector_partida,
        tolerancia=1e-12,
        max_iteraciones=100
    )

    frecuencia_angular = math.sqrt(autovalor_dominante)
    frecuencia_calculada = frecuencia_angular / (2.0 * math.pi)
    diferencia_porcentual = abs(frecuencia_calculada - frecuencia_experimental) / frecuencia_experimental * 100.0

    # Tabla de evolución por iteración
    print(f"{'Iter (m)':<10} | {'Autovalor λ (s^-2)':<20} | {'Frecuencia ν (Hz)':<20} | {'Error Relativo'}")
    print("-" * 76)
    errores_relativos = []

    for indice in range(len(historial_autovalores)):
        lambda_m = historial_autovalores[indice]
        freq_m = math.sqrt(lambda_m) / (2.0 * math.pi)
        error_rel = abs(lambda_m - lambda_1_exacto) / lambda_1_exacto
        errores_relativos.append(error_rel)

        print(f"{indice + 1:<10d} | {lambda_m:<20.6e} | {freq_m:<20.6e} | {error_rel:.6e}")

    print("\n--- Resultados Finales Inciso (b) ---")
    print(f"Frecuencia más alta calculada : {frecuencia_calculada:.4e} Hz")
    print(f"Frecuencia experimental       : {frecuencia_experimental:.4e} Hz")
    print(f"Diferencia relativa           : {diferencia_porcentual:.3f} %")
    print(f"Modo normal (x1, x2, x3)      : [{modo_normal[0]:.4f}, {modo_normal[1]:.4f}, {modo_normal[2]:.4f}]")

    # 4. Inciso (c): Gráfica en escala semilog y comparación de pendientes
    iteraciones = list(range(1, len(errores_relativos) + 1))
    razon_autovalores = abs(lambda_2_exacto / lambda_1_exacto)  # 3 / 11

    # Recta teórica con pendiente log10(|lambda_2 / lambda_1|)
    curva_teorica = [
        errores_relativos[0] * (razon_autovalores ** (m - 1))
        for m in iteraciones
    ]

    pendiente_teorica = math.log10(razon_autovalores)
    pendiente_numerica = math.log10(errores_relativos[10] / errores_relativos[5]) / 5.0

    print("\n--- Análisis de Convergencia Inciso (c) ---")
    print(f"Razón |λ₂ / λ₁|               : {razon_autovalores:.6f} (3/11)")
    print(f"Pendiente teórica log10       : {pendiente_teorica:.4f}")
    print(f"Pendiente numérica observada  : {pendiente_numerica:.4f}")

    plt.figure(figsize=(8, 5))
    plt.semilogy(iteraciones, errores_relativos, "bo-", linewidth=2, label="Error relativo |λ(m) - λ₁| / λ₁")
    plt.semilogy(
        iteraciones,
        curva_teorica,
        "r--",
        linewidth=2,
        label=f"Pendiente teórica log₁₀(|λ₂/λ₁|) = {pendiente_teorica:.4f}"
    )
    plt.xlabel("Número de iteraciones (m)")
    plt.ylabel("Error relativo (escala logarítmica)")
    plt.title("Convergencia del Método de Potencias — Molécula de CO₂")
    plt.grid(True, which="both", linestyle="--", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.show()

# ejercicio1()
ejercicio2()