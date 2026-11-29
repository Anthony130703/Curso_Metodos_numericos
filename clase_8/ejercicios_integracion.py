from modelos import IntegracionTrapecio, IntegracionSimpson13, IntegracionSimpson38, IntegracionRomberg
import math

def f_ejercicio1(x):
    return 1 - x - 4*(x**3) + 2*(x**5)

def ejercicio1():
    trap_simple = IntegracionTrapecio(f=f_ejercicio1, a=-2, b=4, n=1)
    trap_comp2 = IntegracionTrapecio(f=f_ejercicio1, a=-2, b=4, n=2)
    trap_comp4 = IntegracionTrapecio(f=f_ejercicio1, a=-2, b=4, n=4)
    simp13 = IntegracionSimpson13(f_ejercicio1, -2, 4, n=2)
    simp38 = IntegracionSimpson38(f_ejercicio1, -2, 4, n=3)

    print("Trapecio simple (n=1):", trap_simple.resultado)
    print("Trapecio compuesto (n=2):", trap_comp2.resultado)
    print("Trapecio compuesto (n=4):", trap_comp4.resultado)
    print("Simpson 1/3 (n=2):", simp13.resultado)  
    print("Simpson 3/8 (n=3):", simp38.resultado)
    
def ejercicio2():
    t = [1, 2, 3.25, 4.5, 6, 7, 8, 8.5, 9, 10]
    v = [5, 6, 5.5, 7, 8.5, 8, 6, 7, 7, 5]

    trap_auto = IntegracionTrapecio(x_datos=t, y_datos=v)
    print("Distancia recorrida:", trap_auto.resultado)
    
def f_ejercicio3(x):
    return (math.exp(x) * math.sin(x)) / (1.0 + x**2)
    
def ejercicio3():
    romberg = IntegracionRomberg(f_ejercicio3, a=0.0, b=2.0, tolerancia=0.5)
    romberg.mostrar_tabla()

    print("\nResultado final:", round(romberg.resultado, 6))
    print("Error aproximado (%):", round(romberg.error, 4))

ejercicio1()
ejercicio2()
ejercicio3()