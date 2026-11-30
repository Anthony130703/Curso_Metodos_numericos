from modelos import DiferenciacionFuncion, DiferenciacionDatos
import math

dif = DiferenciacionFuncion(math.sin, h=0.2)
exacto = math.cos(1.0)

d_02 = dif.centrada(1.0, orden_derivada=1, error="O(h2)", h=0.2)
d_01 = dif.centrada(1.0, orden_derivada=1, error="O(h2)", h=0.1)
d_rich = dif.richardson(1.0, orden_derivada=1)

print(f"Exacto cos(1) : {exacto:.7f}")
print(f"D(0.2)        : {d_02:.7f} | Error: {abs(d_02 - exacto):.1e}")
print(f"D(0.1)        : {d_01:.7f} | Error: {abs(d_01 - exacto):.1e}")
print(f"Richardson    : {d_rich:.7f} | Error: {abs(d_rich - exacto):.1e}")

x_prueba = [0.0, 1.0, 2.0, 3.0, 4.0]
y_prueba = [xi**2 for xi in x_prueba]

dif_datos = DiferenciacionDatos(x_prueba, y_prueba)

print("y'  calculada:", dif_datos.primera_derivada("O(h2)"))
print("y'' calculada:", dif_datos.segunda_derivada("O(h2)"))