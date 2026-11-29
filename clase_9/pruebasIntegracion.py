from modelos import CuadraturaGaussLegendre, CuadraturaGaussRadauLegendre, CuadraturaGaussLobattoLegendre, CuadraturaGaussLaguerre
import math

gl = CuadraturaGaussLegendre(math.cos, 0.0, math.pi / 2.0, num_nodos=3)

print("Nodos:", [round(x, 6) for x in gl.nodos])
print("Pesos:", [round(w, 6) for w in gl.pesos])
print(f"Integral GL (3 nodos): {gl.resultado:.7f}")
print(f"Error absoluto: {abs(gl.resultado - 1.0):.2e}")

grl = CuadraturaGaussRadauLegendre(math.cos, 0.0, math.pi / 2.0, num_nodos=3)

print("Nodos:", [round(x, 6) for x in grl.nodos])
print("Pesos:", [round(w, 6) for w in grl.pesos])
print(f"Integral GRL (3 nodos): {grl.resultado:.7f}")
print(f"Error absoluto: {abs(grl.resultado - 1.0):.2e}")

gll = CuadraturaGaussLobattoLegendre(math.cos, 0.0, math.pi / 2.0, num_nodos=3)

print("Nodos:", [round(x, 6) for x in gll.nodos])
print("Pesos:", [round(w, 6) for w in gll.pesos])
print(f"Integral GLL (3 nodos): {gll.resultado:.7f}")
print(f"Error absoluto: {abs(gll.resultado - 1.0):.2e}")

glag = CuadraturaGaussLaguerre(lambda x: 1.0, num_nodos=3)

print("Nodos:", [round(x, 6) for x in glag.nodos])
print("Pesos:", [round(w, 6) for w in glag.pesos])
print("Suma de pesos:", round(sum(glag.pesos), 6))