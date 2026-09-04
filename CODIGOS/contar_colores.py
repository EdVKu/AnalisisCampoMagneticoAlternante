import cv2
import numpy as np
from matplotlib import pyplot as plt

threshold = 1

path = "Lyapunov/Lyapunov_sobre_a_b_(Editado).png"
path2 = "Lyapunov/Lyapunov_sobre_a_b_(Editado)_2.png"
path3 = "Lyapunov/Lyapunov_sobre_a_b_(Editado)_3.png"
lyapu_1 = cv2.imread(path)
lyapu_2 = cv2.imread(path2)
lyapu_3 = cv2.imread(path3)
lyapu_1_gris = cv2.cvtColor(lyapu_1, cv2.COLOR_BGR2GRAY)
lyapu_2_gris = cv2.cvtColor(lyapu_2, cv2.COLOR_BGR2GRAY)
lyapu_3_gris = cv2.cvtColor(lyapu_3, cv2.COLOR_BGR2GRAY)

porc_prueba_1 = np.empty(256)
porc_prueba_2 = np.empty(256)
porc_prueba_3 = np.empty(256)
x = [i for i in range(256)]

for i in range(256):
    threshold = i

    pixeles_blancos = lyapu_1_gris[lyapu_1_gris>=threshold]
    pixeles_negros = lyapu_1_gris[lyapu_1_gris<=threshold]

    pixeles_blancos_2 = lyapu_2_gris[lyapu_2_gris>=threshold]
    pixeles_negros_2 = lyapu_2_gris[lyapu_2_gris<=threshold]

    pixeles_blancos_3 = lyapu_3_gris[lyapu_3_gris>=threshold]
    pixeles_negros_3 = lyapu_3_gris[lyapu_3_gris<=threshold]

    cont_blancos = np.sum(pixeles_blancos)
    cont_negros = np.sum(pixeles_negros)
    cont_blancos_2 = np.sum(pixeles_blancos_2)
    cont_negros_2 = np.sum(pixeles_negros_2)
    cont_blancos_3 = np.sum(pixeles_blancos_3)
    cont_negros_3 = np.sum(pixeles_negros_3)

    porc_1 = round(100*(1-cont_blancos/(cont_blancos+cont_negros)), 3)
    porc_2 = round(100*(1-cont_blancos_2/(cont_blancos_2+cont_negros_2)), 3)
    porc_3 = round(100*(1-cont_blancos_3/(cont_blancos_3+cont_negros_3)), 3)

    porc_prueba_1[i] = porc_1
    porc_prueba_2[i] = porc_2
    porc_prueba_3[i] = porc_3

print(porc_prueba_1[-1])
print(porc_prueba_2[-1])
print(porc_prueba_3[-1])

plt.figure(figsize = (15,6))

plt.subplot(131)
plt.plot(x, porc_prueba_3)
plt.title("Baja amortiguación (<=0.1493)")
plt.xlabel("Valor del treshold")
plt.axhline(y=porc_prueba_3[-1], color='r', linestyle='--', label = f'porcentaje mayor:{porc_prueba_3[-1]:.3f}' )
plt.ylim(0, 110)
plt.legend()

plt.subplot(132)
plt.plot(x, porc_prueba_1)
plt.title("Baja amortiguación (<=0.2)")
plt.xlabel("Valor del treshold")
plt.axhline(y=porc_prueba_1[-1], color='r', linestyle='--', label = f'porcentaje mayor:{porc_prueba_1[-1]:.3f}' )
plt.ylim(0, 110)
plt.legend()

plt.subplot(133)
plt.plot(x, porc_prueba_2)
plt.title("Media amortiguación [0.2, 0.9]")
plt.xlabel("Valor del treshold")
plt.axhline(y=porc_prueba_2[-1], color='r', linestyle='--', label = f'porcentaje mayor:{porc_prueba_2[-1]:.3f}' )
plt.ylim(0, 110)
plt.legend()


plt.suptitle("Porcentaje de configuraciones con coef. Lyapunov no nulos")

plt.savefig("Lyapunov/porcentajes_colores.png")

