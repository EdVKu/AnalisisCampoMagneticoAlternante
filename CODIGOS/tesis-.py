import math
import numpy as np
import matplotlib.pyplot as plt
from functools import partial
from matplotlib.animation import FuncAnimation
# usar 50 para proyecto
b0 = 12
t_start = 0
t_end = 20
h = 1e-2
b, t_range, y_o, w = 0.735, t_end - t_start, 1.7, 10
epsilon = 1.59154
n_steps = int((t_range) / h)

N = n_steps + 1
M = 600
Z= 600
x_o = [np.random.normal() for _ in range(M)]

f = np.linspace(w/(2*math.pi)-epsilon, w/(2*math.pi)+epsilon, Z)

# revisar análogos a la corriente en el articulo de Mateos

# ver si hay o no hay corriente

# recrear los resultados de Mateos

# Arrays para almacenar la solución
t_values = np.linspace(t_start, t_end, n_steps + 1)
solution = np.zeros((3, n_steps + 1))
initial_conditions = solution[:, 0]

def PhaseSpace(x: float,y: float,tau: float, f: float):
    y_dot = -(b*y + w**2*math.sin(tau)*math.sin(x))
    return y, y_dot, 2*math.pi*f

PhaseSpacePart = partial(PhaseSpace, f=f[-5])
solution[:, 0] = [x_o[5],y_o,0]
for i in range(n_steps):
    x, y, t = solution[:, i]
    x1, y1, t1 = PhaseSpacePart(x, y, t)
    vec1 = np.array([x1, y1, t1])
    k1_x1, k1_y1, k1_t1 = h* vec1
    x1, y1, t1 = PhaseSpacePart(x + k1_x1/2, y + k1_y1/2, t + k1_t1/2)
    vec1 = np.array([x1, y1, t1])
    k2_x2, k2_y2, k2_t2 = h* vec1
    x1, y1, t1 = PhaseSpacePart(x + k2_x2/2, y + k2_y2/2, t + k2_t2/2)
    vec1 = np.array([x1, y1, t1])
    k3_x3, k3_y3, k3_t3 = h* vec1
    x1, y1, t1 = PhaseSpacePart(x + k3_x3, y + k3_y3, t + k3_t3)
    vec1 = np.array([x1, y1, t1])
    k4_x4, k4_y4, k4_t4 = h* vec1
    x_n, y_n, t_n = x+(k1_x1 + 2*k2_x2 + 2*k3_x3 + k4_x4)/6, y+(k1_y1 + 2*k2_y2 + 2*k3_y3 + k4_y4)/6, t+(k1_t1 + 2*k2_t2 + 2*k3_t3 + k4_t4)/6
    solution[:, i+1] = [x_n, y_n, t_n]
x_sol, y_sol, t_sol = solution


#for h in f:
#    solution = np.zeros((3, n_steps + 1))
#    for z in x_o:


# Graficar los resultados
#plt.figure(figsize=(12, 8))



#plt.subplot(3, 1, 1)
#plt.plot(t_values, x_sol)
#plt.title('Solución del sistema usando RK4 (f = {}, omega = {})'.format(round(f[-5], 4), w))
#plt.ylabel('x(t)')

#plt.subplot(3, 1, 2)
#plt.plot(t_values, y_sol)
#plt.ylabel('y(t)')

#plt.subplot(3, 1, 3)
#plt.plot(x_sol, y_sol)
#plt.ylabel('espacio fase')


#plt.tight_layout()
#plt.show()