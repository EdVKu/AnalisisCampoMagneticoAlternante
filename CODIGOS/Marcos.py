import math, random, gc
import numpy as np
import matplotlib.pyplot as plt
from functools import partial

t_start = 0
t_end = 30
h = 5e-1
m = 1



b, t_range, w = 0.1, t_end - t_start, 0.67

n_steps = int((t_range) / h)
N = n_steps + 1
M = 600
Z= 800
# random.randrange(-2*M,2*M)/M 
x_o = [random.randrange(-2*M,2*M)/M for _ in range(M)]

# np.random.normal()
# revisar cómo deberia de verse las condiciones iniciales

# revisar análogos a la corriente en el articulo de Mateos

# ver si hay o no hay corriente

# recrear los resultados de Mateos

a = np.linspace(0.072, 0.086, Z)

solution = np.zeros((3, N))
t_values = np.linspace(t_start, t_end, N)
poin = dict()

def dVdx(X: float, x_0: float):
    delta = (4*math.pi**2*(math.sin(2*math.pi*np.abs(x_0)) + math.sin(4*math.pi*np.abs(x_0))))
    if delta != 0:
        return -(2*math.pi*math.cos(2*math.pi*(X-x_0))+math.pi*math.cos(4*math.pi*(X-x_0)))/delta
    else:
        return 0

# sea tau = wt
# xpunto = y, ypunto = f(x,y,t), taupunto = w

def PhaseSpace(x: float,y: float,tau: float, a: float, xo: float):
    y_dot = a*math.cos(tau) - b*y  - dVdx(x, xo)
    return y, y_dot, w

# r
yi = list()
for q in a:
    yi = []
    solution = np.zeros((3, N))
    for i in x_o:
        PhaseSpacePart = partial(PhaseSpace, a = q, xo = i)
        solution[:, 0] = [i, 0, 0]
        for j in range(n_steps):
            x, y, t = solution[:, j]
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
            solution[:, j+1] = [x_n, y_n, t_n]
        yi.append(solution[1,:])
    poin[q] = [np.sum([yi[j][tj] for j in range(M)])/M for tj in range(-35,-15)]

#J = [np.sum(poin[t])/len(poin[a[0]]) for t in poin.keys()]
# Graficar los resultados
x_data = []
y_data = []

for key in poin:
    x_data.extend([key] * len(poin[key]))
    y_data.extend(poin[key])

plt.scatter(x_data, y_data, s = 0.3, alpha = 0.9)
plt.xlabel('a')
plt.ylabel('v_j')
plt.grid(True)
plt.show()

gc.collect()
#plt.title('Solución del sistema usando RK4 (f = {}, omega = {})'.format(round(f, 4), w))
#plt.ylabel('x(t)')

#plt.subplot(3, 1, 2)
#plt.plot(t_values, y_sol)
#plt.ylabel('y(t)')

#plt.subplot(3, 1, 3)
#plt.plot(x_sol, y_sol)
#plt.ylabel('espacio fase')
#plt.scatter(t_values,poin[a[23]])
#plt.show()

"""
q = a[0]
i = x_o[10]
solution = np.zeros((3, N))
solution[:, 0] = [i, 0, 0]
for j in range(n_steps):
    x, y, t = solution[:, j]
    x1, y1, t1 = PhaseSpace(x, y, t, q, i)
    vec1 = np.array([x1, y1, t1])
    k1_x1, k1_y1, k1_t1 = h* vec1
    x1, y1, t1 = PhaseSpace(x + k1_x1/2, y + k1_y1/2, t + k1_t1/2, q, i)
    vec1 = np.array([x1, y1, t1])
    k2_x2, k2_y2, k2_t2 = h* vec1
    x1, y1, t1 = PhaseSpace(x + k2_x2/2, y + k2_y2/2, t + k2_t2/2, q, i)
    vec1 = np.array([x1, y1, t1])
    k3_x3, k3_y3, k3_t3 = h* vec1
    x1, y1, t1 = PhaseSpace(x + k3_x3, y + k3_y3, t + k3_t3, q, i)
    vec1 = np.array([x1, y1, t1])
    k4_x4, k4_y4, k4_t4 = h* vec1
    x_n, y_n, t_n = x+(k1_x1 + 2*k2_x2 + 2*k3_x3 + k4_x4)/6, y+(k1_y1 + 2*k2_y2 + 2*k3_y3 + k4_y4)/6, t+(k1_t1 + 2*k2_t2 + 2*k3_t3 + k4_t4)/6
    solution[:, j+1] = [x_n, y_n, t_n]
x_sol, y_sol, t_sol = solution[0,:], solution[1,:], solution[2,:] 

plt.figure(figsize=(10, 8))
plt.title('Solución del sistema usando RK4 (a = {}, x_o = {})'.format(round(q, 4), i))
plt.ylabel('x(t)')

plt.subplot(2, 1, 1)
plt.plot(t_values, y_sol)
plt.ylabel('y(t)')

plt.subplot(2, 1, 2)
plt.plot(x_sol, y_sol)

plt.tight_layout()
plt.show()
"""