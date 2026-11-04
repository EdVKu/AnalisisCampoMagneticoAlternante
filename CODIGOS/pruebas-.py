import numpy as np

def A():
    return 2,3,4

a, b, c = A()
vec1 = np.array([a,b,c])
h1, h2, h3 = vec1 * 0.5
print(h1, h2, h3, vec1)