import matplotlib.pyplot as plt
import numpy as np

a = 5
def f(x):
    return -np.log(1+x) + x + a

x = np.linspace(-0.9, 10, 200)
r = []

for xi in x:
    r.append(f(xi))

plt.plot(r, x)
plt.show()