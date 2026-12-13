import numpy as np

t = [39, 42, 45, 51, 54]
P = [74.4, 77.1, 78.4, 90.6, 96.8]
coef = np.polyfit(t, P, 4)
print("P(48) con numpy:", round(np.polyval(coef, 48), 4), "mm")

t = [0, 1, 2, 3]
Q = [1072.99, 3442.50, 5481.77, 5210.95]
coef = np.polyfit(t, Q, 3)
print("Coeficientes P3:", np.round(coef, 4))
print("P3(2.5):", round(np.polyval(coef, 2.5), 4), "m3/s")
print("Raices de P3':", np.round(np.roots(np.polyder(coef)), 4))