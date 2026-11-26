import numpy as np
from matplotlib import pyplot as plt


def SolveKeppler(m: float, e: float):

    bigE: float

    if e < 0.8:
        bigE = m
    else:
        bigE = np.pi

    for i in range(100):
        f: float = bigE - (e * np.sin(bigE)) - m
        fp: float = 1.0 - (e * np.cos(bigE))
        dE: float = f / fp
        bigE -= dE

        if abs(dE) < 1e-13:
            break

    return bigE


def F(a: float, r0: float, bigE: float, bigE0: float, e: float):
    return (a / r0) * (np.cos(bigE - bigE0) - e * np.cos(bigE0))


def G(n: float, bigE: float, bigE0: float, e: float):
    return (1 / n) * (np.sin(bigE - bigE0) - e * np.sin(bigE) + e * np.sin(bigE0))


def FDot(a: float, n: float, r0: float, bigE: float, bigE0: float, e: float):
    return -(((a * n) / r0) * ((np.sin(bigE - bigE0)) / (1 - e * np.cos(bigE))))


def GDot(bigE: float, bigE0: float, e: float):
    return (np.cos(bigE - bigE0) - e * np.cos(bigE)) / (1 - e * np.cos(bigE))


def R(a: float, r0Length: float, r0: float, v0: float, n: float, bigE: float, bigE0: float, e: float):
    return F(a, r0Length, bigE, bigE0, e) * r0 + G(n, bigE, bigE0, e) * v0


def V(a: float, r0: float, v0: float, n: float, bigE: float, bigE0: float, e: float):
    return FDot(a, n, r0, bigE, bigE0, e) * r0 + GDot(bigE, bigE0, e) * v0
    

def main():

    print("E is", SolveKeppler(4.391197906143, 0.1914901069), "correct within 4 sig fig of the real 4.222357813706")

    a: float = 1
    e: float = 0.9
    r0x: float = a * (1 - e)
    r0y = 0
    r0Length = np.sqrt(r0x** 2 + r0y**2)
    v0x = 0
    v0y: float = np.sqrt((2 / r0x) - (1 / a))
    steps: int = 500
    mu: float = 1.0
    n: float = np.sqrt(mu / a**3)
    dt: float = (2 * np.pi / n) / steps

    posX: float = []
    posY: float = []

    for i in range(steps + 1):

        m: float = n * dt * i
        bigE: float = SolveKeppler(m, e)

        x = R(a, r0Length, r0x, v0x, n, bigE, 0, e)
        y = R(a, r0Length, r0y, v0y, n, bigE, 0, e)

        posX.append(x)
        posY.append(y)

        print("X:", x, "Y:", y)

    plt.plot(posX, posY)
    plt.axis("equal")
    plt.show()

main()