import numpy as np
import matplotlib.pyplot as plt

a: float = 1.0

x: float = a
y: float = 0.0
vX: float = 0.0
vY: float = 1.0
aX: float = 0.0
aY: float = 0.0

E0 = -a**-1

def Acceleration():
	global x, y, aX, aY 

	r = np.sqrt(x**2 + y**2)

	aX = -x / r
	aY = -y /r

def Euler(dt: float):
	global x, y, vX, vY, aX, aY

	Acceleration()

	x += vX * dt
	y += vY * dt

	vX += aX * dt
	vY += aY * dt

def Symplectic(dt: float):
	global x, y, vX, vY, aX, aY

	Acceleration()

	vX += aX * dt
	vY += aY * dt

	x += vX * dt
	y += vY * dt

def Leapfrog(dt: float):
	global x, y, vX, vY, aX, aY

	x += vX * dt * 0.5
	y += vY * dt * 0.5

	Acceleration()

	vX += aX * dt
	vY += aY * dt


	x += vX * dt * 0.5
	y += vY * dt * 0.5

def Phase(n: int):
	return 2 * np.pi / n 

def main():
	global x, y, vX, vY, aX, aY

	posX = []
	posY = []
	E = []
	time = []
	phaseError = []

	steps = 100
	orbits = 1

	dt = (2 * np.pi * a**(3/2)) / steps

	correctPhase = 0

	for i in range(steps * orbits):

		Euler(dt)
		# Symplectic(dt)
		# Leapfrog(dt)

		posX.append(x)
		posY.append(y)

		v2 = vX**2 + vY**2
		r = np.sqrt(x**2 + y**2)
		energy = v2 - (2/r)
		E.append(energy)
		time.append(i * dt)

		correctPhase = Phase(i + 1)
		realPhase = np.arccos(x/ r)
		phaseError.append(correctPhase - realPhase)



	plt.plot(posX, posY)
	plt.show()

	plt.plot(time, E)
	plt.show()

	plt.plot(time, phaseError)
	plt.show()

main()