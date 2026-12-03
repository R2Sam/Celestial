import numpy as np
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use("TkAgg")


class Body:

	pos = np.array([0.0, 0.0])
	phase = 0.0
	mass = 1.0


class Craft:

	pos = np.array([0.0, 0.0])
	vel = np.array([0.0, 0.0])
	acc = np.array([0.0, 0.0])


def Acceleration(craft, bodies, gamma):
	craft.acc = np.array([0.0, 0.0])

	for body in bodies:

		r = body.pos - craft.pos
		rLen = np.sqrt(r[0]**2 + r[1]**2)
		craft.acc += (gamma * body.mass / rLen**2) * (r / rLen) 


def Circular(bodies, phase):
	for body in bodies:
		theta = phase + body.phase
		rLen = np.sqrt(body.pos[0]**2 + body.pos[1]**2)
		body.pos = np.array([np.cos(theta), np.sin(theta)]) * rLen


def Leapfrog(craft, bodies, phase, dt: float):
	craft.pos += craft.vel * (0.5 * dt)
	Circular(bodies, phase + 0.5 * dt)

	gamma = 1.0
	Acceleration(craft, bodies, gamma)

	craft.vel += craft.acc * dt
	craft.pos += craft.vel * (0.5 * dt)
	Circular(bodies, phase + dt)

def SemiMajor(r, v, gm):
	vLen = np.linalg.norm(v)
	rLen = np.linalg.norm(r)

	return (2 / rLen - vLen**2 / gm)**-1

def Eccintricity(r, v, gm):
	vLen = np.linalg.norm(v)
	rLen = np.linalg.norm(r)
	scalar = (vLen**2 / gm) - (1 / rLen)

	return (scalar * r - ((np.dot(r[:], v)) / gm) * v)

def Argument(e):
	return np.atan2(e[:, 1], e[:, 0])

def main():

	a = 8.654
	e = 0.1

	mu = 9.55e-4
	r = np.array([a * (1 - e), 0.0])
	# r1 = np.array([1 + r[0] - (1 - mu), 0])
	# r2 = np.array([r[0] - (1 - mu), 0])

	craft = Craft()
	craft.pos = r
	craft.vel = np.array([0, np.sqrt((2 / r[0]) - (1 / a))])
	craft.acc = np.array([0.0, 0.0])

	sun = Body()
	sun.pos = np.array([-mu, 0.0])
	sun.phase = np.pi
	sun.mass = 1.0 - mu

	planet = Body()
	planet.pos = np.array([1 - mu, 0.0])
	planet.phase = 0.0
	planet.mass = mu

	bodies = [sun, planet]

	steps = 10000 * 1
	orbits = 1
	dt = 2 * np.pi / steps

	craftPositions = np.array([]).reshape(0,2)
	craftVelocities = np.array([]).reshape(0,2)

	sunPositions = np.array([]).reshape(0,2)
	planetPositions = np.array([]).reshape(0,2)

	time = np.array([])

	outputString = str("")

	for i in range(int(steps * orbits)):
		phase = (i / steps) * 2 * np.pi

		craftPositions = np.vstack((craftPositions, craft.pos))
		craftVelocities = np.vstack((craftVelocities, craft.vel))

		sunPositions = np.vstack((sunPositions, sun.pos))
		planetPositions = np.vstack((planetPositions, planet.pos))

		yr = (phase + dt) / (2 * np.pi)
		time = np.append(time, yr)

		Leapfrog(craft, bodies, phase, dt)
	
	print(outputString)

	eS = Eccintricity(craftPositions, craftVelocities, 1)
	eDiff = eS[0] - eS[len(eS) - 1]

	print(np.linalg.norm(eDiff))

	plt.plot(craftPositions[:, 0], craftPositions[:, 1])
	plt.plot(sunPositions[:, 0], sunPositions[:, 1])
	plt.plot(planetPositions[:, 0], planetPositions[:, 1])
	plt.title("Bodies positions")
	plt.xlabel(f"X\n{outputString}")
	plt.ylabel("Y")

	plt.show()

main()