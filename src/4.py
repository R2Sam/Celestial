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

def main():

	δ = 0.003
	φ0 = np.deg2rad(180)
	mu = 10**-4
	r0 = 1 + δ
	r0Vec = np.array([np.cos(φ0), np.sin(φ0)]) * r0
	rm1 = np.array([-mu, 0])

	craft = Craft()
	craft.pos = rm1 + r0Vec
	craft.vel = np.array([-np.sin(φ0),np.cos(φ0)]) * r0 * (r0**(-3/2) - 1) + np.array([-craft.pos[1], craft.pos[0]])
	craft.acc = np.array([0.0, 0.0])

	body1 = Body()
	body1.pos = rm1
	body1.phase = np.pi
	body1.mass = 1.0 - mu

	body2 = Body()
	body2.pos = np.array([1 - mu, 0])
	body2.phase = 0.0
	body2.mass = mu

	bodies = [body1, body2]

	steps = 500
	orbits = 400
	dt = 2 * np.pi / steps

	craftPositions = []

	body1Positions = []
	body2Positions = []

	craftPositionsR = []

	body1PositionsR = []
	body2PositionsR = []

	jacobi = []
	theta = []

	time = []

	rotatingFrame = True

	for i in range(int(steps * orbits)):
		phase = (i / steps) * 2 * np.pi

		Leapfrog(craft, bodies, phase, dt)

		craftPositions.append(craft.pos)

		body1Positions.append(body1.pos)
		body2Positions.append(body2.pos)

		matrix = np.array([[np.cos(phase + dt),  np.sin(phase + dt)], 
			    			[-np.sin(phase + dt), np.cos(phase + dt)]])

		if rotatingFrame:

			craftPositionsR.append(matrix.dot(craft.pos))
			body1PositionsR.append(matrix.dot(body1.pos))
			body2PositionsR.append(matrix.dot(body2.pos))

		craftPosR = matrix.dot(craft.pos)
		craftPosR2 = craftPosR[0]**2 + craftPosR[1]**2

		craftVelR = matrix.dot(craft.vel - np.array([-craft.pos[1], craft.pos[0]]))
		craftVelR2 = craftVelR[0]**2 + craftVelR[1]**2

		r1Vec = craft.pos - body1.pos
		r1 = np.sqrt(r1Vec[0]**2 + r1Vec[1]**2)

		r2Vec = craft.pos - body2.pos
		r2 = np.sqrt(r2Vec[0]**2 + r2Vec[1]**2)

		U = -0.5 * craftPosR2 - (1 - mu)/r1 - mu/r2
		C = 0.5 * craftVelR2 + U

		jacobi.append(C)

		adjustedPos = craftPosR - np.array([1 - mu, 0])
		theta.append(np.arctan2(adjustedPos[1], adjustedPos[0]))

		time.append(phase + dt)

	if not rotatingFrame:
		plt.plot(*zip(*craftPositions))
		plt.plot(*zip(*body1Positions))
		plt.plot(*zip(*body2Positions))
	else:
		plt.plot(*zip(*craftPositionsR))
		plt.plot(*zip(*body1PositionsR), marker='o', linestyle='None', color='yellow')
		plt.plot(*zip(*body2PositionsR), marker='o', linestyle='None', color='blue')
	
	plt.title("Bodies positions")
	plt.xlabel("X")
	plt.ylabel("Y")
	plt.axis([-1.1, 1.1, -1.1, 1.1])
	plt.show()

	plt.plot(time, jacobi)
	plt.title("Jacobi integral over time")
	plt.xlabel("Time in 2π per orbit")
	plt.ylabel("Jacobi integral")
	plt.axis([0, orbits * 2 * np.pi, -5, 0])
	plt.show()

	plt.title("Theta of craft over time")
	plt.xlabel("Time in 2π per orbit")
	plt.ylabel("Theta")
	plt.plot(time, theta)
	# plt.axis([0, orbits * 2 * np.pi, 1, 3])
	plt.show()

main()