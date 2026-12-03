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

	mu = 3e-6
	rH = (mu / 3)**(1/3)
	xL2 = 1 - mu + rH
	r = np.array([xL2  + 0.0005, 0])
	rm1 = np.array([1 + r[0] - (1 - mu), 0])
	rm2 = np.array([r[0] - (1 - mu), 0])

	CL2 = xL2**2 + 2 * ((1 - mu) / np.linalg.norm(rm1) + mu / np.linalg.norm(rm2))
	C0 = CL2 - 10**-5
	v = np.sqrt(np.linalg.norm(r)**2 + 2 * ((1 - mu) / np.linalg.norm(rm1) + mu / np.linalg.norm(rm2)) - C0)

	inc = 11

	angle = np.deg2rad(22.5 * inc)

	craft = Craft()
	craft.pos = r
	craft.vel = np.array([v * np.cos(angle), v * np.sin(angle)]) + np.array([-r[1], r[0]])
	craft.acc = np.array([0.0, 0.0])

	body1 = Body()
	body1.pos = np.array([-mu, 0])
	body1.phase = np.pi
	body1.mass = 1.0 - mu

	body2 = Body()
	body2.pos = np.array([1 - mu, 0])
	body2.phase = 0.0
	body2.mass = mu

	bodies = [body1, body2]

	steps = 20000 * 2
	orbits = 1
	dt = 2 * np.pi / steps

	craftPositions = []

	body1Positions = []
	body2Positions = []

	craftPositionsR = []

	body1PositionsR = []
	body2PositionsR = []

	jacobi = []
	theta = []
	orbitCount = 0

	time = []

	rotatingFrame = True
	inside = False
	outside = False
	crashed = False

	earthR = 6378 / 149597870
	outputString = str("")

	fig1, ax1 = plt.subplots()
	fig2, ax2 = plt.subplots()
	fig3, ax3 = plt.subplots()

	for i in range(int(steps * orbits)):
		phase = (i / steps) * 2 * np.pi

		craftPositions.append(craft.pos)

		body1Positions.append(body1.pos)
		body2Positions.append(body2.pos)

		matrix = np.array([[np.cos(phase),  np.sin(phase)], 
							[-np.sin(phase), np.cos(phase)]])

		craftPositionsR.append(matrix.dot(craft.pos))
		body1PositionsR.append(matrix.dot(body1.pos))
		body2PositionsR.append(matrix.dot(body2.pos))

		craftPosR = craftPositionsR[i]
		craftPosR2 = craftPosR[0]**2 + craftPosR[1]**2

		craftVelR = matrix.dot(craft.vel - np.array([-craft.pos[1], craft.pos[0]]))
		craftVelR2 = craftVelR[0]**2 + craftVelR[1]**2

		r1Vec = craft.pos - body1.pos
		r1 = np.sqrt(r1Vec[0]**2 + r1Vec[1]**2)

		r2Vec = craft.pos - body2.pos
		r2 = np.sqrt(r2Vec[0]**2 + r2Vec[1]**2)

		U = -0.5 * craftPosR2 - (1 - mu)/r1 - mu/r2
		C = 0.5 * craftVelR2 + U

		jacobi.append(C0 - C)

		adjustedPos = craftPosR - body2PositionsR[i]
		thet = np.atan2(adjustedPos[1], adjustedPos[0])

		if thet < 0:
			theta.append(2 * np.pi + thet)
		else:
			theta.append(thet)

		yr = (phase + dt) / (2 * np.pi)
		time.append(yr)

		distance = np.linalg.norm(adjustedPos)

		if not crashed and distance < earthR:
			outputString += str(f"Impact at: {yr:3g} yr\n")
			crashed = True

		if not inside and distance < rH:
			outputString = str(f"Entered earth orbit at: {yr:3g} yr\n")
			inside = True

		if distance < rH and i >= 1 and (theta[i] - theta[i - 1]) < 0:
			orbitCount += 1

		if distance > rH and inside and not outside :
			outputString += str(f"Left earth orbit at: {yr:3g} yr at ")
			if craftPosR[0] > 1:
				outputString += str("L2\n")
			else:
				outputString += str("L1\n")

			outputString += str(f"Orbits: {orbitCount:3g}")

			outside = True

		Leapfrog(craft, bodies, phase, dt)

	if not rotatingFrame:
		ax1.plot(*zip(*craftPositions))
		ax1.plot(*zip(*body1Positions))
		ax1.plot(*zip(*body2Positions))
	else:
		ax1.plot(*zip(*craftPositionsR))
		ax1.plot(*zip(*body1PositionsR), marker='o', linestyle='None', color='yellow')
		ax1.plot(*zip(*body2PositionsR), marker='o', linestyle='None', color='blue')
	
	print(outputString)

	plotSize = rH * 2
	ax1.set_title("Bodies positions")
	ax1.set_xlabel(f"X\n{outputString}")
	ax1.set_ylabel("Y")
	hillCircle = plt.Circle(body2PositionsR[0], rH, color='r')
	earthCircle = plt.Circle(body2PositionsR[0], earthR, color='g')
	ax1.add_patch(hillCircle)
	ax1.add_patch(earthCircle)
	ax1.axis([1 - plotSize, 1 + plotSize, -plotSize, plotSize])
	ax1.set_box_aspect(1)
	fig1.tight_layout()
	# fig1.savefig(f"Plot{inc * 45}°-1", dpi=600)

	ax2.plot(time, jacobi)
	ax2.set_title("Jacobi integral error over time")
	ax2.set_xlabel("Time in yr")
	ax2.set_ylabel("Jacobi integral error")
	fig2.tight_layout()
	# fig2.savefig(f"Plot{inc * 45}°-2", dpi=600)

	ax3.set_title("Theta of craft over time")
	ax3.set_xlabel("Time in yr")
	ax3.set_ylabel("Theta")
	ax3.plot(time, theta)
	fig3.tight_layout()
	# fig3.savefig(f"Plot{inc * 45}°-3", dpi=600)

	plt.show()
	plt.close(fig1)
	plt.close(fig2)
	plt.close(fig3)


main()