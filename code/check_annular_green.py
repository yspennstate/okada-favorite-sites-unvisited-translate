"""Check the several-offset Green coefficient in finite lattice squares."""
import math


def trace_green(radius, locations):
    """Green matrix on the midline of the square with boundary at +/-radius."""
    size = len(locations)
    matrix = [[0.0] * size for _ in range(size)]
    for k in range(1, 2 * radius):
        angle = k * (math.pi / (2 * radius))
        theta = 2 * math.asinh(math.sin(angle / 2))
        weight = (2 / radius) * math.tanh(radius * theta) / math.sinh(theta)
        waves = [math.sin((radius + x) * angle) for x in locations]
        for i in range(size):
            for j in range(size):
                matrix[i][j] += weight * waves[i] * waves[j]
    return matrix


def killed_diagonal(matrix):
    # Eliminate the trap coordinates from the symmetric positive definite matrix.
    for k in reversed(range(1, len(matrix))):
        for i in range(k):
            for j in range(k):
                matrix[i][j] -= matrix[i][k] * matrix[k][j] / matrix[k][k]
    return matrix[0][0]


def direct(radius, traps):
    """Solve the original five-point Dirichlet equations by Gauss-Seidel."""
    side = 2 * radius + 1
    values = [[0.0] * side for _ in range(side)]
    sites = [(y, x) for y in range(1, side - 1) for x in range(1, side - 1)
             if y != radius or x - radius not in traps]
    for _ in range(20000):
        err = 0
        for y, x in sites:
            new = (values[y-1][x] + values[y+1][x] +
                   values[y][x-1] + values[y][x+1]) / 4
            new += (x == radius and y == radius)
            err = max(err, abs(new - values[y][x]))
            values[y][x] = new
        if err < 2e-15:
            return values[radius][radius]
    raise RuntimeError("Dirichlet iteration did not converge")


def main():
    for radius in (6, 8, 12):
        for traps in ([2], [-3, 2], [-4, 1, 3]):
            mode = killed_diagonal(trace_green(radius, [0, *traps]))
            assert abs(mode - direct(radius, traps)) < 1e-11
    print("Nine killed Green values agree with direct lattice Dirichlet iteration to 1e-11.")
    print("beta  m  radius  pi*g/log(n)  predicted_limit    n = radius^2")
    beta = 0.25
    rho = 1 - 2 * beta
    for m in (1, 2):
        limit = 1 - m * rho**2 / (1 + (m - 1) * rho)
        for radius in (64, 1024, 16384, 262144):
            offset = round(radius ** (2 * beta))
            traps = [offset] if m == 1 else [-offset, offset]
            value = killed_diagonal(trace_green(radius, [0, *traps]))
            ratio = math.pi * value / (2 * math.log(radius))
            print(f"{beta:.2f}  {m}  {radius:6}  {ratio:.8f}       {limit:.8f}")


if __name__ == "__main__":
    main()
