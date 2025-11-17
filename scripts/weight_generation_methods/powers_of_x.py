def powers_of_x(x: float, k: int):
    weights = []
    for i in (range(k)):
        weights.append(pow(x, i))
    return weights