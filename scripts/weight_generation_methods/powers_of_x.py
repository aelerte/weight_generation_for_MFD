def powers_of_x(x: float, k: int):
    weights = []
    for i in (range(k)):
        for j in (range(i)):
            weights.append(pow(x, i) + pow(x,j))
    return weights