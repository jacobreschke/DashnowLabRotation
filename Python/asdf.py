
e1 = 99
e2 = 103
e3 = 94
q = 100
f = 0
hw = 99

scores = [e1, e2, e3, q, f, hw]
total = 0

for val in scores:
    total += val
    print(val)


minimum_final = 90 * len(scores) - sum([e1, e2, e3, q, hw])
print(f"Minimum final grade allowed = {minimum_final}")