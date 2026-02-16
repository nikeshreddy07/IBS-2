MASS = {'G': 57, 'A': 71, 'S': 87, 'P': 97, 'V': 99, 'T': 101, 'C': 103,
        'I': 113, 'L': 113, 'N': 114, 'D': 115, 'K': 128, 'Q': 128, 
        'E': 129, 'M': 131, 'H': 137, 'F': 147, 'R': 156, 'Y': 163, 'W': 186}
def mass(peptide):
    return sum(MASS[aa] for aa in peptide)
def spectrum(peptide, cyclic=True):
    prefix = [0]
    for aa in peptide:
        prefix.append(prefix[-1] + MASS[aa])
    spec = [0]
    for i in range(len(peptide)):
        for j in range(i + 1, len(peptide) + 1):
            spec.append(prefix[j] - prefix[i])
            if cyclic and i > 0 and j < len(peptide):
                spec.append(prefix[-1] - (prefix[j] - prefix[i]))
    return sorted(spec)
def generate(target, current=""):
    if mass(current) == target:
        return [current]
    if mass(current) > target:
        return []
    peptides = []
    for aa in MASS:
        peptides.extend(generate(target, current + aa))
    return peptides
def brute_force(spec):
    target = max(spec)
    results = []
    for peptide in generate(target):
        if spectrum(peptide) == sorted(spec):
            results.append(peptide)
    return results
if __name__ == "__main__":
    spec = [0, 113, 128, 186, 241, 299, 314, 427]
    results = brute_force(spec)
    print(f"Found {len(results)} peptides")
    for p in results[:5]:
        print(f"  {p}")
    if len(results) > 5:
        print(f"  ... {len(results)-5} more")