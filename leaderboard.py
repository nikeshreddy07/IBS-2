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
def score(peptide, exp_spectrum, cyclic=False):
    theo = spectrum(peptide, cyclic)
    exp = exp_spectrum.copy()
    count = 0
    for m in theo:
        if m in exp:
            count += 1
            exp.remove(m)
    return count
def expand(peptides):
    if not peptides:
        return list(MASS.keys())
    return [p + aa for p in peptides for aa in MASS]
def trim(peptides, spec, n):
    if len(peptides) <= n:
        return peptides
    scores = [(score(p, spec), p) for p in peptides]
    scores.sort(reverse=True)
    cutoff = scores[n-1][0]
    return [p for s, p in scores if s >= cutoff][:n+10]
def leaderboard(spec, n=10):
    target = max(spec)
    board = ['']
    leader = ''
    best_score = 0
    while board:
        board = expand(board)
        consistent = []
        for p in board:
            if mass(p) == target:
                s = score(p, spec, cyclic=True)
                if s > best_score:
                    leader = p
                    best_score = s
            elif mass(p) < target:
                if score(p, spec) > 0:
                    consistent.append(p)
        board = trim(consistent, spec, n)
    return leader, best_score
if __name__ == "__main__":
    spec = [0, 113, 128, 186, 241, 299, 314, 427]
    peptide, sc = leaderboard(spec, n=10)
    print(f"Best peptide: {peptide}")
    print(f"Score: {sc}/{len(spec)}")
    print(f"Mass: {mass(peptide)}")