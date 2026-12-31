MOD = 10**9 + 7

def solve(n):
    inv = [0] * (n + 1)
    inv[1] = 1
    for i in range(2, n + 1):
        inv[i] = MOD - (MOD // i) * inv[MOD % i] % MOD

    H = [0] * (n + 1)
    for i in range(1, n + 1):
        H[i] = (H[i - 1] + inv[i]) % MOD

    beta = H[n // 2] * inv[2] % MOD * inv[n] % MOD * inv[n - 1] % MOD

    m_max = n // 2
    F = [0] * (m_max + 1)
    for m in range(2, m_max + 1):
        F[m] = (F[m - 1] + 2 * H[m - 1] % MOD * inv[m]) % MOD

    phi = list(range(m_max + 1))
    for i in range(2, m_max + 1):
        if phi[i] == i:
            for j in range(i, m_max + 1, i):
                phi[j] -= phi[j] // i

    S = sum(phi[d] * inv[d] % MOD * inv[d] % MOD * F[n // d] % MOD for d in range(1, m_max + 1)) % MOD
    alpha = (n - H[n] + S) % MOD * inv[n] % MOD * inv[n - 1] % MOD

    p_fix = H[n] * inv[n] % MOD
    gamma = ((1 - p_fix) * inv[n - 1] - beta) % MOD
    p5 = (1 + alpha - beta - 2 * p_fix - 2 * gamma) % MOD

    A = (beta + (p_fix - alpha) * (n - 1) % MOD * inv[n - 2] + gamma * (n - 3) % MOD * inv[n - 2] + p5 * inv[2]) % MOD
    B = (gamma - (p_fix - alpha)) * inv[n - 2] % MOD

    fact = 1
    sum1 = sum2 = 0
    for m in range(1, n):
        fact = fact * m % MOD
        sum1 = (sum1 + fact * m) % MOD
        sum2 = (sum2 + fact * m % MOD * (m + 1) % MOD * inv[2]) % MOD
    fact_n = fact * n % MOD

    exp_rank = (1 + A * sum1 + B * sum2) % MOD
    return fact_n * fact_n % MOD * exp_rank % MOD

print(solve(10**6))
