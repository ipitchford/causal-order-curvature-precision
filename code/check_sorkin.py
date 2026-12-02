"""Evaluate Sorkin's flat, fixed-count benchmark (2007 preprint, pp. 12–13)."""
from math import comb, sqrt


def benchmark(count, retention, volume):
    fine_density = count / volume
    coarse_density = retention * fine_density
    score_sum = score_square_sum = mean = variance = 0.
    for rank in range(count):
        q = 1-retention
        score = q**rank
        if rank >= 1:
            score -= 2*rank*retention*q**(rank-1)
        if rank >= 2:
            score += comb(rank, 2)*retention**2*q**(rank-2)
        score_sum += score
        score_square_sum += score**2
        mean_at_rank = score_sum/(rank+1)
        mean += mean_at_rank
        variance += score_square_sum/(rank+1)-mean_at_rank**2
    scale = 4*coarse_density*retention
    return -2*coarse_density+scale*mean, scale*sqrt(variance)


if __name__ == "__main__":
    # Minkowski volume of the interval (t,x)=(-1,0) to (1,0) is 2.
    for number in (512, 1024, 2048, 4096, 8192):
        p = 8/number  # fixes K=4 and KV=8
        mean, sd = benchmark(number, p, 2)
        print(f"N={number:4d}  p={p:.9f}  E(B1)={mean:.9f}  SD(B1)={sd:.9f}")
