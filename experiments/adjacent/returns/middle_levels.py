"""Verify an odd position and four strict drops at one depth, with integer arithmetic."""
from partners import a, check_partner

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify the assertions.")
    X, K, i = 1 << 22, 4194398, 10337138
    others = [10189836, 10648530, 11027190, 10381266]
    W = 7645536
    levels = check_partner(X, K, i, others, W)
    assert levels == [(4, 3, 6), (5, 4, 7), (6, 5, 8), (8, 6, 10)]
    print(f"K={K} W={W} odd position={i-1-K} half-totient={a(i-1-K)}")
    for j, triple in zip(others, levels):
        print(f"center={j} even position={j-1-K} half-totient={a(j-1-K)} "
              f"increment={a(i)-a(j)} levels={triple}")
