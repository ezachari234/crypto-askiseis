"""
Άσκηση: Διακριτός λογάριθμος σε ελλειπτική καμπύλη (Shanks / Baby-step Giant-step)

Σώμα F_p με p = 18922870297, καμπύλη E: y^2 = x^3 - 7 (a = 0, b = -7),
σημεία P = (2, -1) και Q = (2757291037, 12673616556).
Ζητείται k >= 0 με Q = k*P.

Όλες οι πράξεις γίνονται με ακέραιους (exact), χωρίς εξωτερικές βιβλιοθήκες.
Το σημείο στο άπειρο O αναπαρίσταται με None.
"""

from math import isqrt

p = 18922870297
a, b = 0, -7
P = (2, -1)
Q = (2757291037, 12673616556)


# ----------------------------------------------------------------------
# Αριθμητική στην ελλειπτική καμπύλη (affine συντεταγμένες)
# ----------------------------------------------------------------------

def on_curve(R):
    """Ελέγχει αν το R ανήκει στην E(F_p): y^2 = x^3 + a x + b (mod p)."""
    if R is None:
        return True
    x, y = R
    return (y * y - (x ** 3 + a * x + b)) % p == 0


def neg(R):
    """Αντίθετο σημείο: -(x, y) = (x, -y)."""
    return None if R is None else (R[0], (-R[1]) % p)


def add(R, S):
    """Πρόσθεση σημείων με τον νόμο της χορδής-εφαπτομένης."""
    if R is None:
        return S
    if S is None:
        return R
    x1, y1 = R
    x2, y2 = S
    if x1 == x2 and (y1 + y2) % p == 0:       # R = -S  (και διπλασιασμός y = 0)
        return None
    if R == S:
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def mul(k, R):
    """Πολλαπλασιασμός k*R με double-and-add (k >= 0)."""
    result, addend = None, R
    while k:
        if k & 1:
            result = add(result, addend)
        addend = add(addend, addend)
        k >>= 1
    return result


# ----------------------------------------------------------------------
# Baby-step Giant-step (Shanks)
# ----------------------------------------------------------------------

def bsgs(P, Q, N):
    """Βρίσκει k με Q = k*P και 0 <= k < N, αν υπάρχει (αλλιώς None).

    Επιλέγουμε m = ceil(sqrt(N)) και γράφουμε k = i*m + j με 0 <= j < m:
        Q - i*(m*P) = j*P.
    Baby steps : αποθηκεύουμε j*P -> j για j = 0..m-1 (πίνακας κατακερματισμού).
    Giant steps: για i = 0..m-1 υπολογίζουμε Q - i*(m*P) και ψάχνουμε στον πίνακα.
    Πολυπλοκότητα O(sqrt(N)) πράξεις και μνήμη.
    """
    m = isqrt(N - 1) + 1 if N > 1 else 1      # m = ceil(sqrt(N))

    baby = {}
    R = None                                   # j*P, ξεκινά από O
    for j in range(m):
        baby.setdefault(R, j)                  # κρατάμε το μικρότερο j
        R = add(R, P)

    giant_step = neg(mul(m, P))                # -m*P
    G = Q
    for i in range(m):
        if G in baby:
            return i * m + baby[G]
        G = add(G, giant_step)
    return None


if __name__ == "__main__":
    # --- Ζητούμενο 1: τα P, Q ανήκουν στην E(F_p) ---
    print("P ∈ E(F_p):", on_curve(P))
    print("Q ∈ E(F_p):", on_curve(Q))

    # --- Ζητούμενο 2: Shanks ---
    # Φράγμα για την τάξη του P: από το θεώρημα του Hasse, #E(F_p) <= p + 1 + 2*sqrt(p),
    # και η τάξη του P διαιρεί το #E(F_p). Άρα k < N := p + 1 + 2*sqrt(p) + 1.
    N = p + 1 + 2 * isqrt(p) + 2
    k = bsgs(P, Q, N)
    print("k =", k)

    # --- Ζητούμενο 3: επαλήθευση ---
    print("k*P =", mul(k, P))
    print("Q   =", Q)
    print("k*P == Q:", mul(k, P) == Q)