"""
Τεστ για την υλοποίηση του LLL (lll.py).

Τι ελέγχει για κάθε είσοδο:
  1. Το αποτέλεσμα είναι δ-LLL-ανηγμένο (size reduction + συνθήκη Lovász).
  2. Η νέα βάση παράγει το ΙΔΙΟ πλέγμα με την αρχική: υπάρχει ακέραιος πίνακας
     X με det(X) = ±1 τέτοιος ώστε  B_new = X * B_old.
  3. Εκτυπώνει έτοιμο κώδικα Sage, για επικόλληση στο SageMathCell
     (https://sagecell.sagemath.org), ώστε να συγκριθεί με το B.LLL(delta=...).

Εκτέλεση:   python3 test_lll.py
"""

import random
from fractions import Fraction

from LLL import lll, is_lll_reduced, dot


# ----------------------------------------------------------------------
# Έλεγχος ότι δύο βάσεις παράγουν το ίδιο πλέγμα (exact arithmetic)
# ----------------------------------------------------------------------

def solve_exact(A, b):
    """Λύνει το γραμμικό σύστημα A x = b με Fraction (απαλοιφή Gauss–Jordan)."""
    n = len(A)
    M = [[Fraction(x) for x in row] + [Fraction(bi)] for row, bi in zip(A, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        M[c] = [x / M[c][c] for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def det_exact(A):
    """Ορίζουσα τετραγωνικού πίνακα με Fraction."""
    n = len(A)
    M = [[Fraction(x) for x in row] for row in A]
    d = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return Fraction(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return d


def same_lattice(B_old, B_new):
    """True αν οι δύο βάσεις (ίδιου πλήθους ανεξάρτητων διανυσμάτων)
    παράγουν το ίδιο πλέγμα.

    Λύνουμε  B_new = X * B_old  μέσω των κανονικών εξισώσεων
        X * (B_old B_old^T) = B_new B_old^T,
    και ελέγχουμε ότι ο X είναι ακέραιος με det(X) = ±1 (μοναδιαιός).
    """
    n = len(B_old)
    G = [[dot(u, v) for v in B_old] for u in B_old]           # Gram matrix
    R = [[dot(u, v) for v in B_old] for u in B_new]           # B_new B_old^T
    # X * G = R  <=>  G^T X^T = R^T  (G συμμετρικός)
    X = []
    for i in range(n):
        X.append(solve_exact(G, R[i]))
    all_int = all(x.denominator == 1 for row in X for x in row)
    return all_int and abs(det_exact(X)) == 1


# ----------------------------------------------------------------------
# Περιπτώσεις ελέγχου
# ----------------------------------------------------------------------

def make_tests():
    random.seed(2026)              # σταθερό seed: επαναλήψιμα τεστ
    tests = [
        # (όνομα, βάση, delta)
        ("Παράδειγμα άσκησης",
         [[1, 0, 0, 1345], [0, 1, 0, 35], [0, 0, 1, 154]], Fraction(3, 4)),
        ("Ίδια βάση, delta = 0.99",
         [[1, 0, 0, 1345], [0, 1, 0, 35], [0, 0, 1, 154]], Fraction(99, 100)),
        ("2D πλέγμα",
         [[1, 1], [0, 3]], Fraction(3, 4)),
        ("Κακή βάση Z^2",
         [[1, 0], [1000, 1]], Fraction(3, 4)),
        ("Knapsack-τύπου 4x4",
         [[1, 0, 0, 0, 7213], [0, 1, 0, 0, 913],
          [0, 0, 1, 0, 4477], [0, 0, 0, 1, 2399]], Fraction(3, 4)),
    ]
    for t in range(3):
        n = random.choice([3, 4, 5])
        while True:
            B = [[random.randint(-50, 50) for _ in range(n)] for _ in range(n)]
            if det_exact(B) != 0:      # ανεξάρτητα διανύσματα
                break
        tests.append((f"Τυχαίο {n}x{n} #{t + 1}", B, Fraction(3, 4)))
    return tests


def sage_snippet(B, delta):
    """Επιστρέφει κώδικα Sage για επικόλληση στο SageMathCell."""
    return f"matrix(ZZ, {B}).LLL(delta={delta.numerator}/{delta.denominator})"


def main():
    all_ok = True
    for name, B, delta in make_tests():
        R = lll(B, delta)
        ok_red = is_lll_reduced(R, delta)
        ok_lat = same_lattice(B, R)
        all_ok &= ok_red and ok_lat

        print("=" * 60)
        print(f"{name}   (delta = {delta})")
        print("Είσοδος :", B)
        print("Έξοδος  :", R)
        print("  LLL-ανηγμένη :", ok_red)
        print("  ίδιο πλέγμα  :", ok_lat)
        print("Sage    :", sage_snippet(B, delta))

    print("=" * 60)
    print("ΟΛΑ ΤΑ ΤΕΣΤ ΠΕΡΑΣΑΝ" if all_ok else "ΥΠΑΡΧΕΙ ΑΣΤΟΧΙΑ")


if __name__ == "__main__":
    main()