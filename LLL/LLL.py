"""
Άσκηση 1: Υλοποίηση του αλγορίθμου LLL
=======================================

Υλοποίηση του αλγορίθμου LLL (Lenstra–Lenstra–Lovász) για ακέραια πλέγματα.

Είσοδος:
    * B     : n ακέραια διανύσματα (οι γραμμές ενός πίνακα) που αποτελούν βάση
              (ή γραμμικά ανεξάρτητο σύνολο) ενός πλέγματος.
    * delta : παράμετρος του αλγορίθμου, με 1/4 < delta <= 1.

Έξοδος:
    * Μια δ-LLL-ανηγμένη βάση του ίδιου πλέγματος.

Κρίσιμη απαίτηση της άσκησης:
    Οι υπολογισμοί γίνονται με ΑΚΡΙΒΗ ΑΡΙΘΜΗΤΙΚΗ (exact arithmetic), δηλαδή
    ΔΕΝ χρησιμοποιούνται αριθμοί κινητής υποδιαστολής (floating point).
    Για τον σκοπό αυτό χρησιμοποιείται η κλάση fractions.Fraction της Python,
    που αναπαριστά ρητούς αριθμούς ακριβώς ως πηλίκο δύο ακεραίων.
    Κανένας τελεστής "/" δεν εφαρμόζεται σε int/float: οι διαιρέσεις γίνονται
    πάντα ανάμεσα σε Fraction, και η στρογγυλοποίηση με ακέραιες πράξεις.

Ορισμός δ-LLL-ανηγμένης βάσης (b*_i = διανύσματα Gram–Schmidt):
    (1) Size-reduced:  |mu[i][j]| <= 1/2   για κάθε j < i
    (2) Συνθήκη Lovász: ||b*_k||^2 >= (delta - mu[k][k-1]^2) * ||b*_{k-1}||^2
                        για κάθε k = 1, ..., n-1
όπου mu[i][j] = <b_i, b*_j> / <b*_j, b*_j>.
"""

from fractions import Fraction


# ----------------------------------------------------------------------
# Βοηθητικές συναρτήσεις
# ----------------------------------------------------------------------

def dot(u, v):
    """Εσωτερικό γινόμενο <u, v> δύο διανυσμάτων.

    Αν τα στοιχεία είναι int ή Fraction, το αποτέλεσμα είναι ακριβές
    (int ή Fraction αντίστοιχα).
    """
    return sum(a * b for a, b in zip(u, v))


def round_frac(x):
    """Στρογγυλοποίηση ρητού x στον πλησιέστερο ακέραιο, χωρίς floating point.

    Υπολογίζει floor(x + 1/2) με καθαρά ακέραιες πράξεις:
        floor((2*p + q) / (2*q))   για x = p/q  (με q > 0).
    Ο τελεστής // σε ακεραίους της Python κάνει floor division, άρα το
    αποτέλεσμα είναι σωστό και για αρνητικούς αριθμούς.
    """
    return (2 * x.numerator + x.denominator) // (2 * x.denominator)


# ----------------------------------------------------------------------
# Gram–Schmidt (με exact arithmetic)
# ----------------------------------------------------------------------

def gram_schmidt(B):
    """Ορθογωνιοποίηση Gram–Schmidt ΧΩΡΙΣ κανονικοποίηση.

    Επιστρέφει (Bstar, mu), όπου:
        b*_0 = b_0
        b*_i = b_i - sum_{j<i} mu[i][j] * b*_j
        mu[i][j] = <b_i, b*_j> / <b*_j, b*_j>      (j < i)

    Δεν γίνεται κανονικοποίηση (δεν υπάρχουν τετραγωνικές ρίζες), ώστε όλα τα
    μεγέθη να παραμένουν ρητοί αριθμοί και η αριθμητική να είναι ακριβής.
    """
    n = len(B)
    Bstar = []
    mu = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        v = [Fraction(x) for x in B[i]]
        for j in range(i):
            # Το <b*_j, b*_j> είναι > 0 όταν τα b_i είναι γραμμικά ανεξάρτητα.
            mu[i][j] = Fraction(dot(B[i], Bstar[j])) / dot(Bstar[j], Bstar[j])
            v = [vk - mu[i][j] * bk for vk, bk in zip(v, Bstar[j])]
        Bstar.append(v)
    return Bstar, mu


# ----------------------------------------------------------------------
# Ο αλγόριθμος LLL
# ----------------------------------------------------------------------

def lll(B, delta=Fraction(3, 4)):
    """Αλγόριθμος LLL.

    Παράμετροι:
        B     : λίστα n ακέραιων διανυσμάτων (λίστες ακεραίων).
        delta : Fraction (ή int/str όπως "3/4") με 1/4 < delta <= 1.
                Αποφεύγεται η χρήση float, π.χ. 0.75, ώστε να μην υπεισέρχεται
                σφάλμα αναπαράστασης.

    Επιστρέφει νέα λίστα με τη δ-LLL-ανηγμένη βάση. Η είσοδος δεν τροποποιείται.

    Περιγραφή (k = δείκτης του διανύσματος που επεξεργαζόμαστε):
        1. Size reduction: για j = k-1, ..., 0 αφαιρούμε από το b_k το
           round(mu[k][j]) * b_j, ώστε |mu[k][j]| <= 1/2.
        2. Έλεγχος Lovász:
             - αν ισχύει, προχωράμε στο επόμενο διάνυσμα (k += 1),
             - αλλιώς ανταλλάσσουμε τα b_k και b_{k-1} και γυρνάμε ένα
               βήμα πίσω (k = max(k-1, 1)).
        3. Τερματισμός όταν k = n.
    Ο αλγόριθμος τερματίζει γιατί σε κάθε ανταλλαγή η ποσότητα
    prod_i ||b*_i||^(2(n-i)) μικραίνει κατά παράγοντα <= delta.

    Σημείωση: για απλότητα, μετά από κάθε αλλαγή του B ξαναϋπολογίζουμε
    ολόκληρο το Gram–Schmidt. Είναι πιο αργό από τις επιτόπιες ενημερώσεις
    των mu, αλλά προφανώς σωστό και αρκετό για την άσκηση.
    """
    delta = Fraction(delta)
    if not (Fraction(1, 4) < delta <= 1):
        raise ValueError("Το delta πρέπει να ικανοποιεί 1/4 < delta <= 1")

    B = [list(map(int, b)) for b in B]     # αντίγραφο, μόνο ακέραιοι
    n = len(B)
    Bstar, mu = gram_schmidt(B)

    k = 1
    while k < n:
        # Βήμα 1: size reduction του b_k ως προς τα b_{k-1}, ..., b_0.
        # Πάμε από το j = k-1 προς το 0, ώστε οι αλλαγές να μην χαλάνε
        # τα mu[k][l] με l > j που έχουν ήδη μειωθεί.
        for j in range(k - 1, -1, -1):
            q = round_frac(mu[k][j])
            if q != 0:
                B[k] = [bk - q * bj for bk, bj in zip(B[k], B[j])]
                Bstar, mu = gram_schmidt(B)

        # Βήμα 2: συνθήκη Lovász μεταξύ των b_{k-1} και b_k.
        lhs = dot(Bstar[k], Bstar[k])
        rhs = (delta - mu[k][k - 1] ** 2) * dot(Bstar[k - 1], Bstar[k - 1])
        if lhs >= rhs:
            k += 1                          # η συνθήκη ισχύει: συνεχίζουμε
        else:
            B[k], B[k - 1] = B[k - 1], B[k]  # ανταλλαγή και επιστροφή πίσω
            Bstar, mu = gram_schmidt(B)
            k = max(k - 1, 1)
    return B


def is_lll_reduced(B, delta=Fraction(3, 4)):
    """Επιστρέφει True αν η B είναι δ-LLL-ανηγμένη (και οι δύο συνθήκες)."""
    delta = Fraction(delta)
    Bstar, mu = gram_schmidt(B)
    n = len(B)
    # (1) size-reduced
    for i in range(n):
        for j in range(i):
            if abs(mu[i][j]) > Fraction(1, 2):
                return False
    # (2) συνθήκη Lovász
    for k in range(1, n):
        lhs = dot(Bstar[k], Bstar[k])
        rhs = (delta - mu[k][k - 1] ** 2) * dot(Bstar[k - 1], Bstar[k - 1])
        if lhs < rhs:
            return False
    return True


# ----------------------------------------------------------------------
# Σύγκριση με το SageMath
# ----------------------------------------------------------------------

def compare_with_sage(B, delta=Fraction(3, 4)):
    """Σύγκριση της βάσης που βγάζει η υλοποίησή μας με αυτή του SageMath.

    Τρέχει ΜΟΝΟ μέσα σε περιβάλλον Sage (π.χ. `sage lll.py`), γιατί εισάγει το
    sage.all. Η LLL-ανηγμένη βάση δεν είναι μοναδική, οπότε εκτός από την
    ισότητα των βάσεων ελέγχουμε και ότι παράγουν το ίδιο πλέγμα
    (ίδια echelon form) και συγκρίνουμε τα μήκη των διανυσμάτων.
    """
    from sage.all import matrix, ZZ, QQ  # noqa: WPS433 (εισαγωγή μόνο στο Sage)

    mine = lll(B, delta)
    sage_B = matrix(ZZ, B).LLL(delta=QQ(delta))
    sage_rows = [list(map(int, row)) for row in sage_B.rows()]

    same_basis = (mine == sage_rows)
    same_lattice = (matrix(ZZ, mine).echelon_form() == matrix(ZZ, B).echelon_form())
    norms_mine = sorted(dot(v, v) for v in mine)
    norms_sage = sorted(dot(v, v) for v in sage_rows)

    print("Δική μας βάση      :", mine)
    print("Βάση SageMath      :", sage_rows)
    print("Ίδιες βάσεις       :", same_basis)
    print("Ίδιο πλέγμα        :", same_lattice)
    print("Τετράγωνα μηκών μας:", norms_mine)
    print("Τετράγωνα μηκών Sage:", norms_sage)
    return same_basis, same_lattice


# ----------------------------------------------------------------------
# Παράδειγμα εκτέλεσης
# ----------------------------------------------------------------------

if __name__ == "__main__":
    B = [
        [1, 0, 0, 1345],
        [0, 1, 0, 35],
        [0, 0, 1, 154],
    ]
    delta = Fraction(3, 4)

    reduced = lll(B, delta)
    print("Αρχική βάση:")
    for b in B:
        print("  ", b)
    print("LLL-ανηγμένη βάση (δική μας υλοποίηση):")
    for b in reduced:
        print("  ", b)
    print("Είναι LLL-ανηγμένη;", is_lll_reduced(reduced, delta))

   