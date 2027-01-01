'''
The tail volume ratio and its two inverses (any units, no aircraft).

    V_H = S_H l_H / (S c)      horizontal tail: c = mean aerodynamic chord of the wing
    V_V = S_V l_V / (S b)      vertical tail:   b = span of the wing

l is the distance from the quarter chord of the wing (textbook tables) or from the CG (Nelson)
to the quarter chord of the tail. With several tail surfaces S l is the sum over them.

    volume(S_t, arm, S, length)       V
    tail_area(V, arm, S, length)      S_t
    tail_arm(V, S_t, S, length)       l
'''


def volume(S_t, arm, S, length):
    return S_t * arm / (S * length)


def tail_area(V, arm, S, length):
    if not arm > 0:
        raise ValueError('Resizing: the tail must lie behind the point its arm is measured from')
    return V * S * length / arm


def tail_arm(V, S_t, S, length):
    return V * S * length / S_t
