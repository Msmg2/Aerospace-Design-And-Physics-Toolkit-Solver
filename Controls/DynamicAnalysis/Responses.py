'''
Time responses of a linear model dx/dt = A x + B u.

The model is advanced with the exact zero-order-hold step
    x[k+1] = Phi x[k] + Gamma u[k],   [Phi Gamma; 0 I] = expm([A B; 0 0] dt)
so steps and pulses (inputs constant between samples) and free responses are
exact at the sample times. expm: scaling and squaring with a Taylor series
(the matrices are 4x4 to 6x6).

expm(M), zoh(A, B, dt), simulate(A, B, x0, U, dt)
response(A, B, kind, index, amplitude, t_end, n, duration)
    kind 'initial' (state index starts at amplitude), 'step' or 'pulse'
    (control index at amplitude, for duration seconds); returns dict(t, x)

Overview in AircraftStability.py.
'''
import numpy as np


def expm(M):
    '''matrix exponential by scaling and squaring (Taylor series to order 20)'''
    M = np.asarray(M, dtype=float)
    n = M.shape[0]
    norm = float(np.max(np.sum(np.abs(M), axis=1))) if n else 0.0
    s = max(0, int(np.ceil(np.log2(norm))) + 1) if norm > 0 else 0
    X = M / 2.0 ** s
    E, term = np.eye(n), np.eye(n)
    for k in range(1, 21):
        term = term @ X / k
        E = E + term
    for _ in range(s):
        E = E @ E
    return E


def zoh(A, B, dt):
    '''(Phi, Gamma) of the zero-order-hold discretisation with the step dt [s]'''
    n, m = B.shape
    big = np.zeros((n + m, n + m))
    big[:n, :n], big[:n, n:] = A, B
    E = expm(big * dt)
    return E[:n, :n], E[:n, n:]


def simulate(A, B, x0, U, dt):
    '''states at every sample, (len(U) + 1, n), from x0 with the inputs U (len, m) held over each step'''
    Phi, Gamma = zoh(np.asarray(A, float), np.asarray(B, float), dt)
    X = np.zeros((len(U) + 1, len(x0)))
    X[0] = x0
    for k, u in enumerate(U):
        X[k + 1] = Phi @ X[k] + Gamma @ u
    return X


def response(A, B, kind, index, amplitude, t_end, n=600, duration=1.0):
    '''
    One standard response: kind 'initial' (state index starts at amplitude,
    no input), 'step' (control index at amplitude from t = 0) or 'pulse'
    (control index at amplitude for duration [s], then 0). dict(t, x).
    '''
    A, B = np.asarray(A, float), np.asarray(B, float)
    t = np.linspace(0.0, t_end, n + 1)
    dt = t[1] - t[0]
    x0 = np.zeros(A.shape[0])
    U = np.zeros((n, B.shape[1]))
    if kind == 'initial':
        x0[index] = amplitude
    elif kind == 'step':
        U[:, index] = amplitude
    elif kind == 'pulse':
        U[t[:-1] < duration - 1e-12, index] = amplitude
    else:
        raise ValueError('response kind must be initial, step or pulse')
    return dict(t=t, x=simulate(A, B, x0, U, dt))
