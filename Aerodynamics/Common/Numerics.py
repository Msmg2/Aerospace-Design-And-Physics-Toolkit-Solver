'''
Numerical helpers shared by the Aerodynamics folder.

_trapz : the trapezoid rule that works with every NumPy version. Before the
         split, Aerodynamics.py, BEM.py and RotorWake.py each had their own
         copy of this line; now every file imports it from here.
'''
import numpy as np


_trapz = getattr(np, "trapezoid", None) or np.trapz   # np.trapz was removed in NumPy 2.4
