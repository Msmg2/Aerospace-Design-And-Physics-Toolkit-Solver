'''
Names of the design-mode rotor models. Register a new model here, and add its
branch to Design in DesignMode.py.

DESIGN_MODELS  model key -> name shown to the user (Main.py, the GUI and the
               printout read it)

It has a file of its own because Design (DesignMode.py) and the printout
(DesignResults.py) both need it, and DesignMode.py imports the models, which
import DesignResults.py: with the list in either of them the two would import
each other.
'''


# ------------------------------------------------------------------------------
# Design mode (axial flow)
# ------------------------------------------------------------------------------
DESIGN_MODELS = {'uniform': 'Uniform inflow (BET + momentum)',
                 'bemt': 'BEMT (momentum)',
                 'bemt_tip': 'BEMT + Prandtl tip loss',
                 'momentum': 'Momentum + profile power',
                 'wip': 'Work in progress (runs momentum for now)'}
