import numpy as np

'''
What are the models that we will implement
I want to calculate reversal pressure of the wing like bodies.
i) Simple first order calculation for a single unifrom door like blade
ii) Segmented for more reliable accuracy, though the effectiveness of each segment is to be added up
    and divided by the intended effect.
iii) Flutter I need to find flutter, this is necessary for structural reasons. 
iv) Now in order to model these modes, I need to take the current design parameters and use it to calculate
    the effective Spring constants, then I can use first order methods to calculate the remaining parameters
    Including divergence speed/pressure etc.
v) Witherstorm function (joke)
'''

def FirstOrderDoor(Lambda, Kr,Ktheta,Kphi,q,U,c,b,alpha,eps,q,xcg,theta,alpha,b,Clalpha):
    '''
    While I want CG to be calculated, lets implement the one without it for now
    '''
    Qdbar = Ktheta/(e*(1-b/e * Ktheta/Kphi*np.tan(Lambda)/2))
    qD = Qdbar / ((np.cos(Lambda)**2 * c * b * Clalpha))
    Qbar = q * (np.cos(Lambda))**2 * c * b * Clalpha
    eta  = 1/(1-Qbar/Qdbar)
    VD = U * np.sqrt(Qdbar/Qbar)

    return qR,qD,VR,VD, eta

def Segmented():
    '''
    This needs arrays for inputs and needs loops over n (number of segments)
    We need to calculate eigen values of nxn matrix
    Now how the hell do I even begin, I need to calculate divergence pressure by calculating the denominator of the eigen values to be 0
    Now how the hell do I make this, I dont want to iterate over range of dynamic pressures then see how does the eigen value chage
    the rates are one thing, but how.
    '''
    
    return qR,qD,VR,VD, eta



def Witherstorm():   # NEVER CALL THIS FUNCTION, EVEN BY ACCIDENT, YOUR COMPUTER WILL 
                    #FUCKING IMPLODE AND EAT EVERY RESOURCE (hence the name)
    i = 0           # At the 6th loop the number is in [1,10) and multiplied by 10^(2.3657 * 10^(10929)), good luck
    j = 0
    while i>-1:
        i += 1
        j = i
        i = i ** j
        print(i)
    return 0