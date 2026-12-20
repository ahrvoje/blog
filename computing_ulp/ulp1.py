from math import floor, log2
import sys

def ulp(x):
    '''Computing ULP of input double precision number x by
    explicity calculating the value of the least significant bit.
    Author: Hrvoje Abraham
    Date:   11.12.2015
    MIT License https://opensource.org/licenses/MIT

    Args:
        x (float) : Float for which ULP will be calculated

    Returns:
        float: ULP of input float number
    '''
    
    t=abs(x)
    
    if t <= 2 * sys.float_info.min:
        return sys.float_info.epsilon * sys.float_info.min

    l = log2(t)
    u = floor(l)

    if u > 1023:
        u = 1023

    if t > pow(2.0, u):
        return pow(2.0, u - 52)
    else:
        return pow(2.0, u - 53)