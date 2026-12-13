import mpmath as mp
import numpy as np
from scipy.optimize import linprog


def limit():
    mp.mp.dps = 55
    def margins(density, ratio):
        total = 1 + ratio**2 / 2
        missing = 1 - density
        return (total - (2*density - missing*ratio)**2,
                total - (missing*ratio)**2 - 2*(density*ratio - missing)**2)
    density, ratio = mp.findroot(margins, (.825, 1.4))
    print(density, ratio, (1+2*density)/(3+density))
    return float(density), float(ratio)


def leading(cap, density, ratio, levels):
    left = np.arange(-cap, cap+1) if levels == 'all' else [-cap, cap] if levels == 'two' else [-cap, 0, cap]
    first, second = np.array([(row, col) for row in left for col in range(-10, 11) if row or col]).T
    energy = first**2
    spread = second**2
    cross = (1-density)*first*second
    alpha = -(1-density)*ratio
    beta = -(1-density)/ratio
    total = energy + spread/2
    even = total - (4*density**2-alpha**2)*energy - (4*density+2*alpha)*cross
    odd = total - (2*alpha*cross-alpha**2*energy) - 2*((density**2-beta**2)*spread + 2*(density+beta)*cross)
    equal = [energy,first] + [(second==value).astype(float)-(second==-value) for value in range(1,11)]
    result = linprog(np.r_[np.zeros(len(first)), -1.], np.c_[-np.array([even,odd]),np.ones(2)], [0,0],
                     np.c_[equal,np.zeros(len(equal))], [1]+[0]*(len(equal)-1), bounds=[(0,None)]*len(first)+[(None,None)])
    return -result.fun


if __name__ == '__main__':
    critical, ratio = limit()
    for cap in range(1,6):
        trials = []
        for size in range(750, 1047):
            for width in range(int(size*critical)-3, int(size*critical)+9):
                order = 3*size+width
                degree = size+2*width-cap-1
                if order <= 4000 and degree*5000 >= 3463*(order-1):
                    trials.append(((width-cap/2)/size,order,degree))
        for domain in [trials,[trial for trial in trials if trial[1]>=3980]]:
            density,order,degree=min(domain)
            print(cap,order,degree,density,[leading(cap,density,ratio,levels) for levels in ['two','three','all']])
