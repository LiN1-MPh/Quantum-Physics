"""Small toric-code readout calculator. The input is a complex amplitude.

An order-2 label is 0, e, m, or em, with bits in the order (electric,magnetic).
For each hole, enter the e crossing first and the m crossing second. The bound
on absolute error is an assumption on the input. It cannot certify itself.
"""
from itertools import product
from math import isfinite, pi
from cmath import exp
import argparse

labels=('0','e','m','em')

def mutual(x,y):
    return 1-2*(((x&1)*(y>>1)+(y&1)*(x>>1))%2)

def crossing(word):
    return tuple(mutual(labels.index(a),j) for a in word for j in (1,2))

def decode(values,error):
    """Return labels only if each disk of radius error<1 hits a permitted sign."""
    values=list(values)
    if len(values)%2 or not (0<=error<1):
        raise ValueError('Need paired tests and a certified error in [0,1).')
    bits=[]
    for z in values:
        signs=[s for s in (-1,1) if abs(z-s)<=error]
        if len(signs)!=1:
            raise ValueError('At least one test is inconsistent with the proposed bound.')
        bits.append(int(signs[0]<0))
    return tuple(labels[2*b+a] for b,a in zip(bits[::2],bits[1::2]))

def fourier(values,inverse=False):
    """Amplitudes versus Wilson coefficients for fixed endpoints and one hole."""
    if len(values)!=4: raise ValueError("Four values are required, in the order 0 e m em")
    return [sum(mutual(x,y)*v for y,v in enumerate(values))/(4 if inverse else 1)
            for x in range(4)]

def selftest():
    count=0
    for n in range(5):
        for word in product(labels,repeat=n):
            # Synthetic data, no Hamiltonian is simulated here.
            raw=[s+0.03-0.02j for s in crossing(word)]
            assert decode(raw,0.04)==word
            count+=1
    for v in ([1,0,0,0],[1,1j,3,4j],[0,2j,-1j,0],[1,1,-1,-1]):
        p=fourier(v)
        w=fourier(p,True)
        assert max(abs(x-y) for x,y in zip(v,w))<1e-12
        assert abs(sum(abs(x)**2 for x in p)/4-sum(abs(y)**2 for y in v))<1e-12
    # The commutator of exp(i pi W_e/4) with a magnetic crossing has opposite
    # eigenvalues i and -i. Its closest scalar has operator-norm error one.
    phases=[exp(1j*pi*s/2) for s in (-1,1)]
    assert abs(phases[0]-phases[1])==2
    try:
        decode((1,phases[0]),0.99)
    except ValueError:pass
    else: raise AssertionError('A continuous rotation passed the sign test.')
    print("Synthetic crossing records decoded",count,"and Fourier inversion verified")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=('test','decode','signal','reconstruct'),nargs='?',default='test')
    cli.add_argument('values',nargs='*',type=complex)
    cli.add_argument('--error',type=float,default=0.0,help='Assumed absolute error < 1')
    opt=cli.parse_args()
    if any(not isfinite(abs(v)) for v in opt.values):cli.error('Use finite numbers.')
    try:
        if opt.mode=='test':selftest()
        elif opt.mode=='decode':print(' '.join(decode(opt.values,opt.error)))
        else:print(dict(zip(labels,fourier(opt.values,opt.mode=='reconstruct'))))
    except ValueError as exc:
        cli.error(str(exc))
