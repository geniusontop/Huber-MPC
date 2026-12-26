"""Exact two-move counterexample. The second prediction crosses 1 before the first.

Writing y = 6 x - c0 >= 0, c1 = min(12 y/5, 2/3) by scalar minimization.
Then c0 = (2/3) min(y,1) + 6 c1. Solving for c0 gives three affine
pieces. All commands stay below U=5, so no bound multiplier is needed.
"""
from fractions import Fraction as F
a=F(6)
beta=F(2,3)
U=5
K1=a*beta/(1+beta)
q=beta+a*K1
K=a*q/(1+q)
M=(1+a)*beta
assert M<U and K==F(1356,241)
k=a*beta/(1+beta)
assert k==F(12,5)
# Lower envelope K*x, k*(x+1), M.
b=k/(K-k)
RH=k/(a-1-k)
RQ=M/(a-1)
assert b==F(241,324)
assert RH==F(12,13)<RQ==F(14,15)
assert b<RH<M/k-1
x=F(3,4)
assert b<x<M/K
h=k*(x+1)
m=K*x
yh=a*x-h
ym=a*x-m
assert 0<ym<yh<b
assert (h,m,yh,ym)==(F(21,5),F(1017,241),F(3,10),F(135,482))
c1=beta
assert a*yh-c1>1
assert h==beta*yh+a*c1
t=a-K
assert t==F(90,241)
assert a*t>1>a*t*t
for p,exact in enumerate((F(24,151),F(321552,1249525),-F(37848168,331713025)),1):
 H=h**p+(K*yh)**p/(1-t**p)
 Q=m**p/(1-t**p)
 assert H-Q==exact
 print(f'p={p}, Huber minus matched = {exact}')
