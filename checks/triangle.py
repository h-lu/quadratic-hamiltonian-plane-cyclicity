"""Proof checks for sections 9--16. Symbolic identities and rational intervals."""
from fractions import Fraction as F
import sympy as s


def zero(expr):
    value = s.cancel(expr)
    if value != 0:
        raise ArithmeticError(value)


def flux():
    x,y,a,b,d,e,f = s.symbols("x y a b d e f")
    z, c, D = 1-x-y, 3-a-b, d+e+f
    X,Y = x*(c*y-b*z-D)+d,y*(a*z-c*x-D)+e
    Z = z*(b*x-a*y-D)+f
    zero(X+Y+Z)
    div = X.diff(x)+Y.diff(y)
    zero(div-X/x-Y/y-Z/z-D+d/x+e/y+f/z)
    zero(div+(a-1)*X/x+(b-1)*Y/y+(c-1)*Z/z+2*D-(a-1)*d/x-(b-1)*e/y-(c-1)*f/z)
    H = x*y*z+e*x-d*y
    base = {a:1,b:1,f:-d-e}
    zero(X.subs(base)+H.diff(y))
    zero(Y.subs(base)-H.diff(x))
    # First-order variations of the three b_i and the offsets.
    A,B,u,v = s.symbols("A B u v")
    P,Q,W = A*u-B*v,(A-B)*A*u,(A-B)*u*v
    b3 = -(A+B)/3
    bi = (b3+B,b3+A,b3)
    di = (v,-u,u-v)
    ki = (-u,-v,0)
    zero(sum(b*d for b,d in zip(bi,di))+P)
    zero(sum(b*b*d for b,d in zip(bi,di))+Q+(2*b3+B)*P)
    zero(sum(b*d*k for b,d,k in zip(bi,di,ki))-W)
    print("OK  (9.1), (10.6), (10.14)")


def areas():
    p,n,c = s.symbols("p n c")
    R = (3*p+2)/p
    C = -(p+1)*R/p
    J = p*(3*p)*(3*p+1)*(3*p+2)/p**3*(1-p/(p-1))
    zero(C+3+5/p+2/p**2)
    zero(J+27*(3*p)*(3*p+1)*(3*p+2)*p/(27*p**3*(p-1)))
    k = s.Rational(2,9)
    den = (3*n-2)*(3*n-1)*(3*n+1)*(3*n+2)
    values = [c]
    for i in range(3):
        j = n+i
        values.append((j**2*values[-1]+j*(j-1)/k)/(j*(j-1)+k))
    d2 = values[2]-2*values[1]+values[0]
    d3 = values[3]-3*values[2]+3*values[1]-values[0]
    zero(2*den*d2-8*c-729*n**3+162*n**2+243*n)
    zero(-2*den*(3*n+4)*(3*n+5)*d3-(216*n+160)*c-6561*n**4-10206*n**3+2511*n**2+4860*n+648)
    print("OK  (10.12)--(10.13) gamma ratios, (11.4) second and third differences")


def stationary():
    A,delta,x,y,gx,gy,H,u,v = s.symbols("A delta x y gx gy H u v")
    r = 1+delta
    B = (A-delta)/r
    zero(A*u*(u-v)-u*(A*u-B*v)+delta*(1+B)*u*v)
    zero(A-r*B-delta)
    # D x=x*g(x), D y=r*y*g(y).
    K = (gx-gy)/(y-x)
    lhs = A*x*gx-B*r*y*gy+(x*K-r*gy)*(A*x-B*y)
    zero(lhs-delta*x*((1+B)*y*K-A*gy))
    zero(A*(1-u)-r*B*(1-v)-delta*(1-v)-A*(v-u))
    zero(A*(1-u)-r*B*(1-v)-delta*(1-u)-r*B*(v-u))
    print("OK  (10.2) division identity, (13.3)--(13.4), (14.3) both forms")


def pencil():
    X,Y,t,h,g,lam,M,N,E,p,q = s.symbols("X Y t h g lambda M N E p q")
    L = 1+t*g
    v = 2*t*h*L/(2-t)
    T = 1+4*t**2*h*(1+2*g)/(4-t**2)
    x,y = (T*X-v)/L,T*Y
    dx = x*(L*x+(2-t)*y-1+2*t*h)+2*t*h*y+t*(lam-h)
    dy = y*(1+t*(1-2*h)-2*L*x-(1+t)*y)-2*lam*t
    D = t*(T-1)/(2*T)
    d = (v**2+v*(1-2*t*h)+L*t*(lam-h))/T**2
    e = -2*lam*t/T**2
    zero(L*dx/T**2-X*((1-t)*Y-(1-X-Y)-D)-d)
    zero(dy/T**2-Y*((1+t)*(1-X-Y)-(1-t)*X-D)-e)
    U = s.Rational(5,2)-p
    K = 2*q+3*U-3
    g0 = U+(h**2-h/2)/lam
    zero(d.diff(t).subs(t,0)-lam)
    zero((d.diff(t,2).subs(t,0)/2).subs(g,g0)-lam*U)
    zero(e.diff(t).subs(t,0)+2*lam)
    zero(e.diff(t,2).subs(t,0))
    zero((D.diff(t,3).subs(t,0)/6).subs(g,g0)-lam*K-
         (h**3-h**2/2+lam*(U+s.Rational(1,2))*h-K*lam**2)/lam)
    R,C,J = 3+2*M,-3-5*M-2*N,-27*E
    zero(-2*lam*K+2*lam*U*R+2*lam*C-2*lam**2*J+4*lam*(N+p*M+q-27*lam*E/2))
    zero(-28560+15600*R+7200*C-120*J+120*(28+40*M+120*N-27*E))
    l0,g1,h1 = [s.Rational(i,427) for i in (6,-148,174)]
    U1 = g1-(h1**2-h1/2)/l0
    K1 = h1*(g1+s.Rational(1,2))/l0
    zero(427*(s.Rational(5,2)-U1)-70)
    zero(427*(K1-3*U1+3)/2-94)
    zero(427*27*l0/2-81)
    print("OK  (15.5) and (16.5)--(16.8), including the integer pencil")


def examples():
    # Compute I A, I^2 A via convolution with the primitive of 1/(1-z).
    # Perform all bounds after clearing the denominator 1000.
    data = [((28,40,120,-27),215,[(37,39),(-152,-150),(1300,1320),(-11240,-11220)]),
            ((94,70,427,-81),672,[(685,686),(-152,-151),(237,238),(-22000,-21999)])]
    for (a,b,c,d),bound,intervals in data:
        for r,(lo,hi) in zip((F(7,25),F(1,5),F(1,8),F(3,40)),intervals):
            z = 1-27*r*r*(1-2*r)
            total, A, IA, p, power = F(0), F(0), F(0), F(1), F(1)
            for n in range(1,257):
                power *= z
                an, bn, cn = p/n, A/n, IA/n
                A += an
                IA += bn
                total += power*(a*an+b*bn+c*cn+d*A)
                p *= 1-F(1,n)+F(2,9*n*n)
            tail = bound*z**257*(257-256*z)/(1-z)**2
            if not (lo < 1000*(total-tail) <= 1000*(total+tail) < hi):
                raise ArithmeticError((a,r,lo,hi))
        print("OK  exact rational interval tests",a,intervals,"in units of 1/1000")


if __name__ == "__main__":
    flux()
    areas()
    stationary()
    pencil()
    examples()
