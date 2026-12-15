"""Exact identities for the turning densities (sections 3--5). Python 3 + SymPy."""
import sympy as s
from sympy.polys.rings import ring


def zero(expr):
    value = s.cancel(expr)
    if value != 0:
        raise ArithmeticError(value)


def turns():
    a, b, c, d, m, r, p, z, k = s.symbols("a b c d m r p z k")
    lo, hi = m-r, m+r
    S = lo*hi
    H = d/S**2
    D = 3*a*m + b - H*m
    V = lambda t: a*t**3 + b*t**2 + c*t - d/t
    Vp = lambda t: 3*a*t**2 + 2*b*t + c + d/t**2
    sec = (V(hi)-V(lo))/(2*r)
    zero(sec.diff(m)-2*D)
    zero(sec.diff(r)-2*r*(a+H))
    zero(Vp(hi)-sec-2*r*(D+r*(a+H)))
    zero(Vp(lo)-sec+2*r*(D-r*(a+H)))
    l, u = p*(1-z)**2, p*(1+z)**2
    a1, a2 = 1/((1-z)*(1-k)), 1/((1+z)*(1+k))
    zero((l*a1+u*a2)/(a1+a2)-p*(1-z**2)*(1-k*z)/(1+k*z))
    zero((a1/l+a2/u)/(a1+a2)-(1+3*z**2+k*z*(3+z**2))/(p*(1-z**2)**2*(1+k*z)))
    n = s.Symbol("n", integer=True, nonnegative=True)
    # The ratios from Lagrange inversion and the beta integral.
    ratio = (3*n+1)*(3*n+2)*(3*n+3)/((n+1)*(2*n+1)*(2*n+2))
    ratio *= (n+1)/(n+2)*(n+2)/(n+s.Rational(1, 2))
    zero(ratio-s.Rational(27, 4)*(n+s.Rational(1, 3))*(n+s.Rational(2, 3))/(n+s.Rational(1, 2))**2)
    print("OK  angular coefficient ratio, implicit turns and both density ratios")


def curvature():
    # w=r*H/D is regular even when a+H=0. Use the derivation
    # Dcal=(1-z^2)^2 r*d/dr, so all its coefficients are integral.
    _, z, k, w = ring("z,k,w", s.ZZ)
    gap, plus = 1-z**2, 1+k*z
    dz = gap*z*(1+z**2+2*k*z)
    dp = gap**2-gap*(1+z**2+2*k*z)  # Dcal log p from r=2pz
    dh = 8*z*(2*z+(1+z**2)*k)       # Dcal log H from S=m^2-r^2
    dd = -(3*k-4*w)*k*gap**2-4*(1+z**2)*w*(2*z+(1+z**2)*k)
    dk = k*(gap**2-dd)+w*dh
    dw = w*(gap**2-dd+dh)
    if dk != k*gap**2*(1+3*k**2)+16*w*z*(z+k)*plus:
        raise ArithmeticError("turn rate")

    def step(poly, weight):
        return dz*poly.diff(z)+dk*poly.diff(k)+dw*poly.diff(w)+weight*dp*poly

    # (X,Y)=(p*x, y/p)/den. Compute det of (1,X,Y) and its
    # two derivatives after clearing the common denominator in each row.
    den = gap**2*plus
    x = gap**3*(1-k*z)
    y = 1+3*z**2+k*z*(3+z**2)
    d1, x1, y1 = step(den, 0), step(x, 1), step(y, -1)
    d2, x2, y2 = step(d1, 0), step(x1, 1), step(y1, -1)
    det = den*(x1*y2-x2*y1)-x*(d1*y2-d2*y1)+y*(d1*x2-d2*x1)
    P = (5+7*z**2+(14*z+10*z**3)*k+(6+12*z**2-18*z**4)*k**2
         +(18*z-10*z**3-32*z**5)*k**3+(-3+21*z**2-22*z**4-8*z**6)*k**4)
    Q1 = (3*k+2*z-k*z**2)**2-8*w*gap*(k+z)
    Q2 = P+24*w*(1-k**2)*gap*z*plus
    if det != -32*z**4*gap**5*Q1*Q2:
        raise ArithmeticError("density determinant")
    print("OK  (4.4), (4.5) in Z[z,k,w], including k=0")
    return [a.as_expr() for a in (P, Q1, x1*den-x*d1, y1*den-y*d1)]


def signs(P, Q1, dx, dy):
    z, k, w, t, u, mu, nu = s.symbols("z k w t u mu nu")
    gap = 1-z**2
    coeff = [ (1-z)**5*(1+z), (1-z)**2*(4*z**4+7*z**2+9*z+4),
              6*z**2*gap*(z**2+3), (1+z)**2*(4*z**4+7*z**2-9*z+4), (1-z)*(1+z)**5 ]
    zero((1+t)**4*P.subs(k,(t-1)/(t+1))-8*sum(c*t**i for i,c in enumerate(coeff)))
    table = [[5,20,36,32,8],[30,134,258,252,80],[82,398,804,832,320],
             [128,662,1386,1468,640],[117,638,1356,1416,640],[58,332,696,656,256],[12,72,144,96,0]]
    # Expand after homogenization, with no rational denominators.
    val = sum(c*u**i*(1+u)**(6-i)*t**j*(1+t)**(4-j) for (i,j),c in s.Poly(P,z,k).terms())
    zero(val-sum(c*u**i*t**j for i,row in enumerate(table) for j,c in enumerate(row)))
    f = lambda sign: 1+nu**2*(1+z**2)+mu**2*(z**2-3)+sign*2*mu*nu*gap
    zero(Q1.subs({k:2*z*(nu**2-mu**2), w:2*z*nu**2})-4*z**2*f(1)*f(-1))
    B = 1+(3*mu**2+nu**2)*(1+z**2)
    C = -2*(1+z**2)-(mu**2+nu**2)*(3*(1+z**2)**2-4*z**2)
    for sign in (-1,1):
        zero(B**2+4*mu**2*C+sign*8*mu**3*nu*gap**2-
             f(sign)*(1+nu**2*(1+z**2)+mu**2*(1-3*z**2)-sign*2*mu*nu*gap))
    denominator = gap**6*(1+k*z)**2
    xdot = s.cancel(dx.subs(w,0)/denominator)
    ydot = s.cancel(dy.subs(w,0)/denominator)
    zero(xdot+4*z**2*(1+k*(3-z**2)/(2*z))*(1+k**2-2*k**2*z**2)/(gap*(1+k*z)**2))
    ky = -z*t/(1+t)
    zero(ydot.subs(k,ky)*gap**4*(1+ky*z)**2*(1+t)**3/(2*z**2)-
         (2*(5*z**2+3)+3*t*gap*(7*z**2+5)+12*t**2*gap**2*(z**2+1)+t**3*gap**3*(3-2*z**2)))
    print("OK  sign polynomials and (4.6)--(4.8)")


def cubic():
    m, r, q, a, d = s.symbols("m r q a d")
    l, u = m-r, m+r
    def average(func):
        val = s.cancel((func(l)*(u**2-1)+func(u)*(1-l**2))/(u**2-l**2))
        return s.cancel(val.subs(r**2,3*(1-m**2)))
    X, Y = average(lambda z:z), average(lambda z:z*(z**2-1))
    zero(X-2*m+1/m)
    zero(Y-2*(1-m**2)*(4*m**2-1)/m)
    zero(X.diff(m)*Y.diff(m,2)-X.diff(m,2)*Y.diff(m)+12*(8*m**4+8*m**2-1)/m**3)
    deriv = 3*a*q**2+2*(d-3*a)*q+(3*a-3*d)+d/q**2
    zero(q**2*deriv-(q-1)**2*(3*a*q**2+2*d*q+d))
    zero((-(3*a*q**2+2*d*q+d)/s.sqrt(q)).diff(q).subs(q,1)+(9*a+d)/2)
    print("OK  cubic weights, curvature, cusp coefficient (5.2)")


if __name__ == "__main__":
    turns()
    signs(*curvature())
    cubic()
