"""Rational identities for the two reductions, the moving turn and the lines."""
import sympy as s


def zero(expr):
    value = s.cancel(expr)
    if value != 0:
        raise ArithmeticError(value)


def simple():
    q, z, y, v, A, B, D, k, b, c, rho = s.symbols("q z y v A B D k b c rho")
    # rho here is sigma*rho in (2.3), so R=rho-BD.
    q1 = k*(q*y+D)
    y1 = rho + b*q + c*q**2 + (A+B*q)*y-y**2
    speed = z*(y+D/q)
    diff = lambda f: f.diff(z)*z*q1/(k*q)+f.diff(q)*q1+f.diff(y)*y1
    zero(diff(z)-speed)
    force = z*(rho-B*D+b*q+c*q**2-A*D/q-D**2/q**2)
    damping = A+B*q+(2-k)*D/q
    zero(diff(speed)-force-damping*speed)
    x, t, h, d, a = s.symbols("x t h d a")
    L, rate = a+b*x, 2+h*t
    x1 = rate*x*y+2*t*x*L+t*d
    y1 = rho+c*x**2-y**2-2*t*(L+b*x)*y
    new = (y1+2*t*b/rate*x1).subs(y, v-2*t*L/rate)
    zero((new+v**2).diff(v)+(2-rate)*t*d/(rate*x)+h*t**2/rate*(2*L+d/x))
    # The integrating factor used at a coalescing equilibrium, lambda scaled into a.
    phi, gamma = s.symbols("phi gamma")
    weight = 1/(1+a*v)
    zero(s.diff(weight*(phi+gamma*v),v)/weight-weight*(gamma-a*phi))
    print("OK  (2.3)--(2.5), (5.1)--(5.3) weight, (16.3)")


def boundary():
    l = s.Symbol("lambda", real=True)
    tau, g, t, r = s.symbols("tau gamma t r", positive=True)
    # lambda is formal, including either sign. Normalize after differentiating.
    F = l*r+tau*r**3-g/r**3
    scale_derivative = r*s.diff(F,r)-F
    W2 = 2*s.integrate(F,(r,1,t))
    den = l+tau*(t**2+1)/2-g/t**2
    zero(W2-(t**2-1)*den)
    E1 = s.integrate(scale_derivative,(r,1,t))/W2
    zero((E1-1)*den-3*g/t**2+l)
    zero(F.diff(r).subs({l:g-tau,r:1})-2*tau-4*g)
    L, q, A, B, C = s.symbols("L q A B C")
    zero(A+B*q+C/q-((A+B*L+C/L)*L/q+A*(1-L/q)+B*(q-L**2/q)))
    print("OK  (6.14)--(6.18), including signed lambda and saddle subtraction")


def triple():
    x,y,u,z,J,a,b,c,d,e,t,m = s.symbols("x y u z J a b c d e t m")
    dx, dy = y**2-y+x*(a+b*y+c*x), x*(1+d*x+e*y)
    P, C, D = 1+u**2-a*u, u**2+b*u+c, d+e*u
    R, N = C+(u-a)*D, u*C-D
    zero(dx.diff(x)+dy.diff(y)-(2*c+e)*dy/(1+e*y)-a-b*y+(2*c+e)*d*x**2/(1+e*y))
    sub = {x:1/z,y:u/z}
    du = (z*(dy-u*dx)).subs(sub)
    dz = (-z**2*dx).subs(sub)
    zero(du*z/(P*J)-z/J+N/(P*J))
    zero((dz-z*(u-a)*du/P)/J*z/(P*J)+z*R/(P**2*J**2))
    num = P*N.diff(u)-(P.diff(u)+u-a)*N
    quotient, remainder = s.div(num, R, u)
    zero(quotient.diff(u)+(a+b)/(1+e))
    # e=lambda-2c. Verify the identity on the entire center plane,
    # then the full linear jet. This controls the relative error in (8.10).
    rem = remainder.subs(e,m-2*c)
    zero(rem.subs({a:0,b:0,m:0}))
    zero(rem.subs({v:t*v for v in (a,b,c,d,m)}).diff(t).subs(t,0)+b*u+m)
    zero(num-P*(u*R.diff(u)+(u-a)*D-P*e)-(P-u*(P.diff(u)+u-a))*R)
    beta, alpha, k, s0 = s.symbols("beta alpha k s0")
    rat = k+alpha*u+beta*(u-s0)/(u**2-1)
    zero(rat.diff(u)-alpha+beta*((u-s0)**2+1-s0**2)/(u**2-1)**2)
    # Dilation at finite F0, using the limits in (8.21).
    L,X,Y,f = s.symbols("L X Y f")
    at = {x:X/L**3, y:Y/L**2, c:-L**2, b:0, d:-(2+f)*L**3, e:2*L**2}
    scaled_H = X**2/2+X**2*Y-Y**3/3-(2+f)*X**3/3
    zero(s.cancel(L**4*dx.subs(at)).subs(L,0)+scaled_H.diff(Y))
    zero(s.cancel(L**3*dy.subs(at)).subs(L,0)-scaled_H.diff(X))
    # Explicit reduction of f0=0: use U=(X*2+Y), so cubic = -(U-3X)^2 U/3.
    U,V = s.symbols("U V")
    step = s.expand(scaled_H.subs({Y:U-2*X,f:0}))
    zero(step-X**2/2+U*(U-3*X)**2/3)
    # Translation U = 1/6-q, shear X= V + alpha*q+beta.
    reduced = s.expand(step.subs({U:s.Rational(1,6)-u, X:V-u/3+s.Rational(1,9)}))
    zero(-reduced.subs(u,-x)/3-(x*V**2-V/54-x**2/54-x/108-s.Rational(1,648)))
    Uminus = s.Rational(1,108)-u/27-1/(108**2*u**2)
    zero(Uminus.subs(u,s.Rational(1,6)))
    zero(Uminus.diff(u).subs(u,s.Rational(1,6)))
    print("OK  f0=0, b=1/27, rho=-d=1/108, double root q=1/6")
    h, kappa = s.symbols("h kappa")
    Qx = y**2-y+t*(kappa*x**2/2-x*h)
    Qy = x+t*(d*x**2+a+h*y)
    zero(Qx.diff(x)+Qy.diff(y)-kappa*t*Qy+kappa*t**2*(d*x**2+a+h*y))
    print("OK  (8.2), (8.5), (8.7)--(8.10), (8.20)--(8.22), (16.4)")


if __name__ == "__main__":
    simple()
    boundary()
    triple()
