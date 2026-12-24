# The push strength Theta_V of a Gaussian barrier (step 30,
# docs/analysis/interacting_lines.md, section 1), checked in Maple 2022.
#   Theta_V(X, xi) = -(1/(Pi hbar^2)) int [V(X+Y) - V(X-Y)] sin(2 xi Y/hbar) dY
# for V = V0 exp(-x^2/(2 w^2)). Prints CHECKS and FAILURES.
interface(prettyprint=0):
assume(hbar>0, w>0, V0>0, xi>0): assume(X::real, Y::real):
fails := []: nchecks := 0:
check := proc(name, ok) global fails, nchecks;
  nchecks := nchecks + 1:
  if not ok then fails := [op(fails), name] end if:
end proc:
V := x -> V0*exp(-x^2/(2*w^2)):
Dg := V(X+Y) - V(X-Y):
Th := simplify(-(1/(Pi*hbar^2))*int(Dg*sin(2*xi*Y/hbar), Y=-infinity..infinity)):
claim := (2*sqrt(2*Pi)*V0*w/(Pi*hbar^2))*exp(-2*w^2*xi^2/hbar^2)*sin(2*xi*X/hbar):
r1 := simplify(Th - claim): printf("closed form, residual: %a\n", r1): check("closed form", evalb(r1=0)):
r2 := simplify(int(2*xi*claim, xi=0..infinity) + eval(diff(V(x),x), x=X)):
printf("total push int 2 xi Theta_V dxi + V'(X): %a\n", r2): check("force", evalb(r2=0)):
r3 := simplify(int((xi^3/3)*claim, xi=0..infinity) - hbar^2/24*eval(diff(V(x),x$3), x=X)):
printf("next term int (xi^3/3) Theta_V dxi - (hbar^2/24) V'''(X): %a\n", r3): check("Moyal", evalb(r3=0)):
vals := [hbar=7/10, w=3/5, V0=5/4, xi=9/10, X=2/3]:
a := evalf(eval(claim, vals), 20):
b := evalf(eval(-(1/(Pi*hbar^2)), vals)*Int(eval(Dg*sin(2*xi*Y/hbar), vals), Y=-20..20), 15):
printf("quadrature: %.12g against %.12g\n", b, a): check("quadrature", evalb(abs(a-b) < 1e-10)):
printf("CHECKS %d\nFAILURES %a\n", nchecks, fails):
