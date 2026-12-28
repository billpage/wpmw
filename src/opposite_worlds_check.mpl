# Independent check of step 32, docs/analysis/opposite_worlds.md (Propositions OW4 and OW8), in Maple.
# Run through run_maple. Prints CHECKS n and FAILURES []. Recorded: Maple 2022.2, 28 December 2026.
# The amplitude is Phi(q,p) = int g(s) psi(q+s) exp(-i p s/h) ds. Work with the integrand a(q,s) = g psi:
# p acts on Phi as -i h d/ds on a (by parts), and d/dp as -i s/h.
fails := []: n := 0:
chk := proc(name, e) global fails, n; local r; n := n+1; r := simplify(e);
  if r <> 0 then fails := [op(fails), name] end if; printf("%s: %a\n", name, r); end proc:
# psi obeys Schroedinger's equation; the partner g obeys i h g_t = -(p^2/2m + kappa s^2/2) g
rhsPsi := (I/h)*(h^2/(2*m)*(D[1,1](psi))(q+s,t) - V(q+s)*psi(q+s,t)):
rhsG := -(I/h)*(h^2/(2*m)*diff(g(s,t),s,s) - kappa*s^2/2*g(s,t)):
a := g(s,t)*psi(q+s,t):
a_t := rhsG*psi(q+s,t) + g(s,t)*rhsPsi:
P := f -> -I*h*diff(f,s):
R := V(q+s) - V(q) - D(V)(q)*s - kappa*s^2/2:
rule := -P(diff(a,q))/m + D(V)(q)*(-I*s/h)*a + (I/h)*(P(P(a))/(2*m) - V(q)*a - R*a):
chk("OW4: Newton, clock and exchange, for any V, m and kappa", convert(expand(a_t - rule), diff)):
two := t*(rp^4-rm^4)/4 + rp*rm*(sin((rp^2-rm^2)*t-(al+be))+sin(al+be))/2:
e21 := t*(rp^4-rm^4)/4 + rp*rm*sin(t*(rp^2-rm^2)/2)*cos(t*(rp^2-rm^2)/2-(al+be)):
chk("OW8: Rios and Ozorio de Almeida (21)", combine(expand(two - e21), trig)):
printf("CHECKS %d\nFAILURES %a\n", n, fails);
