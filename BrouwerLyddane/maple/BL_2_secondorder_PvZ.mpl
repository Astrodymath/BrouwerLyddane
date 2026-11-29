# BL_2_secondorder_PvZ.mpl  --  second order (von Zeipel): H2*, secular part, long-period generator S*
#
# Old momenta = new + dS/d(old angle):  L = L' + dW1/dl,  G = G' + dW1/dg.  Expanding H to second order and
# averaging over l (old l; the difference is of higher order) gives the J2^2 part of the averaged Hamiltonian
#     H2* = < 1/2 H0'' (W1_l)^2 + V2_L W1_l + V2_G W1_g >_l  +  <V3>_l + <V4>_l + <V5>_l      (H0'' = -3/L^4)
# (Brouwer 1959 eq. 28 with F = -H). Split H2* = H2sec + H2lp(g); the long-period generator S*(L,G,H,g) solves
#     ng * dS*/dg = -H2lp,       ng = dV2bar/dG                         (Brouwer eq. 36)
# Output: BL_2.m.
read "BL_lib.mpl":
read "BL_reference_values.mpl":
read "BL_1.m":
printf("\n==== BL_2: second order, von Zeipel ====\n");

V2 := V(2, J2):
W1l := (V2bar - V2)/nmo:                    # = dW1/dl (homological equation, checked in BL_1)
BL_assert("W1_l from the homological equation", Dl(W1) - W1l);
W1g := Dg(W1):
H0pp := -3/L^4:
t1 := time():
partA := AvgL(1/2*H0pp*W1l^2):
partB := AvgL(DL(V2)*W1l):
partC := AvgL(DG(V2)*W1g):
avgV3 := AvgL(V(3, J3)):
avgV4 := AvgL(V(4, J4)):
avgV5 := AvgL(V(5, J5)):
printf("averages done (%.1f s)\n", time() - t1);
F2 := Red(partA + partB + partC):           # J2^2 part of H2*
BL_check("H2* (J2^2 part)", F2, REF_H2s_J2sq);
BL_check("<V3>", avgV3, REF_avgV3);
BL_check("<V4>", avgV4, REF_avgV4);
BL_check("<V5>", avgV5, REF_avgV5);

H2s := frontend(expand, [combine(expand(F2 + avgV3 + avgV4 + avgV5), trig)]):   # linear form in g, distributed
H2sec := select(t -> not has(t, g), H2s):
H2lp := H2s - H2sec:
H2sec := Red(H2sec):
BL_assert("H2sec = (1/2Pi) Int H2* dg  (split check)", H2sec - int(H2s, g = 0 .. 2*Pi)/(2*Pi));
print(H2sec);
BL_check("H2sec", H2sec, REF_H2sec);

# secular rates in units of n0 = a^(-3/2):  dl/dt = n0 (1 + dsl), dg/dt = n0 dsg, dh/dt = n0 dsh
Hss := -1/(2*L^2) + V2bar + H2sec:
dsl := Red(DL(Hss)*L^3 - 1):
dsg := Red(DG(Hss)*L^3):
dsh := Red(DH(Hss)*L^3):
BL_check("secular rate dsl", dsl, REF_dsl);
BL_check("secular rate dsg", dsg, REF_dsg);
BL_check("secular rate dsh", dsh, REF_dsh);
# structural: the secular part and the rates depend on L, e, c, eta, J2, J4 only (no angle, no J3, J5)
BL_only("H2sec: symbols L, e, c, eta, J2, J4 only", H2sec, {L, e, c, eta, J2, J4});
BL_only("dsl: symbols L, e, c, eta, J2, J4 only", dsl, {L, e, c, eta, J2, J4});
BL_only("dsg: symbols L, e, c, eta, J2, J4 only", dsg, {L, e, c, eta, J2, J4});
BL_only("dsh: symbols L, e, c, eta, J2, J4 only", dsh, {L, e, c, eta, J2, J4});

# long-period generator
ng := Red(DG(V2bar)):
BL_only("ng = dV2bar/dG: symbols L, e, c, eta, J2 only", ng, {L, e, c, eta, J2});
Sst := -int(H2lp, g)/ng:
BL_assert("ng dS*/dg + H2lp = 0", ng*Dg(Sst) + H2lp);
BL_check("S*", Sst, REF_Sst);
BL_assert("S* is 2Pi-periodic in g", eval(Sst, g = 2*Pi) - eval(Sst, g = 0));
print(factor(Red(ng)));     # contains (1 - 5 c^2): the critical-inclination divisor

save partA, partB, partC, avgV3, avgV4, avgV5, F2, H2s, H2sec, H2lp, Hss, dsl, dsg, dsh, ng, Sst, "BL_2.m":
BL_summary("BL_2");
