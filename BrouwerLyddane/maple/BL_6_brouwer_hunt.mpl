# BL_6_brouwer_hunt.mpl  --  Brouwer (1959) as PRINTED, typed in, against our own derivation (BL_1, BL_2, BL_4)
#
# Brouwer, D. (1959), AJ 64, 378-396, Sec. 9 (final formulas), Table I (p. 387), note added in proof (p. 396).
# His notation: gamma_k' = (normalized coefficient)/(a^k eta^(2k)), theta = cos I, F = -H.
#   g2p = k2/(a^2 eta^4), g4p = k4/(a^4 eta^8), g3p = A30/(a^3 eta^6), g5p = A50/(a^5 eta^10),
#   k2 = J2/2, k4 = -3/8 J4, A30 = -J3, A50 = -J5 (mu = Re = 1);  Tb = 1/(1 - 5 theta^2).
# Expected outcome: everything agrees EXCEPT (1) the J5 part of the sin g'' coefficient of delta1 e,
# (2) Table I entries at 60 and 65 deg (third column), (3) the Vinti row of the note added in proof.
read "BL_lib.mpl":
read "BL_reference_values.mpl":
read "BL_1.m":
read "BL_2.m":
read "BL_4.m":
printf("\n==== BL_6: Brouwer (1959) as printed vs our derivation ====\n");
th := c:  Tb := 1/(1 - 5*c^2):
g2p := J2/2/(L^4*eta^4):  g4p := -3/8*J4/(L^8*eta^8):  g3p := -J3/(L^6*eta^6):  g5p := -J5/(L^10*eta^10):
BL_show := proc(label::string, X) local v; v := evalf[30](BL_subs(X, TP));
  printf("      %-46s %+.6e at the test point\n", label, v) end proc:

# ---- secular rates, Sec. 9 (l'', g'', h'' divided by n0) ----
B_ldot := 
    1+(3/2)*g2p*eta*(-1+3*th^2)+(3/32)*g2p^2*eta*(-15+16*eta+25*eta^2+(30-96*eta-90*eta^2)*th^2+(105+144*eta+25*eta^2)*th^4)+(15/16)*g4p*eta*e^2*(3-30*th^2+35*th^4):
B_gdot := 
    (3/2)*g2p*(-1+5*th^2)+(3/32)*g2p^2*(-35+24*eta+25*eta^2+(90-192*eta-126*eta^2)*th^2+(385+360*eta+45*eta^2)*th^4)+(5/16)*g4p*(21-9*eta^2+(-270+126*eta^2)*th^2+(385-189*eta^2)*th^4):
B_hdot := -3*g2p*th+(3/8)*g2p^2*((-5+12*eta+9*eta^2)*th+(-35-36*eta-5*eta^2)*th^3)+(5/4)*g4p*(5-3*eta^2)*th*(3-7*th^2):
BL_assert("Brouwer l''/n0 - 1 = our dsl", B_ldot - 1 - dsl);
BL_assert("Brouwer g''/n0 = our dsg", B_gdot - dsg);
BL_assert("Brouwer h''/n0 = our dsh", B_hdot - dsh);

# ---- long-period delta1 e, as printed, and with the J5 factor corrected ----
B_de_printed := ((1/8)*g2p*e*eta^2*(1-11*th^2-40*th^4*Tb)-(5/12)*g4p/g2p*e*eta^2*(1-3*th^2-8*th^4*Tb))*cos(2*g)
    +((1/4)*g3p/g2p*eta^2*sI+(5/64)*g5p/(g2p*eta^2)*sI*(4+3*e^2)*(1-9*th^2-24*th^4*Tb))*sin(g)
    -(35/384)*g5p/g2p*e^2*eta^2*sI*(1-5*th^2-16*th^4*Tb)*sin(3*g):
B_de_fixed := ((1/8)*g2p*e*eta^2*(1-11*th^2-40*th^4*Tb)-(5/12)*g4p/g2p*e*eta^2*(1-3*th^2-8*th^4*Tb))*cos(2*g)
    +((1/4)*g3p/g2p*eta^2*sI+(5/64)*g5p*eta^2/g2p*sI*(4+3*e^2)*(1-9*th^2-24*th^4*Tb))*sin(g)
    -(35/384)*g5p/g2p*e^2*eta^2*sI*(1-5*th^2-16*th^4*Tb)*sin(3*g):
BL_assert("delta1 e, J5 factor corrected = ours", B_de_fixed - LPq["de"]);
dif := B_de_printed - LPq["de"]:
if BL_iszero_quiet(dif) then printf("NOTE  printed delta1 e agrees (unexpected)\n")
else BL_nerr := BL_nerr + 1; printf("ERROR in Brouwer (1959) p. 394: printed delta1 e differs from ours:\n");
  BL_show("printed - ours", dif);
  BL_show("printed - ours with J5 = 0", eval(dif, J5 = 0));
  BL_show("J5 part, printed", B_de_printed - eval(B_de_printed, J5 = 0));
  BL_show("J5 part, ours", LPq["de"] - eval(LPq["de"], J5 = 0));
  lin := X -> expand(subs({sin(g) = Sg1, sin(3*g) = Sg3, cos(2*g) = Cg2}, X)):
  printf("      ratio printed/ours of the J5 sin g'' coefficient: %a   (Brouwer's g5p/(g2p eta^2) should be g5p eta^2/g2p)\n",
         simplify(coeff(lin(B_de_printed - eval(B_de_printed, J5 = 0)), Sg1)/coeff(lin(B_de_fixed - eval(B_de_fixed, J5 = 0)), Sg1)));
end if:
BL_assert("delta1 I = -e delta1 e cos I/(eta^2 sin I)", LPq["dI"] + e*LPq["de"]*c/(eta^2*sI));

# ---- long-period delta1 l, g, h (Sec. 9) ----
B_dl := ((1/8)*g2p*eta^3*(1-11*th^2-40*th^4*Tb)-(5/12)*g4p/g2p*eta^3*(1-3*th^2-8*th^4*Tb))*sin(2*g)
    +(-(1/4)*g3p/g2p*eta^3/e*sI-(5/64)*g5p/g2p*eta^3/e*sI*(4+9*e^2)*(1-9*th^2-24*th^4*Tb))*cos(g)
    +(35/384)*g5p/g2p*eta^3*e*sI*(1-5*th^2-16*th^4*Tb)*cos(3*g):
B_dg := (-(1/16)*g2p*((2+e^2)-11*(2+3*e^2)*th^2-40*(2+5*e^2)*th^4*Tb-400*e^2*th^6*Tb^2)
    +(5/24)*g4p/g2p*(2+e^2-3*(2+3*e^2)*th^2-8*(2+5*e^2)*th^4*Tb-80*e^2*th^6*Tb^2))*sin(2*g)
    +((1/4)*g3p/g2p*(sI/e-e*th^2/sI)+(5/64)*g5p/g2p*((eta^2*sI/e-e*th^2/sI)*(4+3*e^2)+e*sI*(26+9*e^2))*(1-9*th^2-24*th^4*Tb)
    -(15/32)*g5p/g2p*e*th^2*sI*(4+3*e^2)*(3+16*th^2*Tb+40*th^4*Tb^2))*cos(g)
    +(-(35/1152)*g5p/g2p*(e*sI*(3+2*e^2)-e^3*th^2/sI)*(1-5*th^2-16*th^4*Tb)+(35/576)*g5p/g2p*e^3*th^2*sI*(5+32*th^2*Tb+80*th^4*Tb^2))*cos(3*g):
B_dh := (-(1/8)*g2p*e^2*th*(11+80*th^2*Tb+200*th^4*Tb^2)+(5/12)*g4p/g2p*e^2*th*(3+16*th^2*Tb+40*th^4*Tb^2))*sin(2*g)
    +((1/4)*g3p/g2p*e*th/sI+(5/64)*g5p/g2p*e*th/sI*(4+3*e^2)*(1-9*th^2-24*th^4*Tb)+(15/32)*g5p/g2p*e*th*sI*(4+3*e^2)*(3+16*th^2*Tb+40*th^4*Tb^2))*cos(g)
    +(-(35/1152)*g5p/g2p*e^3*th/sI*(1-5*th^2-16*th^4*Tb)-(35/576)*g5p/g2p*e^3*th*sI*(5+32*th^2*Tb+80*th^4*Tb^2))*cos(3*g):
BL_assert("delta1 l = ours (-dS*/dL)", B_dl + DL(Sst));
BL_assert("delta1 g = ours (-dS*/dG)", B_dg + DG(Sst));
BL_assert("delta1 h = ours (-dS*/dH)", B_dh + DH(Sst));

# ---- Table I, p. 387: 25 cos^6 I/(1 - 5 cos^2 I)^2 and 5 cos^4 I/(1 - 5 cos^2 I) ----
printf("\nTable I (p. 387): printed vs exact\n");
# 4th entry = one unit in the last printed digit; error measured in those units (R2, finding 2). Above 5 units = ERROR;
# 63 and 64 deg sit near the critical inclination where rounding cos I to 5 figures moves the entry by a few units.
TabI := [[40, 2, 1.350, 0.001], [60, 3, -1.202, 0.001], [61, 3, -1.576, 0.001],
         [63, 2, 234.76, 0.01], [64, 2, 115.72, 0.01], [65, 3, 1.120, 0.001]]:
for row in TabI do
  ci := cos(row[1]*Pi/180);
  ex := evalf[20](`if`(row[2] = 2, 25*ci^6/(1 - 5*ci^2)^2, 5*ci^4/(1 - 5*ci^2)));
  d := abs(ex - row[3])/row[4];
  printf("  I = %2d deg, column %d: printed %9.3f, exact %11.5f  (%.1f units of last digit)%s\n", row[1], row[2], row[3], ex, d,
         `if`(d > 5, "   <-- ERROR in Brouwer (1959) Table I", `if`(d > 0.5, "   (last digit)", "")));
  if d > 5 then BL_nerr := BL_nerr + 1 end if;
end do:
printf("  exact value at 60 deg: 5 (1/2)^4/(1 - 5/4) = %a\n", 5*(1/2)^4/(1 - 5/4));

# ---- note added in proof, p. 396, Vinti row ----
# B_p are the coefficients of R^p P_p/r^(p+1) in the potential: B2 = -J2 R^2, B4 = -J4 R^4.
B2 := -J2: B4 := -J4:
printf("\nNote added in proof: B4/B2^2 = %a (printed: J4/J2^2); with Vinti's J4 = -J2^2: %a (printed form gives %a)\n",
       B4/B2^2, eval(B4/B2^2, J4 = -J2^2), eval(J4/J2^2, J4 = -J2^2));
if eval(J4/J2^2, J4 = -J2^2) <> eval(B4/B2^2, J4 = -J2^2) then
  BL_nerr := BL_nerr + 1; printf("ERROR in Brouwer (1959) p. 396 (Vinti row): sign of J4/J2^2\n") end if;
BL_summary("BL_6");
