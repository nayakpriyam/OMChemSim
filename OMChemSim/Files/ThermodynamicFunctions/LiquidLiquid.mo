within OMChemSim.Files.ThermodynamicFunctions;

package LiquidLiquid "Two liquid phases: stability of a liquid and split into two liquids"
  extends Modelica.Icons.FunctionsPackage;
  type Method = enumeration(
      NRTL "a = A_ij, b = alpha_ij; r and q are not used",
      UNIQUAC "a = a_ij; r and q as given; b is not used",
      UNIFAC "groups as in gammaUNIFAC; a, b, r and q are not used",
      PR "a = kij, r = Tc, q = Pc, w = acentric factors; b is not used",
      PR78 "As PR, with the slope of 1978 for heavy components",
      SRK "As PR") "Method for the activity or fugacity coefficients, and the meaning of its parameters";

  function lnCoefficients "ln of the activity coefficients (NRTL, UNIQUAC, UNIFAC) or of the fugacity coefficients of a liquid (PR, PR78, SRK)"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc] "Parameters, see Method; for an equation of state a and r from pairTerms";
    input Real x[Nc], T(unit = "K"), P(unit = "Pa");
    input Real groups[:, :] = zeros(0, 0) "Groups for UNIFAC, see gammaUNIFAC";
    output Real lnc[Nc];
  algorithm
    if method == Method.NRTL then
      lnc := log(gammaNRTL(Nc, a, b, x, x, T));
    elseif method == Method.UNIQUAC then
      lnc := log(gammaUNIQUAC(Nc, a, r, q, x, x, T));
    elseif method == Method.UNIFAC then
      lnc := log(gammaUNIFAC(Nc, groups, x, x, T));
    else
      lnc := CubicEOS.lnPhiPairs(kind(method), Nc, a, r, x, x, T, P, true);
    end if;
  end lnCoefficients;

  function kind "Cubic equation of state of the method"
    extends Modelica.Icons.Function;
    input Method method;
    output CubicEOS.Kind eos;
  algorithm
    eos := if method == Method.PR78 then CubicEOS.Kind.PR78 elseif method == Method.SRK then CubicEOS.Kind.SRK else CubicEOS.Kind.PR;
  end kind;

  function trial "Trial liquid in the tangent plane test of the liquid z (Michelsen, 1982)"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], groups[:, :];
    input Real z[Nc], T, P;
    input Real d[Nc] "ln z + ln of the coefficients of z";
    input Real x0[Nc] "Start composition";
    output Real x[Nc] "Composition of the trial liquid";
    output Real D "Tangent plane distance of x, in RT: < 0 means that z splits into two liquids";
  protected
    Real l[Nc] "ln of the mole numbers of the trial liquid", l1[Nc], g[Nc] "Downhill direction", g0[Nc], tm, tm1, step, lam;
    Integer idle "Steps that no longer changed the distance";
    Boolean found;
  algorithm
    l := log({max(x0[i], 1e-250) for i in 1:Nc});
    (tm, g) := distance(method, Nc, a, b, r, q, groups, d, l, T, P);
    g0 := zeros(Nc);
    idle := 0;
    for it in 1:1000 loop
      if max(abs(g)) < 1e-10 or sum({(l[i] - log(max(z[i], 1e-250))) ^ 2 * min(1, z[i] * 1e6) for i in 1:Nc}) < 1e-12 then
        break;
      end if;
//Substitution, accelerated every fourth step along the dominant eigenvector. A step is halved until the distance decreases
      step := 1;
      if mod(it, 4) == 0 then
        lam := sum(g .* g0) / max(sum(g0 .* g0), 1e-300);
        step := if lam > 0 and lam < 0.9999 then max(1, min(1 / (1 - lam), 10 / max(max(abs(g)), 1e-10))) else 1;
      end if;
      g0 := g;
      found := false;
      for k in 1:40 loop
        l1 := l + step * g0;
        (tm1, g) := distance(method, Nc, a, b, r, q, groups, d, l1, T, P);
        if tm1 <= tm + 1e-15 then
          found := true;
          break;
        end if;
        step := if step > 1 then 1 else step / 2;
      end for;
      idle := if tm - tm1 < 1e-15 then idle + 1 else 0;
      if not found or idle > 20 then
        break;
      end if;
      l := l1;
      tm := tm1;
    end for;
    x := exp(l);
    x := x / sum(x);
    D := sum(x .* (log({max(x[i], 1e-250) for i in 1:Nc}) + lnCoefficients(method, Nc, a, b, r, q, x, T, P, groups) - d));
  end trial;

  function distance "Modified tangent plane distance of a trial liquid and its downhill direction"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], groups[:, :];
    input Real d[Nc], l[Nc] "ln of the mole numbers", T, P;
    output Real tm;
    output Real g[Nc];
  protected
    Real n[Nc];
  algorithm
    n := exp(l);
    g := d - lnCoefficients(method, Nc, a, b, r, q, n / sum(n), T, P, groups) - l;
    tm := 1 - sum(n .* (g .+ 1));
  end distance;

  function phases "Two liquids for given ln K, their Gibbs energy and the ln K that follows from them"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], groups[:, :];
    input Real z[Nc], lnK[Nc], T, P;
    output Real beta, x1[Nc], x2[Nc];
    output Real G "Gibbs energy of mixing of the two liquids, in RT";
    output Real lnK1[Nc] "ln of the coefficients in liquid 1 / coefficients in liquid 2";
  protected
    Real c1[Nc], c2[Nc];
  algorithm
    beta := fraction(Nc, z, exp(lnK));
    x1 := {z[i] / (1 + beta * (exp(lnK[i]) - 1)) for i in 1:Nc};
    x2 := exp(lnK) .* x1;
    x1 := x1 / sum(x1);
    x2 := x2 / sum(x2);
    c1 := lnCoefficients(method, Nc, a, b, r, q, x1, T, P, groups);
    c2 := lnCoefficients(method, Nc, a, b, r, q, x2, T, P, groups);
    lnK1 := c1 - c2;
    G := (1 - beta) * sum(x1 .* (log({max(x1[i], 1e-250) for i in 1:Nc}) + c1)) + beta * sum(x2 .* (log({max(x2[i], 1e-250) for i in 1:Nc}) + c2));
  end phases;

  function refine "Two liquids in equilibrium, from start values of ln K, with K = x2 / x1. Every step lowers the Gibbs energy"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], groups[:, :];
    input Real zn[Nc], T, P;
    input Real lnK0[Nc];
    output Boolean two "false: both liquids become equal, or one of them disappears";
    output Real beta, x1[Nc], x2[Nc];
    output Real G "Gibbs energy of mixing of the two liquids, in RT";
  protected
    Real lnK[Nc], lnKn[Nc], lnK1[Nc], dl[Nc], dl0[Nc], dn[Nc], Gn, e, en, lam, step, J[Nc, Nc], h;
    Real betan, x1n[Nc], x2n[Nc], lnK1n[Nc];
    Integer info;
    Boolean found;
  algorithm
    lnK := lnK0;
    (beta, x1, x2, G, lnK1) := phases(method, Nc, a, b, r, q, groups, zn, lnK, T, P);
    dl0 := zeros(Nc);
    for it in 1:3000 loop
      dl := {if zn[i] > 0 then lnK1[i] - lnK[i] else 0 for i in 1:Nc};
      e := max(abs(dl));
      if e < 1e-12 then
        break;
      end if;
      found := false;
//Slow near the critical point of the two liquids: Newton's method, with the Jacobian by differences
      if it > 15 and beta > 0 and beta < 1 then
        for j in 1:Nc loop
          h := 1e-6;
          lnKn := lnK;
          lnKn[j] := lnKn[j] + h;
          (betan, x1n, x2n, Gn, lnK1n) := phases(method, Nc, a, b, r, q, groups, zn, lnKn, T, P);
          for i in 1:Nc loop
            J[i, j] := (if i == j then 1 else 0) - (lnK1n[i] - lnK1[i]) / h;
          end for;
        end for;
        (dn, info) := Modelica.Math.Matrices.LAPACK.dgesv_vec(J, dl);
//(the full step is often too long: it is halved until the Gibbs energy decreases)
        if info == 0 and max(abs(dn)) < 1e3 then
          step := min(1, 1 / max(max(abs(dn)), 1e-300));
//(between the two liquids and the plait point Newton's direction leads uphill, and is reversed)
          if sum({x1[i] * x2[i] / max(zn[i], 1e-250) * dn[i] * dl[i] for i in 1:Nc}) < 0 then
            dn := -dn;
          end if;
          for k in 1:12 loop
            lnKn := lnK + step * dn;
            (betan, x1n, x2n, Gn, lnK1n) := phases(method, Nc, a, b, r, q, groups, zn, lnKn, T, P);
            en := max({if zn[i] > 0 then abs(lnK1n[i] - lnKn[i]) else 0 for i in 1:Nc});
            found := (Gn < G - 1e-14 or Gn <= G + 1e-13 and en < 0.9 * e) and betan > 0 and betan < 1 and max(abs(x1n - x2n)) > 0.1 * max(abs(x1 - x2));
            if found then
              break;
            end if;
            step := step / 2;
          end for;
        end if;
      end if;
//Substitution, accelerated every fifth step. A step is halved until the Gibbs energy decreases
      if not found then
        step := 1;
        if mod(it, 5) == 0 then
          lam := sum(dl .* dl0) / max(sum(dl0 .* dl0), 1e-300);
          step := if lam > 0 and lam < 0.99999 then max(1, min(1 / (1 - lam), 3 / e)) else 1;
        end if;
        for k in 1:40 loop
          lnKn := lnK + step * dl;
          (betan, x1n, x2n, Gn, lnK1n) := phases(method, Nc, a, b, r, q, groups, zn, lnKn, T, P);
          en := max({if zn[i] > 0 then abs(lnK1n[i] - lnKn[i]) else 0 for i in 1:Nc});
//(or, close to the solution, until the error decreases: the Gibbs energy then no longer changes within rounding)
          if Gn <= G + 1e-14 or Gn <= G + 1e-12 and en < e then
            found := true;
            break;
          end if;
          step := if step > 1 then 1 else step / 2;
        end for;
      end if;
      if not found then
        break;
      end if;
      dl0 := dl;
      lnK := lnKn;
      beta := betan;
      x1 := x1n;
      x2 := x2n;
      G := Gn;
      lnK1 := lnK1n;
    end for;
    two := max(abs(x1 - x2)) >= 1e-6 and beta > 0 and beta < 1;
  end refine;

  function unstable "Trial liquids that a liquid of the composition z would form (tangent plane test)"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], groups[:, :];
    input Real z[Nc], T, P;
    output Real D[Nc] "Tangent plane distance of each trial liquid; < 0: z splits into two liquids";
    output Real x[Nc, Nc] "Trial liquids, one in each row";
  protected
    Real d[Nc];
  algorithm
//Start from the nearly pure liquid of each component: with two liquids, at least one of them is rich in a component that the
//other one holds little of
    d := log({max(z[i], 1e-250) for i in 1:Nc}) + lnCoefficients(method, Nc, a, b, r, q, z, T, P, groups);
    for i in 1:Nc loop
      if z[i] > 0 then
        (x[i, :], D[i]) := trial(method, Nc, a, b, r, q, groups, z, T, P, d, {if j == i then 1 else 1e-3 * z[j] for j in 1:Nc});
      else
        x[i, :] := z;
        D[i] := 0;
      end if;
    end for;
  end unstable;

  function split "Two liquids at T and P from a liquid of the composition z"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc] "Parameters, see Method";
    input Real z[Nc] "Mole fractions of the whole liquid";
    input Real T(unit = "K"), P(unit = "Pa") = 101325;
    input Real groups[:, :] = zeros(0, 0) "Groups for UNIFAC, see gammaUNIFAC";
    input Real w[Nc] = zeros(Nc) "Acentric factors (PR, PR78, SRK)";
    output Boolean two "true: two liquids. false: one liquid, x1 = x2 = z";
    output Real beta "Moles of liquid 2 per mole of z; 0 with one liquid";
    output Real x1[Nc], x2[Nc] "Mole fractions of the two liquids";
  protected
    Real aT[Nc, Nc], rT[Nc] "Parameters at T";
    Real zn[Nc], D[Nc], x[Nc, Nc], D1[Nc], xt[Nc, Nc], lnK[Nc], G, Gn, betan, x1n[Nc], x2n[Nc];
    Integer best;
    Boolean found;
  algorithm
    zn := {max(z[i], 0) for i in 1:Nc};
    zn := zn / sum(zn);
    two := false;
    beta := 0;
    x1 := zn;
    x2 := zn;
    aT := a;
    rT := r;
    if method == Method.PR or method == Method.PR78 or method == Method.SRK then
      (aT, rT) := CubicEOS.pairTerms(kind(method), Nc, r, q, w, a, T);
    end if;
//Is the liquid stable?
    (D, x) := unstable(method, Nc, aT, b, rT, q, groups, zn, T, P);
    best := 1;
    for i in 2:Nc loop
      best := if D[i] < D[best] then i else best;
    end for;
    if D[best] < -1e-12 then
//Two liquids, starting from the trial liquid with the greatest distance
      lnK := {if zn[i] > 0 then log(max(x[best, i], 1e-250) / zn[i]) else 0 for i in 1:Nc};
      (two, beta, x1, x2, G) := refine(method, Nc, aT, b, rT, q, groups, zn, T, P, lnK);
//With three or more components there can be a second solution with a lower Gibbs energy. Then these liquids are not stable:
//start from the other trial liquids too, and from those of liquid 1
      if Nc > 2 or not two then
        (D1, xt) := unstable(method, Nc, aT, b, rT, q, groups, x1, T, P);
        if min(D1) < -1e-8 or not two then
          for k in 1:2 * Nc loop
            if k <= Nc and k <> best and D[min(k, Nc)] < -1e-12 or k > Nc and D1[max(k - Nc, 1)] < -1e-8 then
              lnK := {if zn[i] > 0 then log(max(if k <= Nc then x[min(k, Nc), i] else xt[max(k - Nc, 1), i], 1e-250) / zn[i]) else 0 for i in 1:Nc};
              (found, betan, x1n, x2n, Gn) := refine(method, Nc, aT, b, rT, q, groups, zn, T, P, lnK);
              if found and (not two or Gn < G - 1e-12) then
                two := true;
                beta := betan;
                x1 := x1n;
                x2 := x2n;
                G := Gn;
              end if;
            end if;
          end for;
        end if;
      end if;
      if not two then
        beta := 0;
        x1 := zn;
        x2 := zn;
      end if;
    end if;
  end split;

  function splitByDensity "Two liquids at T and P, sorted by density: the light and the heavy liquid"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc] "Parameters, see Method";
    input Real z[Nc] "Mole fractions of the whole liquid";
    input Real T(unit = "K"), P(unit = "Pa");
    input Real MW[Nc](each unit = "kg/kmol") "Molecular weights";
    input Real rho_c[Nc](each unit = "mol/m3") "Molar densities of the liquid components at T";
    input Real groups[:, :] = zeros(0, 0) "Groups for UNIFAC, see gammaUNIFAC";
    input Real w[Nc] = zeros(Nc) "Acentric factors (PR, PR78, SRK)";
    output Real beta "Moles of the heavy liquid per mole of z; 0 with one liquid, which is then returned as both liquids";
    output Real xlight[Nc], xheavy[Nc] "Mole fractions of the light and the heavy liquid";
  protected
    Boolean two;
    Real xt[Nc];
  algorithm
    (two, beta, xlight, xheavy) := split(method, Nc, a, b, r, q, z, T, P, groups, w);
    if two and density(Nc, xlight, MW, rho_c) > density(Nc, xheavy, MW, rho_c) then
      beta := 1 - beta;
      xt := xlight;
      xlight := xheavy;
      xheavy := xt;
    end if;
  end splitByDensity;

  function density "Density of a liquid, from the volumes of its components"
    extends Modelica.Icons.Function;
    input Integer Nc;
    input Real x[Nc] "Mole fractions";
    input Real MW[Nc](each unit = "kg/kmol") "Molecular weights";
    input Real rho_c[Nc](each unit = "mol/m3") "Molar densities of the liquid components";
    output Real rho(unit = "kg/m3");
  algorithm
    rho := sum(x .* MW) / sum(x ./ rho_c) / 1000;
  end density;

  function heatOfSplit "Enthalpy of the two liquids minus that of the same mixture as one liquid, per mole of z (PR, PR78, SRK)"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real kij[Nc, Nc], Tc[Nc], Pc[Nc], w[Nc];
    input Real z[Nc] "Mole fractions of the whole liquid";
    input Real beta "Moles of liquid 2 per mole of z";
    input Real x1[Nc], x2[Nc] "Mole fractions of the two liquids";
    input Real T(unit = "K"), P(unit = "Pa");
    output Real H(unit = "kJ/kmol");
  protected
    CubicEOS.Kind eos;
  algorithm
//The ideal gas enthalpies of both are the same, so only the departures count
    eos := kind(method);
    H := if beta <= 0 then 0 else (1 - beta) * CubicEOS.departure(eos, Nc, Tc, Pc, w, kij, x1, T, P, true) + beta * CubicEOS.departure(eos, Nc, Tc, Pc, w, kij, x2, T, P, true) - CubicEOS.departure(eos, Nc, Tc, Pc, w, kij, z, T, P, true);
  end heatOfSplit;

  function fraction "Moles of liquid 2 per mole of z for given K = x2 / x1 (Rachford-Rice, by Newton steps inside a bracket)"
    extends Modelica.Icons.Function;
    input Integer Nc;
    input Real z[Nc], K[Nc];
    output Real beta;
  protected
    Real lo, hi, f, df, t;
  algorithm
    lo := 0;
    hi := 1;
    if sum(z .* K) <= 1 then
      beta := 0;
    elseif sum({z[i] / K[i] for i in 1:Nc}) <= 1 then
      beta := 1;
    else
      beta := 0.5;
      for it in 1:200 loop
        f := sum({z[i] * (K[i] - 1) / (1 + beta * (K[i] - 1)) for i in 1:Nc});
        df := -sum({z[i] * ((K[i] - 1) / (1 + beta * (K[i] - 1))) ^ 2 for i in 1:Nc});
        if f > 0 then
          lo := beta;
        else
          hi := beta;
        end if;
        t := beta - f / min(df, -1e-300);
        t := if t > lo and t < hi then t else (lo + hi) / 2;
        if abs(t - beta) < 1e-15 then
          break;
        end if;
        beta := t;
      end for;
    end if;
  end fraction;
  annotation(
    Documentation(info = "<html><head></head><body><p>Calculates whether a liquid splits into two, and the two liquids in equilibrium. It works with NRTL, UNIQUAC, UNIFAC, Peng-Robinson (1976 and 1978) and Soave-Redlich-Kwong. Raoult's law and the Wilson equation cannot describe two liquids.</p>
<p>Use <a href=\"modelica://OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid.split\">split</a>:</p>
<ol>
<li><b>Is the liquid stable?</b> A small amount of another liquid is formed in thought, starting from each component nearly pure. If this lowers the Gibbs energy, the liquid splits (tangent plane test of Michelsen, 1982).</li>
<li><b>Split</b>: the amounts and compositions in which each component has the same activity in both liquids, &gamma;<sub>i,1</sub> x<sub>i,1</sub> = &gamma;<sub>i,2</sub> x<sub>i,2</sub>. Every step lowers the Gibbs energy. If the result is not stable, other start values are tried, and the solution with the lowest Gibbs energy is taken.</li>
</ol>
<p>The order of the two liquids has no meaning. <a href=\"modelica://OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid.splitByDensity\">splitByDensity</a> returns the light liquid first and the heavy liquid second. The <a href=\"modelica://OMChemSim.UnitOperations.Decanter\">Decanter</a> uses it.</p>
<p><b>Limits</b></p>
<ul>
<li>At most two liquids, and no vapour. With an equation of state, the pressure must be above the bubble point.</li>
<li>The parameters in the tables of the library were fitted to vapour-liquid data. The solubilities that follow from them can be far from the measured ones, so use parameters fitted to liquid-liquid data where you have them.</li>
<li>With an equation of state and a constant kij, the calculated amount of hydrocarbon in water is far too small.</li>
</ul></body></html>"));
end LiquidLiquid;
