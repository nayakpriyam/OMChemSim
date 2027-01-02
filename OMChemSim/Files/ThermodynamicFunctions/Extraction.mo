within OMChemSim.Files.ThermodynamicFunctions;

package Extraction "Two liquids in counterflow through equilibrium stages (extraction column)"
  extends Modelica.Icons.FunctionsPackage;
  import OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid;
  import OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid.Method;

  function column "Flows and temperatures of all stages"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :] "Parameters, see LiquidLiquid.Method";
    input Real VapCp[Nc, 6], HOV[Nc, 6], Tc[Nc] "Component data for the enthalpies";
    input Integer Nt "Number of stages, counted from the top";
    input Real FA[Nc](each unit = "mol/s"), FB[Nc](each unit = "mol/s") "Component flows of the feeds at the top (A) and at the bottom (B)";
    input Real HA(unit = "W"), HB(unit = "W") "Enthalpy flows of the feeds";
    input Real TA(unit = "K"), TB(unit = "K") "Temperatures of the feeds";
    input Boolean adiabatic "true: temperatures from the energy balances. false: all stages at Tspec";
    input Real Tspec(unit = "K");
    input Real P[Nt](each unit = "Pa");
    output Real state "0: solved. 1: only one liquid on the stage bad. 2: not converged";
    output Real bad "Stage with only one liquid, 0: none";
    output Real fa[Nt, Nc](each unit = "mol/s"), fb[Nt, Nc](each unit = "mol/s") "Component flows leaving each stage: a downwards, b upwards";
    output Real T[Nt](each unit = "K");
  protected
    Real scale, A[Nc], B[Nc], n1[Nt, Nc], n2[Nt, Nc], T1[Nt], change, dT;
    Integer single, n, lost "Rounds that ended with only one liquid on a stage";
    Boolean ok;
  algorithm
    scale := max(sum(FA) + sum(FB), 1e-100);
    A := {max(FA[i], 0) / scale for i in 1:Nc};
    B := {max(FB[i], 0) / scale for i in 1:Nc};
    T := {if adiabatic then TA + (TB - TA) * (j - 0.5) / Nt else Tspec for j in 1:Nt};
//Start-up, as in a real column: both feeds first pass through all stages, then stage after stage comes to equilibrium
    fa := {A[i] for i in 1:Nc, j in 1:Nt};
    fb := {B[i] for i in 1:Nc, j in 1:Nt};
    state := 2;
    bad := 0;
    single := 0;
    lost := 0;
    for round in 1:12 loop
      for s in 1:10 * round + Nt loop
        (fa, fb, change, single) := sweep(method, Nc, a, b, r, q, w, groups, Nt, A, B, fa, fb, T, P, s > 1);
        if change < (if round == 1 then 1e-4 else 1e-12) then
          break;
        end if;
      end for;
      lost := if single > 0 then lost + 1 else 0;
      if lost == 3 then
        break;
      end if;
//All stages together, by Newton's method, and the temperatures in turn
      ok := single == 0;
      n := 0;
      n1 := fa;
      n2 := fb;
      T1 := T;
      while ok and n < 60 loop
        n := n + 1;
        (n1, n2, ok) := newton(method, Nc, a, b, r, q, w, groups, Nt, A, B, n1, T1, P);
        dT := 0;
        if ok and adiabatic then
          (T1, dT) := temperatures(method, Nc, a, r, q, w, VapCp, HOV, Tc, Nt, HA / scale, HB / scale, n1, n2, T1, P);
        end if;
        if ok and dT < 1e-9 then
          break;
        end if;
      end while;
      if ok and dT < 1e-7 then
//Is this also what the stages do on their own? (otherwise the solution is not the stable one)
        (fa, fb, change, single) := sweep(method, Nc, a, b, r, q, w, groups, Nt, A, B, n1, n2, T1, P, false);
        T := T1;
        if single == 0 and change < 1e-6 then
          state := 0;
          fa := n1;
          fb := n2;
          break;
        end if;
      end if;
      if not ok and single == 0 then
//Newton's method fails if a flow is so small that it is lost in the balances. The stages one by one then give the result
        dT := 0;
        if adiabatic then
          (T, dT) := temperatures(method, Nc, a, r, q, w, VapCp, HOV, Tc, Nt, HA / scale, HB / scale, fa, fb, T, P);
        end if;
        if change < 1e-12 and dT < 1e-7 then
          state := 0;
          break;
        end if;
      end if;
    end for;
    if state > 0 and single > 0 then
      state := 1;
      bad := single;
    end if;
    fa := fa * scale;
    fb := fb * scale;
  end column;

  function sweep "Each stage once to equilibrium, from the top to the bottom and back"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :];
    input Integer Nt;
    input Real A[Nc], B[Nc], fa0[Nt, Nc], fb0[Nt, Nc], T[Nt], P[Nt];
    input Boolean fast "true: start from the liquids that are on the stage. false: search for the best two liquids";
    output Real fa[Nt, Nc], fb[Nt, Nc];
    output Real change "Largest change of a component flow";
    output Integer single "First stage with only one liquid, 0: none";
  protected
    Integer j;
    Real z[Nc], F, xa[Nc], xb[Nc], beta, xt[Nc], na[Nc], nb[Nc], aT[Nc, Nc], rT[Nc], lnK[Nc], G;
    Boolean two;
  algorithm
    aT := a;
    rT := r;
    fa := fa0;
    fb := fb0;
    change := 0;
    single := 0;
    for k in 1:2 * Nt - 1 loop
      j := if k <= Nt then k else 2 * Nt - k;
      z := (if j == 1 then A else fa[max(j - 1, 1), :]) + (if j == Nt then B else fb[min(j + 1, Nt), :]);
      F := sum(z);
      two := false;
      if fast and min({if z[i] > 0 then min(fa[j, i], fb[j, i]) else 1 for i in 1:Nc}) > 0 then
        if method == Method.PR or method == Method.PR78 or method == Method.SRK then
          (aT, rT) := CubicEOS.pairTerms(LiquidLiquid.kind(method), Nc, r, q, w, a, T[j]);
        end if;
        lnK := {if z[i] > 0 then log(fb[j, i] / sum(fb[j, :]) / (fa[j, i] / sum(fa[j, :]))) else 0 for i in 1:Nc};
        (two, beta, xa, xb, G) := LiquidLiquid.refine(method, Nc, aT, b, rT, q, groups, z / F, T[j], P[j], lnK);
      end if;
      if not two then
        (two, beta, xa, xb) := LiquidLiquid.split(method, Nc, a, b, r, q, z / F, T[j], P[j], groups, w);
      end if;
      if two then
//Liquid a flows downwards: it is the one that is more like the feed at the top
        if sum((xb - A / sum(A)) .^ 2) + sum((xa - B / sum(B)) .^ 2) < sum((xa - A / sum(A)) .^ 2) + sum((xb - B / sum(B)) .^ 2) then
          xt := xa;
          xa := xb;
          xb := xt;
          beta := 1 - beta;
        end if;
        na := (1 - beta) * F * xa;
        nb := beta * F * xb;
      else
//One liquid: to the feed that it is more like
        single := if single == 0 then j else single;
        two := sum((xa - A / sum(A)) .^ 2) <= sum((xa - B / sum(B)) .^ 2);
        na := if two then z else zeros(Nc);
        nb := if two then zeros(Nc) else z;
      end if;
      change := max({change, max(abs(na - fa[j, :])), max(abs(nb - fb[j, :]))});
      fa[j, :] := na;
      fb[j, :] := nb;
    end for;
  end sweep;

  function activities "ln of the activities (or fugacities) of a liquid, and their derivatives with respect to the component flows"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :];
    input Real n[Nc] "Component flows", T, P;
    input Boolean derivatives;
    output Real l[Nc], dl[Nc, Nc];
  protected
    Real aT[Nc, Nc], rT[Nc], N, h, c[Nc], m[Nc];
  algorithm
    aT := a;
    rT := r;
    if method == Method.PR or method == Method.PR78 or method == Method.SRK then
      (aT, rT) := CubicEOS.pairTerms(LiquidLiquid.kind(method), Nc, r, q, w, a, T);
    end if;
    N := sum(n);
    c := LiquidLiquid.lnCoefficients(method, Nc, aT, b, rT, q, n / N, T, P, groups);
    l := {if n[i] > 0 then log(n[i] / N) + c[i] else 0 for i in 1:Nc};
    dl := zeros(Nc, Nc);
    if derivatives then
      h := 1e-7;
      for k in 1:Nc loop
        m := n / N;
        m[k] := m[k] + h;
        m := LiquidLiquid.lnCoefficients(method, Nc, aT, b, rT, q, m / (1 + h), T, P, groups);
        for i in 1:Nc loop
          dl[i, k] := ((m[i] - c[i]) / h - 1 + (if i == k and n[i] > 0 then N / n[i] else 0)) / N;
        end for;
      end for;
    end if;
  end activities;

  function residuals "Flows of liquid b from the balances, and ln of the activities in liquid a minus those in liquid b"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :];
    input Integer Nt;
    input Real A[Nc], B[Nc], fa[Nt, Nc], T[Nt], P[Nt];
    output Real fb[Nt, Nc], res[Nt, Nc];
    output Real e "Largest residual; 1e10: a flow is negative";
  protected
    Real la[Nc], lb[Nc], d[Nc, Nc];
  algorithm
    res := zeros(Nt, Nc);
    e := 0;
    for j in 1:Nt loop
//Balance of each component around the stages j to Nt
      for i in 1:Nc loop
        fb[j, i] := if A[i] + B[i] > 0 then (if j == 1 then A[i] else fa[max(j - 1, 1), i]) + B[i] - fa[Nt, i] else 0;
      end for;
      if min({if A[i] + B[i] > 0 then min(fa[j, i], fb[j, i]) else 1 for i in 1:Nc}) <= 0 then
        e := 1e10;
      end if;
    end for;
    if e < 1 then
      for j in 1:Nt loop
        (la, d) := activities(method, Nc, a, b, r, q, w, groups, fa[j, :], T[j], P[j], false);
        (lb, d) := activities(method, Nc, a, b, r, q, w, groups, fb[j, :], T[j], P[j], false);
        res[j, :] := la - lb;
        e := max(e, max(abs(res[j, :])));
      end for;
    end if;
  end residuals;

  function newton "Equilibrium and balances of all stages at given temperatures"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :];
    input Integer Nt;
    input Real A[Nc], B[Nc], fa0[Nt, Nc], T[Nt], P[Nt];
    output Real fa[Nt, Nc], fb[Nt, Nc];
    output Boolean ok;
  protected
    Real J[Nt * Nc, Nt * Nc], rhs[Nt * Nc], u[Nt * Nc], res[Nt, Nc], da[Nc, Nc], db[Nc, Nc], l[Nc], e, e1, step, n1[Nt, Nc], n2[Nt, Nc], res1[Nt, Nc];
    Integer info, m, k;
    Boolean found;
  algorithm
    fa := fa0;
    (fb, res, e) := residuals(method, Nc, a, b, r, q, w, groups, Nt, A, B, fa, T, P);
    ok := e < 1e9;
    k := 0;
    while ok and e > 1e-12 and k < 50 loop
      k := k + 1;
//Unknowns: relative changes of the flows of liquid a. Liquid b follows from the balances: fb_j = fa_(j-1) + B - fa_Nt
      J := zeros(Nt * Nc, Nt * Nc);
      for j in 1:Nt loop
        (l, da) := activities(method, Nc, a, b, r, q, w, groups, fa[j, :], T[j], P[j], true);
        (l, db) := activities(method, Nc, a, b, r, q, w, groups, fb[j, :], T[j], P[j], true);
        for i in 1:Nc loop
          m := (j - 1) * Nc + i;
          rhs[m] := -res[j, i];
          if A[i] + B[i] > 0 then
            for c in 1:Nc loop
              J[m, (j - 1) * Nc + c] := J[m, (j - 1) * Nc + c] + da[i, c] * fa[j, c];
              if j > 1 then
                J[m, (j - 2) * Nc + c] := J[m, (j - 2) * Nc + c] - db[i, c] * fa[j - 1, c];
              end if;
              J[m, (Nt - 1) * Nc + c] := J[m, (Nt - 1) * Nc + c] + db[i, c] * fa[Nt, c];
            end for;
          else
            J[m, m] := 1;
          end if;
        end for;
      end for;
      (u, info) := Modelica.Math.Matrices.LAPACK.dgesv_vec(J, rhs);
      found := false;
      if info == 0 then
//A step is halved until the largest residual decreases
        step := min(1, 2 / max(max(abs(u)), 1e-100));
        for h in 1:15 loop
          n1 := {fa[j, i] * (1 + step * u[(j - 1) * Nc + i]) for i in 1:Nc, j in 1:Nt};
          (n2, res1, e1) := residuals(method, Nc, a, b, r, q, w, groups, Nt, A, B, n1, T, P);
          if e1 < e then
            found := true;
            break;
          end if;
          step := step / 2;
        end for;
      end if;
      if found then
        fa := n1;
        fb := n2;
        res := res1;
        e := e1;
      else
        break;
      end if;
    end while;
//Not the solution with two equal liquids
    ok := ok and e < 1e-9;
    if ok then
      for j in 1:Nt loop
        ok := ok and max(abs(fa[j, :] / sum(fa[j, :]) - fb[j, :] / sum(fb[j, :]))) > 1e-5;
      end for;
    end if;
  end newton;

  function enthalpy "Enthalpy flow of a liquid, as in the material stream"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], r[Nc], q[Nc], w[Nc], VapCp[Nc, 6], HOV[Nc, 6], Tc[Nc];
    input Real n[Nc], T, P;
    output Real H;
  algorithm
    if method == Method.PR or method == Method.PR78 or method == Method.SRK then
      H := sum(n[i] * HVapId(0, VapCp[i, :], HOV[i, :], Tc[i], T) for i in 1:Nc) + sum(n) * CubicEOS.departure(LiquidLiquid.kind(method), Nc, r, q, w, a, n / sum(n), T, P, true);
    else
      H := sum(n[i] * HLiqId(0, VapCp[i, :], HOV[i, :], Tc[i], T) for i in 1:Nc);
    end if;
  end enthalpy;

  function temperatures "Temperatures of all stages from their energy balances, for given flows"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], r[Nc], q[Nc], w[Nc], VapCp[Nc, 6], HOV[Nc, 6], Tc[Nc];
    input Integer Nt;
    input Real HA, HB, fa[Nt, Nc], fb[Nt, Nc], T0[Nt], P[Nt];
    output Real T[Nt];
    output Real dT "Largest change";
  protected
    Real ha[Nt], hb[Nt], ca[Nt], cb[Nt], J[Nt, Nt], rhs[Nt], u[Nt];
    Integer info;
  algorithm
    T := T0;
    for it in 1:25 loop
      for j in 1:Nt loop
        ha[j] := enthalpy(method, Nc, a, r, q, w, VapCp, HOV, Tc, fa[j, :], T[j], P[j]);
        hb[j] := enthalpy(method, Nc, a, r, q, w, VapCp, HOV, Tc, fb[j, :], T[j], P[j]);
        ca[j] := (enthalpy(method, Nc, a, r, q, w, VapCp, HOV, Tc, fa[j, :], T[j] + 0.01, P[j]) - ha[j]) / 0.01;
        cb[j] := (enthalpy(method, Nc, a, r, q, w, VapCp, HOV, Tc, fb[j, :], T[j] + 0.01, P[j]) - hb[j]) / 0.01;
      end for;
      J := zeros(Nt, Nt);
      for j in 1:Nt loop
        rhs[j] := (if j == 1 then HA else ha[max(j - 1, 1)]) + (if j == Nt then HB else hb[min(j + 1, Nt)]) - ha[j] - hb[j];
        J[j, j] := ca[j] + cb[j];
        if j > 1 then
          J[j, j - 1] := -ca[j - 1];
        end if;
        if j < Nt then
          J[j, j + 1] := -cb[j + 1];
        end if;
      end for;
      (u, info) := Modelica.Math.Matrices.LAPACK.dgesv_vec(J, rhs);
      if info <> 0 then
        break;
      end if;
      T := T + u * min(1, 30 / max(max(abs(u)), 1e-100));
      if max(abs(u)) < 1e-10 then
        break;
      end if;
    end for;
    dT := max(abs(T - T0));
  end temperatures;
  annotation(
    Documentation(info = "<html><head></head><body><p>Calculates the stages of the <a href=\"modelica://OMChemSim.UnitOperations.ExtractionColumn\">extraction column</a>. Use <b>column</b>. No start values are needed:</p>
<ol>
<li><b>Start-up</b>: both feeds first pass through the empty stages. Then the two liquids of each stage are brought to equilibrium with <a href=\"modelica://OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid.split\">LiquidLiquid.split</a>, stage after stage, down the column and up again, until the flows hardly change. A real column starts up in the same way.</li>
<li><b>All stages together</b>: Newton's method solves the balances and the equilibrium of all stages at once. The temperatures follow from the energy balances.</li>
<li><b>Check</b>: every stage is calculated on its own once more. The result must be the same.</li>
</ol>
<p>If a stage has only one liquid, or if the calculation does not converge, <b>state</b> is not 0.</p></body></html>"));
end Extraction;
