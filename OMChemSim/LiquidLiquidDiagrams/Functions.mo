within OMChemSim.LiquidLiquidDiagrams;

package Functions "Calculation of the curves"
  extends Modelica.Icons.FunctionsPackage;
  import OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid;
  import OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid.Method;
  import OMChemSim.Files.ThermodynamicFunctions.CubicEOS;

  function lnCoefficients "As LiquidLiquid.lnCoefficients, with kij and Tc instead of the pair terms of an equation of state; also for a vapour"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :];
    input Real x[Nc], T, P;
    input Boolean liquid = true "false: fugacity coefficients of a vapour (PR, PR78, SRK)";
    output Real lnc[Nc];
  protected
    Real aT[Nc, Nc], rT[Nc];
  algorithm
    if method == Method.PR or method == Method.PR78 or method == Method.SRK then
      (aT, rT) := CubicEOS.pairTerms(LiquidLiquid.kind(method), Nc, r, q, w, a, T);
      lnc := CubicEOS.lnPhiPairs(LiquidLiquid.kind(method), Nc, aT, rT, x, x, T, P, liquid);
    else
      lnc := LiquidLiquid.lnCoefficients(method, Nc, a, b, r, q, x, T, P, groups);
    end if;
  end lnCoefficients;

  function instability "Mixture of the components i and j that is least stable"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :];
    input Integer i, j;
    input Real T, P;
    output Real g "Lowest value of x_i d(ln a_i)/dx_i, with the activity a_i; < 0: the two components form two liquids";
    output Real x "Mole fraction of i in this mixture";
  protected
    constant Integer N = 120;
    Real v, lo, hi, m1, m2, g1, g2;
    Integer best;
  algorithm
//Steps in ln(x / (1 - x)), to find also the gaps close to a pure component
    g := 1e10;
    best := 1;
    for k in 1:N loop
      v := slope(method, Nc, a, b, r, q, w, groups, i, j, -14 + 28 * (k - 1) / (N - 1), T, P);
      if v < g then
        g := v;
        best := k;
      end if;
    end for;
    lo := -14 + 28 * (best - 2) / (N - 1);
    hi := -14 + 28 * best / (N - 1);
    for it in 1:50 loop
      m1 := hi - 0.6180339887498949 * (hi - lo);
      m2 := lo + 0.6180339887498949 * (hi - lo);
      g1 := slope(method, Nc, a, b, r, q, w, groups, i, j, m1, T, P);
      g2 := slope(method, Nc, a, b, r, q, w, groups, i, j, m2, T, P);
      if g1 < g2 then
        hi := m2;
      else
        lo := m1;
      end if;
    end for;
    g := min(g, slope(method, Nc, a, b, r, q, w, groups, i, j, (lo + hi) / 2, T, P));
    x := 1 / (1 + exp(-(lo + hi) / 2));
  end instability;

  function slope "x_i d(ln a_i)/dx_i of a mixture of i and j"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :];
    input Integer i, j;
    input Real u "ln(x_i / x_j)";
    input Real T, P;
    output Real s;
  protected
    constant Real h = 1e-4;
    Real x, xp, xm, cp[Nc], cm[Nc];
  algorithm
//dx_i = x_i x_j du
    x := 1 / (1 + exp(-u));
    xp := 1 / (1 + exp(-u - h));
    xm := 1 / (1 + exp(-u + h));
    cp := lnCoefficients(method, Nc, a, b, r, q, w, groups, {if k == i then xp elseif k == j then 1 - xp else 0 for k in 1:Nc}, T, P);
    cm := lnCoefficients(method, Nc, a, b, r, q, w, groups, {if k == i then xm elseif k == j then 1 - xm else 0 for k in 1:Nc}, T, P);
//The component with the smaller mole fraction gives the more accurate result
    s := if x < 0.5 then 1 + (cp[i] - cm[i]) / (2 * h * (1 - x)) else 1 - (cp[j] - cm[j]) / (2 * h * x);
  end slope;

  function vapourSum "Sum of the mole fractions of the vapour over a liquid; > 1: the liquid boils at T and P"
    extends Modelica.Icons.Function;
    input Method method;
    input Integer Nc;
    input Real a[Nc, Nc], b[Nc, Nc], r[Nc], q[Nc], w[Nc], groups[:, :];
    input Real Psat[Nc] "Vapour pressures (NRTL, UNIQUAC, UNIFAC)";
    input Real x[Nc], T, P;
    output Real s;
  protected
    Real c[Nc], y[Nc], s0;
  algorithm
    c := exp(lnCoefficients(method, Nc, a, b, r, q, w, groups, x, T, P));
    if method == Method.PR or method == Method.PR78 or method == Method.SRK then
      y := x .* c;
      s := sum(y);
      for it in 1:100 loop
        s0 := s;
        y := x .* c ./ exp(lnCoefficients(method, Nc, a, b, r, q, w, groups, y / s, T, P, false));
        s := sum(y);
        if abs(s - s0) < 1e-10 then
          break;
        end if;
      end for;
    else
      s := sum(x .* c .* Psat) / P;
    end if;
  end vapourSum;

  function boilingTemperature "Temperature at which the sum of the mole fractions of the vapour reaches 1; 0 if it stays below"
    extends Modelica.Icons.Function;
    input Integer N;
    input Real T[N], ysum[N];
    output Real Tb;
  algorithm
    Tb := 0;
    for i in 1:N loop
      if ysum[i] > 1 + 1e-6 then
        Tb := if i == 1 then T[1] else T[i - 1] + (T[i] - T[i - 1]) * (0 - log(ysum[i - 1])) / max(log(ysum[i]) - log(ysum[i - 1]), 1e-300);
        break;
      end if;
    end for;
  end boilingTemperature;

  function solubility "Mutual solubility of two components from Tmin to Tmax"
    extends Modelica.Icons.Function;
    input Method method;
    input Real a[2, 2], b[2, 2], r[2], q[2], w[2], groups[:, :];
    input Real Tmin, Tmax, P;
    input Integer N "Number of points";
    output Boolean found "false: the components mix completely between Tmin and Tmax";
    output Real T[N], x1poor[N], x1rich[N] "Temperatures, and mole fraction of component 1 in the two liquids";
    output Boolean critical[2] "The curve begins (1) or ends (2) at a critical temperature, where the two liquids become one";
  protected
    constant Integer M = 41;
    Real Tk[M], g, x, lo, hi, Ta, Tb, t, beta, xa[2], xb[2];
    Integer first, last;
    Boolean two;
  algorithm
    found := false;
    first := 0;
    last := 0;
    critical := {false, false};
    T := fill(Tmin, N);
    x1poor := zeros(N);
    x1rich := zeros(N);
//First range of temperatures with two liquids
    for k in 1:M loop
      Tk[k] := Tmin + (Tmax - Tmin) * (k - 1) / (M - 1);
      (g, x) := instability(method, 2, a, b, r, q, w, groups, 1, 2, Tk[k], P);
      if g < 0 then
        first := if first == 0 then k else first;
        last := k;
      elseif first > 0 then
        break;
      end if;
    end for;
    if first > 0 then
      found := true;
      Ta := Tk[first];
      Tb := Tk[last];
//Critical temperatures: there the least stable mixture is just stable
      if first > 1 then
        critical[1] := true;
        lo := Tk[first - 1];
        hi := Tk[first];
        for it in 1:45 loop
          t := (lo + hi) / 2;
          (g, x) := instability(method, 2, a, b, r, q, w, groups, 1, 2, t, P);
          if g < 0 then
            hi := t;
          else
            lo := t;
          end if;
        end for;
        Ta := hi;
      end if;
      if last < M then
        critical[2] := true;
        lo := Tk[last];
        hi := Tk[last + 1];
        for it in 1:45 loop
          t := (lo + hi) / 2;
          (g, x) := instability(method, 2, a, b, r, q, w, groups, 1, 2, t, P);
          if g < 0 then
            lo := t;
          else
            hi := t;
          end if;
        end for;
        Tb := lo;
      end if;
      for i in 1:N loop
//The curve is flat at a critical temperature: put the points closer together there
        t := (i - 1) / (N - 1);
        t := if critical[1] and critical[2] then (1 - cos(3.141592653589793 * t)) / 2 elseif critical[1] then t ^ 2 elseif critical[2] then 1 - (1 - t) ^ 2 else t;
        T[i] := Ta + t * (Tb - Ta);
        (g, x) := instability(method, 2, a, b, r, q, w, groups, 1, 2, T[i], P);
        (two, beta, xa, xb) := LiquidLiquid.split(method, 2, a, b, r, q, {x, 1 - x}, T[i], P, groups, w);
        x1poor[i] := min(xa[1], xb[1]);
        x1rich[i] := max(xa[1], xb[1]);
      end for;
    end if;
  end solubility;

  function corner "Coordinates in the triangle: component 1 at the top, 2 on the left, 3 on the right"
    extends Modelica.Icons.Function;
    input Real x[3];
    output Real c[2];
  algorithm
    c := {x[3] + x[1] / 2, x[1] * 0.8660254037844386};
  end corner;

  function binodal "Tie lines of three components at T and P"
    extends Modelica.Icons.Function;
    input Method method;
    input Real a[3, 3], b[3, 3], r[3], q[3], w[3], groups[:, :];
    input Real T, P;
    input Integer N "Number of tie lines";
    input Integer start "Start at the pair of components 1: (1, 2), 2: (1, 3), 3: (2, 3); 0: automatic";
    output Integer pair "Pair of components where the tie lines start; 0: no pair forms two liquids";
    output Real xa[N, 3], xb[N, 3] "Mole fractions of the two liquids: a holds more of the first component of the pair";
    output Boolean plait "true: the last point is the plait point, where the two liquids become one";
    output Boolean other "true: another pair forms two liquids that are not part of this diagram";
    output Boolean three "true: some of the liquids split once more, so three liquids form there";
  protected
    constant Integer M = 600;
    constant Integer I[3] = {1, 1, 2}, J[3] = {2, 3, 3};
    Real xas[M, 3], xbs[M, 3], L[M] "Tie lines found on the way, and the length of the way";
    Real aT[3, 3], rT[3], D[3], x3[3, 3];
    Real g, z[3], z0[3, 3], ya[3], yb[3], m[2], d[2], n[2], dir[2], h, l, beta, f, s, t[3];
    Boolean gap[3], two;
    Integer K, k, last;
  algorithm
    pair := 0;
    plait := false;
    other := false;
    three := false;
    xa := fill(1 / 3, N, 3);
    xb := fill(1 / 3, N, 3);
    for e in 1:3 loop
      (g, f) := instability(method, 3, a, b, r, q, w, groups, I[e], J[e], T, P);
      gap[e] := g < 0;
      z0[e, :] := {if c == I[e] then f elseif c == J[e] then 1 - f else 0 for c in 1:3};
      if gap[e] and (pair == 0 or e == start) then
        pair := e;
      end if;
    end for;
    if start > 0 and pair <> start then
      pair := 0;
    end if;
    if pair > 0 then
      (two, beta, ya, yb) := LiquidLiquid.split(method, 3, a, b, r, q, z0[pair, :], T, P, groups, w);
      if ya[I[pair]] < yb[I[pair]] then
        t := ya;
        ya := yb;
        yb := t;
      end if;
      xas[1, :] := ya;
      xbs[1, :] := yb;
      L[1] := 0;
      K := 1;
//Walk from tie line to tie line: a step from the middle of the last one, at a right angle to it. First step: towards the third component
      dir := corner({if c == I[pair] or c == J[pair] then 0 else 1 for c in 1:3}) - corner((ya + yb) / 2);
      h := 0.02;
      last := 0;
      while K < M - 1 and h > 1e-6 and last == 0 loop
        d := corner(xbs[K, :]) - corner(xas[K, :]);
        l := sqrt(d * d);
        n := {-d[2], d[1]} / max(l, 1e-300);
        n := if n * dir < 0 then -n else n;
        m := (corner(xas[K, :]) + corner(xbs[K, :])) / 2 + h * n;
        z[1] := m[2] / 0.8660254037844386;
        z[3] := m[1] - z[1] / 2;
        z[2] := 1 - z[1] - z[3];
        two := true;
        if min(z) < 0 then
//Beyond the edge of the triangle: back to the edge, along the step
          t := (xas[K, :] + xbs[K, :]) / 2;
          f := 1;
          k := 1;
          for c in 1:3 loop
            if z[c] < 0 and t[c] / (t[c] - z[c]) < f then
              f := t[c] / (t[c] - z[c]);
              k := c;
            end if;
          end for;
          z := t + f * (z - t);
          z[k] := 0;
          two := f > 1e-9;
          last := k;
        end if;
        if two then
          (two, beta, ya, yb) := LiquidLiquid.split(method, 3, a, b, r, q, z, T, P, groups, w);
        end if;
        if two then
          if sum((ya - xas[K, :]) .^ 2) + sum((yb - xbs[K, :]) .^ 2) > sum((yb - xas[K, :]) .^ 2) + sum((ya - xbs[K, :]) .^ 2) then
            t := ya;
            ya := yb;
            yb := t;
          end if;
          K := K + 1;
          xas[K, :] := ya;
          xbs[K, :] := yb;
          L[K] := L[K - 1] + max(sqrt(sum((ya - xas[K - 1, :]) .^ 2)), sqrt(sum((yb - xbs[K - 1, :]) .^ 2)));
          dir := n;
          h := min(0.02, 1.5 * h);
        else
//One liquid: a smaller step, until the plait point is reached
          last := 0;
          h := h / 2;
        end if;
      end while;
      plait := last == 0;
      if plait and K > 1 then
//The plait point is the last point of the way. Close to it the square of the distance between the two liquids falls linearly.
//Without this, the way would end at a slightly different point on computers that round differently
        h := sum((xas[K, :] - xbs[K, :]) .^ 2);
        l := sum((xas[K - 1, :] - xbs[K - 1, :]) .^ 2);
        f := if l > h then min(1, h / (l - h)) else 0;
        ya := (xas[K, :] + xbs[K, :]) / 2;
        ya := ya + f * (ya - (xas[K - 1, :] + xbs[K - 1, :]) / 2);
        K := K + 1;
        xas[K, :] := ya;
        xbs[K, :] := ya;
        L[K] := L[K - 1] + sqrt(h) / 2;
      end if;
      for e in 1:3 loop
        if gap[e] and e <> pair and not (last > 0 and I[e] <> last and J[e] <> last) then
          other := true;
        end if;
      end for;
      aT := a;
      rT := r;
      if method == Method.PR or method == Method.PR78 or method == Method.SRK then
        (aT, rT) := CubicEOS.pairTerms(LiquidLiquid.kind(method), 3, r, q, w, a, T);
      end if;
//N tie lines with equal distances along the curve. They are closer together at the plait point, where the curve bends
      k := 1;
      for i in 1:N loop
        s := (i - 1) / (N - 1);
        s := L[K] * (if plait then 1 - (1 - s) ^ 2 else s);
        while k < K - 1 and L[min(k + 1, M)] < s loop
          k := k + 1;
        end while;
        f := if K > 1 then min(1, max(0, (s - L[k]) / max(L[k + 1] - L[k], 1e-300))) else 0;
        if i == N then
          xa[i, :] := if plait then (xas[K, :] + xbs[K, :]) / 2 else xas[K, :];
          xb[i, :] := if plait then xa[i, :] else xbs[K, :];
        elseif i == 1 or K == 1 then
          xa[i, :] := xas[1, :];
          xb[i, :] := xbs[1, :];
        else
          z := ((1 - f) * (xas[k, :] + xbs[k, :]) + f * (xas[k + 1, :] + xbs[k + 1, :])) / 2;
          (two, beta, ya, yb) := LiquidLiquid.split(method, 3, a, b, r, q, z, T, P, groups, w);
          if not two then
            ya := xas[k, :];
            yb := xbs[k, :];
          elseif sum((ya - xas[k, :]) .^ 2) + sum((yb - xbs[k, :]) .^ 2) > sum((yb - xas[k, :]) .^ 2) + sum((ya - xbs[k, :]) .^ 2) then
            t := ya;
            ya := yb;
            yb := t;
          end if;
          xa[i, :] := ya;
          xb[i, :] := yb;
        end if;
        if not (plait and i == N) then
          (D, x3) := LiquidLiquid.unstable(method, 3, aT, b, rT, q, groups, xa[i, :], T, P);
          three := three or min(D) < -1e-7;
        end if;
      end for;
    end if;
  end binodal;

  function tieLines "One line without gaps that draws Nties tie lines: along one liquid, across, along the other liquid, and so on"
    extends Modelica.Icons.Function;
    input Integer N, Nties;
    input Real xa[N, 3], xb[N, 3];
    output Real c[N + Nties, 2];
  protected
    Integer k, j;
    Boolean ina;
  algorithm
    k := 0;
    j := 0;
    ina := true;
    for i in 1:N loop
      k := k + 1;
      c[k, :] := corner(if ina then xa[i, :] else xb[i, :]);
      if j < Nties and i >= 1 + integer(floor(j * (N - 1) / Nties + 1e-9)) then
        j := j + 1;
        ina := not ina;
        k := k + 1;
        c[k, :] := corner(if ina then xa[i, :] else xb[i, :]);
      end if;
    end for;
  end tieLines;
  annotation(
    Documentation(info = "<html><head></head><body><p>Functions of the diagrams. Every point is calculated by <a href=\"modelica://OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid.split\">LiquidLiquid.split</a>, as in the decanter.</p>
<ul>
<li><b>solubility</b> searches the range of temperatures with two liquids, and its critical temperatures. Two components form two liquids where x<sub>1</sub> d(ln a<sub>1</sub>)/dx<sub>1</sub> becomes negative for some composition (a<sub>1</sub>: activity).</li>
<li><b>binodal</b> starts at two components that form two liquids. From the middle of each tie line it goes a step at a right angle to the line, and calculates the next one. This continues up to the plait point, or to another side of the triangle.</li>
</ul></body></html>"));
end Functions;
