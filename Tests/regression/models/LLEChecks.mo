package LLEChecks "Two liquids (LiquidLiquid.split) against values calculated outside the library"
  import data = OMChemSim.Files.ChemsepDatabase;
  import TF = OMChemSim.Files.ThermodynamicFunctions;
  import LL = OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid;

  partial model Check "Balance and equal activities in both liquids"
    extends Modelica.Icons.Example;
    parameter Integer Nc = 2;
    parameter LL.Method method;
    parameter Real a[Nc, Nc] = zeros(Nc, Nc), b[Nc, Nc] = zeros(Nc, Nc), r[Nc] = zeros(Nc), q[Nc] = zeros(Nc), w[Nc] = zeros(Nc), groups[:, :] = zeros(0, 0);
    parameter Real z[Nc], T = 298.15, P = 101325;
    parameter Boolean eos = false;
    Boolean two;
    Real beta, x1[Nc], x2[Nc];
    Real aT[Nc, Nc], rT[Nc];
    Real err "Largest difference of ln(activity) between the two liquids";
  equation
    (two, beta, x1, x2) = LL.split(method, Nc, a, b, r, q, z, T, P, groups, w);
    if eos then
      (aT, rT) = TF.CubicEOS.pairTerms(LL.kind(method), Nc, r, q, w, a, T);
    else
      aT = a;
      rT = r;
    end if;
    err = max(abs(log(x1) + LL.lnCoefficients(method, Nc, aT, b, rT, q, x1, T, P, groups) - log(x2) - LL.lnCoefficients(method, Nc, aT, b, rT, q, x2, T, P, groups)));
    assert(max(abs((1 - beta) * x1 + beta * x2 - z)) < 1e-10, "The component balance of the two liquids is not closed");
    assert(err < 1e-8, "The activities in the two liquids differ: " + String(err));
  end Check;

  model ButanolNRTL "1-butanol and water"
    extends Check(method = LL.Method.NRTL, a = BIPS[:, :, 1], b = BIPS[:, :, 2], z = {0.2, 0.8});
    parameter Real BIPS[2, 2, 2] = TF.BIPNRTL(2, {c1.CAS, c2.CAS});
    parameter data.Onebutanol c1;
    parameter data.Water c2;
  equation
    assert(two and abs(max(x1[1], x2[1]) - 0.399149478) < 1e-7 and abs(min(x1[1], x2[1]) - 0.00552781696) < 1e-8, "Solubilities of 1-butanol and water with NRTL");
  end ButanolNRTL;

  model ButanolUNIQUAC
    extends Check(method = LL.Method.UNIQUAC, a = TF.BIPUNIQUAC(2, {c1.CAS, c2.CAS}), r = {c1.UniquacR, c2.UniquacR}, q = {c1.UniquacQ, c2.UniquacQ}, z = {0.2, 0.8});
    parameter data.Onebutanol c1;
    parameter data.Water c2;
  equation
    assert(two and abs(max(x1[1], x2[1]) - 0.61919735) < 1e-7 and abs(min(x1[1], x2[1]) - 0.00989579613) < 1e-8, "Solubilities of 1-butanol and water with UNIQUAC");
  end ButanolUNIQUAC;

  model ButanolUNIFAC "Groups CH3, CH2, OH and H2O"
    extends Check(method = LL.Method.UNIFAC, z = {0.2, 0.8}, groups = {{1, 3, 1, 0}, {0, 0, 0, 1}, {0.9011, 0.6744, 1.0, 0.92}, {0.848, 0.54, 1.2, 1.4}, {0, 0, 986.5, 1318}, {0, 0, 986.5, 1318}, {156.4, 156.4, 0, 353.5}, {300, 300, -229.1, 0}});
  equation
    assert(two, "1-butanol and water must form two liquids with UNIFAC");
  end ButanolUNIFAC;

  model HexanePR "Water and n-hexane"
    extends Check(method = LL.Method.PR, eos = true, a = [0, 0.5; 0.5, 0], r = {c1.Tc, c2.Tc}, q = {c1.Pc, c2.Pc}, w = {c1.AF, c2.AF}, z = {0.4, 0.6}, T = 320, P = 1e6);
    parameter data.Water c1;
    parameter data.Nhexane c2;
  equation
    assert(two and abs(min(x1[1], x2[1]) - 0.000997005544) < 1e-9 and abs(min(beta, 1 - beta) - 0.3994012) < 1e-7, "Water in n-hexane with Peng-Robinson");
  end HexanePR;

  model HexaneSRK
    extends Check(method = LL.Method.SRK, eos = true, a = [0, 0.5; 0.5, 0], r = {c1.Tc, c2.Tc}, q = {c1.Pc, c2.Pc}, w = {c1.AF, c2.AF}, z = {0.4, 0.6}, T = 320, P = 1e6);
    parameter data.Water c1;
    parameter data.Nhexane c2;
  equation
    assert(two and abs(min(x1[1], x2[1]) - 0.00105323178) < 1e-9, "Water in n-hexane with Soave-Redlich-Kwong");
  end HexaneSRK;

  model ThreeComponents "Water, benzene and ethanol: two liquids, one liquid with much ethanol, and the limit without ethanol"
    extends Check(Nc = 3, method = LL.Method.UNIQUAC, a = TF.BIPUNIQUAC(3, {c1.CAS, c2.CAS, c3.CAS}), r = {c1.UniquacR, c2.UniquacR, c3.UniquacR}, q = {c1.UniquacQ, c2.UniquacQ, c3.UniquacQ}, z = {0.5, 0.3, 0.2});
    parameter data.Water c1;
    parameter data.Benzene c2;
    parameter data.Ethanol c3;
    Boolean two1, two0;
    Real beta1, y1[3], y2[3], beta0, v1[3], v2[3];
  equation
    (two1, beta1, y1, y2) = LL.split(method, 3, a, b, r, q, {0.2, 0.1, 0.7}, T);
    (two0, beta0, v1, v2) = LL.split(method, 3, a, b, r, q, {0.5, 0.5, 0}, T);
    assert(two and abs(max(x1[1], x2[1]) - 0.740776393) < 1e-7 and abs(max(x1[2], x2[2]) - 0.856961484) < 1e-7 and abs(max(x1[3], x2[3]) - 0.234042466) < 1e-7, "Water, benzene and ethanol with UNIQUAC");
    assert(not two1 and beta1 == 0 and max(abs(y1 - {0.2, 0.1, 0.7})) < 1e-12 and max(abs(y2 - y1)) < 1e-12, "With much ethanol there must be one liquid");
    assert(two0 and max(v1[3], v2[3]) == 0, "A component that is absent must stay absent");
  end ThreeComponents;

  model NearCriticalPoint "Two liquids with almost the same composition, close to their critical point"
    extends Check(Nc = 3, method = LL.Method.NRTL, a = [0, 494.464835, 1102.95365; 906.350604, 0, 1304.840646; 609.554966, 1097.468435, 0], b = [0, 0.366378, 0.348235; 0.366378, 0, 0.203893; 0.348235, 0.203893, 0], z = {0.5621, 0.0482, 0.3897}, T = 319);
  equation
    assert(two and max(abs(x1 - x2)) > 0.01, "The two liquids near the critical point were not found");
  end NearCriticalPoint;
end LLEChecks;
