package LiquidDiagramChecks "Solubility curves and triangle diagrams: known results, other packages, and mistakes that must stop the simulation"
  import data = OMChemSim.Files.ChemsepDatabase;
  import TL = OMChemSim.Files.Models.TwoLiquids;
  import OMChemSim.LiquidLiquidDiagrams.Solubility;
  import OMChemSim.LiquidLiquidDiagrams.Triangle;

  model CriticalTemperature "NRTL with alpha = 0: the two liquids become one exactly at T = (A12 + A21) / (2 R), x = 0.5"
    extends Modelica.Icons.Example;
    parameter data.Benzene benz;
    parameter data.Water wat;
    extends Solubility(C = {benz, wat}, Tmin = 250, Tmax = 400, P = 1e7, redeclare model Liquids = TL.NRTL(A_cc = {{0, 500}, {800, 0}}, alpha_cc = zeros(2, 2)));
  equation
    assert(critical[2] and not critical[1] and abs(T[N] - 1300 / 2 / 1.98721) < 1e-4, "Critical temperature " + String(T[N], significantDigits = 9));
    assert(abs(x1poor[N] - 0.5) < 1e-3 and abs(x1rich[N] - 0.5) < 1e-3, "Composition at the critical temperature");
    for i in 1:N - 1 loop
      assert(abs(x1poor[i] + x1rich[i] - 1) < 1e-6, "This curve must be symmetrical, point " + String(i) + ": " + String(x1poor[i]) + ", " + String(x1rich[i]));
    end for;
  end CriticalTemperature;

  model LowerCriticalTemperature "Methane and n-hexane at 70 bar with Peng-Robinson: one liquid in the cold, two liquids near the critical point of methane"
    extends Modelica.Icons.Example;
    parameter data.Methane meth;
    parameter data.Nhexane hex;
    extends Solubility(C = {meth, hex}, Tmin = 150, Tmax = 210, P = 7e6, redeclare model Liquids = TL.PengRobinson);
  equation
    assert(critical[1] and not critical[2] and T[1] > 170 and T[1] < 176 and abs(x1poor[1] - x1rich[1]) < 2e-3, "The curve must begin at a critical temperature");
  end LowerCriticalTemperature;

  model AgainstDecanter "1-butanol and water at 298.15 K: the curve and the decanter must agree"
    extends Modelica.Icons.Example;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    parameter data.GeneralProperties C[2] = {but, wat};
    model L = TL.NRTL(A_cc = {{0, 345.11}, {2142.56, 0}}, alpha_cc = {{0, 0.4}, {0.4, 0}});
    Solubility D(C = C, Tmin = 298.15, Tmax = 318.15, N = 5, redeclare model Liquids = L);
    OMChemSim.Examples.Decanter.MS S1(Nc = 2, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.25, 0.75}), S2(Nc = 2, C = C), S3(Nc = 2, C = C);
    OMChemSim.UnitOperations.Decanter B1(Nc = 2, C = C, redeclare model Liquids = L);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, S2.In);
    connect(B1.Out2, S3.In);
    assert(abs(D.x1rich[1] - S2.x_pc[1, 1]) < 1e-8 and abs(D.x1poor[1] - S3.x_pc[1, 1]) < 1e-8, "Curve and decanter differ");
    assert(abs(D.w1poor[1] - S3.xm_pc[1, 1]) < 1e-8, "Mass fractions differ");
  end AgainstDecanter;

  model HexaneWaterPR
    extends Modelica.Icons.Example;
    parameter data.Nhexane hex;
    parameter data.Water wat;
    extends Solubility(C = {hex, wat}, Tmin = 290, Tmax = 400, P = 3e6, N = 21, redeclare model Liquids = TL.PengRobinson);
  end HexaneWaterPR;

  model ButanolBenzeneWater "Two of the three pairs form two liquids: the area reaches from one side of the triangle to the other"
    extends Modelica.Icons.Example;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    parameter data.Benzene benz;
    extends Triangle(C = {but, wat, benz}, N = 21, redeclare model Liquids = TL.NRTL(A_cc = {{0, 345.11, 200}, {2142.56, 0, 3562.82}, {900, 2405.56, 0}}, alpha_cc = {{0, 0.4, 0.3}, {0.4, 0, 0.2}, {0.3, 0.2, 0}}));
  equation
    assert(not plait and not other and not three and pair == 1 and max(xa[N, 1], xb[N, 1]) < 1e-12, "The area must end at the side of water and benzene");
  end ButanolBenzeneWater;

  model StartAtOtherSide "As ButanolBenzeneWater, beginning at the other side"
    extends ButanolBenzeneWater_(start = 3);
  equation
    assert(pair == 3 and not plait and max(xa[N, 3], xb[N, 3]) < 1e-12, "The area must end at the side of 1-butanol and water");
  end StartAtOtherSide;

  partial model ButanolBenzeneWater_
    extends Modelica.Icons.Example;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    parameter data.Benzene benz;
    extends Triangle(C = {but, wat, benz}, N = 21, redeclare model Liquids = TL.NRTL(A_cc = {{0, 345.11, 200}, {2142.56, 0, 3562.82}, {900, 2405.56, 0}}, alpha_cc = {{0, 0.4, 0.3}, {0.4, 0, 0.2}, {0.3, 0.2, 0}}));
  end ButanolBenzeneWater_;

  model PlaitPointUNIFAC "Ethanol, water and 1-butanol with UNIFAC"
    extends Modelica.Icons.Example;
    parameter data.Ethanol eth;
    parameter data.Water wat;
    parameter data.Onebutanol but;
    extends Triangle(C = {eth, wat, but}, N = 21, redeclare model Liquids = TL.UNIFAC(Ng = 4, nu_cg = {{1, 1, 1, 0}, {0, 0, 0, 1}, {1, 3, 1, 0}}, R_g = {0.9011, 0.6744, 1.0, 0.92}, Q_g = {0.848, 0.54, 1.2, 1.4}, a_gg = {{0, 0, 986.5, 1318}, {0, 0, 986.5, 1318}, {156.4, 156.4, 0, 353.5}, {300, 300, -229.1, 0}}));
  equation
    assert(plait and not three and pair == 3, "The curve must end at a plait point");
  end PlaitPointUNIFAC;

  model ThreeLiquids "All three pairs form two liquids, and in the middle there are three: warnings"
    extends Modelica.Icons.Example;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    parameter data.Benzene benz;
    extends Triangle(C = {but, wat, benz}, N = 21, P = 1e7, redeclare model Liquids = TL.NRTL(A_cc = {{0, 2000, 2000}, {2000, 0, 2000}, {2000, 2000, 0}}, alpha_cc = {{0, 0.2, 0.2}, {0.2, 0, 0.2}, {0.2, 0.2, 0}}));
  equation
    assert(three, "Three liquids must be recognised");
  end ThreeLiquids;

  model MixCompletely "Expected to stop: ethanol and water have no curve"
    extends Modelica.Icons.Example;
    parameter data.Ethanol eth;
    parameter data.Water wat;
    extends Solubility(C = {eth, wat}, redeclare model Liquids = TL.NRTL);
  end MixCompletely;

  model NoPairForTriangle "Expected to stop: no two of acetone, methanol and water form two liquids"
    extends Modelica.Icons.Example;
    parameter data.Acetone ace;
    parameter data.Methanol meth;
    parameter data.Water wat;
    extends Triangle(C = {ace, meth, wat}, redeclare model Liquids = TL.NRTL);
  end NoPairForTriangle;

  model NoPackage "Expected to stop: no thermodynamic package chosen"
    extends Modelica.Icons.Example;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    extends Solubility(C = {but, wat});
  end NoPackage;
end LiquidDiagramChecks;
