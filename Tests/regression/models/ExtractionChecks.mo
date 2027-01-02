package ExtractionChecks "Extraction column: known results, options, packages, and mistakes that must stop the simulation"
  import data = OMChemSim.Files.ChemsepDatabase;
  import TL = OMChemSim.Files.Models.TwoLiquids;
  import OMChemSim.Types.ExtractionSpec;
  import OMChemSim.UnitOperations.ExtractionColumn;
  import MSA = OMChemSim.Examples.Extraction.MS;

  model AcetoneNRTL "Parameters of the example"
    extends TL.NRTL(A_cc = {{0, 814.1435, -396.4935}, {1324.9767, 0, 3562.82}, {886.5703, 2405.56, 0}}, alpha_cc = {{0, 0.5663, 0.2971}, {0.5663, 0, 0.2}, {0.2971, 0.2, 0}});
  end AcetoneNRTL;

  partial model Column "Acetone, water and benzene"
    extends Modelica.Icons.Example;
    parameter data.Acetone ace;
    parameter data.Water wat;
    parameter data.Benzene benz;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {ace, wat, benz};
    parameter Integer Nt = 5;
    parameter Real TF = 298.15, TS = 298.15, FS = 20, T_spec = 298.15;
    parameter ExtractionSpec Spec = ExtractionSpec.Adiabatic;
    MSA S1(Nc = Nc, C = C, IsFeed = true, T_feed = TF, P_feed = 101325, F_feed = 100, z_feed = {0.05, 0.95, 0}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = TS, P_feed = 101325, F_feed = FS, z_feed = {0, 0, 1}), S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    ExtractionColumn B1(Nc = Nc, C = C, Nt = Nt, redeclare model Liquids = AcetoneNRTL, Spec = Spec, T_spec = T_spec);
  equation
    connect(S1.Out, B1.In_Top);
    connect(S2.Out, B1.In_Bot);
    connect(B1.Out_Top, S3.In);
    connect(B1.Out_Bot, S4.In);
  end Column;

  model AgainstDWSIM "Five stages: compositions of DWSIM's absorption column in extractor mode"
    extends Column;
  equation
    assert(max(abs(B1.xheavy[:, 1] - {0.0203606, 0.00918281, 0.00425974, 0.00186810, 0.000644113})) < 1e-6, "Acetone in the water differs from DWSIM");
    assert(max(abs(B1.xlight[:, 1] - {0.1969126, 0.0868272, 0.0391724, 0.0168977, 0.00577382})) < 1e-6, "Acetone in the benzene differs from DWSIM");
    assert(max(abs(S3.F_p[1] * S3.x_pc[1, :] + S4.F_p[1] * S4.x_pc[1, :] - S1.F_p[1] * S1.x_pc[1, :] - S2.F_p[1] * S2.x_pc[1, :])) < 1e-9, "Component balance");
  end AgainstDWSIM;

  model AgainstDecanter "One stage is the same as a mixer and a decanter"
    extends Column(Nt = 1);
    OMChemSim.Examples.Decanter.ExtractionStage D;
  equation
    assert(max(abs(S3.x_pc[1, :] - D.S4.x_pc[1, :])) < 1e-8 and max(abs(S4.x_pc[1, :] - D.S5.x_pc[1, :])) < 1e-8 and abs(S3.F_p[1] - D.S4.F_p[1]) < 1e-6, "One stage and the decanter differ");
  end AgainstDecanter;

  model ThirtyStages
    extends Column(Nt = 30);
  equation
    assert(S4.x_pc[1, 1] < 1e-9 and S4.x_pc[1, 1] > 0, "The water must be almost free of acetone");
  end ThirtyStages;

  model WarmSolvent "Adiabatic, with solvent at 320 K: temperatures between those of the feeds, and no heat"
    extends Column(TS = 320);
  equation
    assert(min(B1.T) > 298.15 and max(B1.T) < 320 and abs(B1.Q) < 1e-3, "Temperatures or energy balance");
  end WarmSolvent;

  model Isothermal "All stages at 310 K"
    extends Column(Spec = ExtractionSpec.Isothermal, T_spec = 310);
  equation
    assert(max(abs(B1.T - fill(310, Nt))) < 1e-9 and B1.Q > 0 and abs(S3.T - 310) < 1e-9 and abs(S4.T - 310) < 1e-9, "The column must be heated to 310 K");
  end Isothermal;

  model SolventForPurity "The solvent flow is calculated for 0.0005 acetone in the water"
    extends Modelica.Icons.Example;
    parameter data.Acetone ace;
    parameter data.Water wat;
    parameter data.Benzene benz;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {ace, wat, benz};
    MSA S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.05, 0.95, 0}), S2(Nc = Nc, C = C, Fg = 20), S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    ExtractionColumn B1(Nc = Nc, C = C, Nt = 5, redeclare model Liquids = AcetoneNRTL);
  equation
    connect(S1.Out, B1.In_Top);
    connect(S2.Out, B1.In_Bot);
    connect(B1.Out_Top, S3.In);
    connect(B1.Out_Bot, S4.In);
    S2.T = 298.15;
    S2.P = 101325;
    S2.x_pc[1, :] = {0, 0, 1};
    S4.x_pc[1, 1] = 0.0005;
    assert(S2.F_p[1] > 20 and S2.F_p[1] < 25, "Solvent flow");
  end SolventForPurity;

  model HeavySolvent "Chloroform is heavier than water: the solvent enters at the top (UNIQUAC)"
    extends Modelica.Icons.Example;
    constant Real a[3, 3] = {{0, 450, -250}, {-50, 0, 600}, {150, 1200, 0}};
    model MS
      extends OMChemSim.Streams.MaterialStream;
      extends OMChemSim.Files.ThermodynamicPackages.UNIQUAC(a = ExtractionChecks.HeavySolvent.a);
    end MS;
    parameter data.Acetone ace;
    parameter data.Water wat;
    parameter data.Chloroform chl;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {ace, wat, chl};
    MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 20, z_feed = {0, 0, 1}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.05, 0.95, 0}), S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    ExtractionColumn B1(Nc = Nc, C = C, Nt = 4, redeclare model Liquids = TL.UNIQUAC(a = a));
  equation
    connect(S1.Out, B1.In_Top);
    connect(S2.Out, B1.In_Bot);
    connect(B1.Out_Top, S3.In);
    connect(B1.Out_Bot, S4.In);
    assert(B1.toLight_c[1] < 0.1 and S4.x_pc[1, 3] > 0.5 and min(B1.rhoheavy - B1.rholight) > 0, "The chloroform at the bottom must contain the acetone");
  end HeavySolvent;

  model MSPR
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.PengRobinson;
  end MSPR;

  model MSSRK
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end MSSRK;

  partial model Washing "Water takes methanol out of n-hexane, with an equation of state and feeds of different temperatures"
    extends Modelica.Icons.Example;
    replaceable model MS = OMChemSim.Streams.MaterialStream;
    replaceable model Liquids = TL.NotChosen constrainedby TL.Liquids;
    parameter data.Methanol meth;
    parameter data.Water wat;
    parameter data.Nhexane hex;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {meth, wat, hex};
    MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 300, P_feed = 2e6, F_feed = 30, z_feed = {0, 1, 0}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 310, P_feed = 2e6, F_feed = 100, z_feed = {0.03, 0, 0.97}), S3(Nc = Nc, C = C, Pg = 2e6), S4(Nc = Nc, C = C, Pg = 2e6);
    ExtractionColumn B1(Nc = Nc, C = C, Nt = 4, redeclare model Liquids = Liquids);
  equation
    connect(S1.Out, B1.In_Top);
    connect(S2.Out, B1.In_Bot);
    connect(B1.Out_Top, S3.In);
    connect(B1.Out_Bot, S4.In);
    assert(abs(B1.Q) < 1e-2, "The energy balance must be closed with the enthalpies of the streams: Q = " + String(B1.Q));
    assert(max(abs(S3.F_p[1] * S3.x_pc[1, :] + S4.F_p[1] * S4.x_pc[1, :] - S1.F_p[1] * S1.x_pc[1, :] - S2.F_p[1] * S2.x_pc[1, :])) < 1e-9, "Component balance");
  end Washing;

  model WashingPR
    extends Washing(redeclare model MS = MSPR, redeclare model Liquids = TL.PengRobinson);
  end WashingPR;

  model WashingSRK
    extends Washing(redeclare model MS = MSSRK, redeclare model Liquids = TL.SoaveRedlichKwong);
  end WashingSRK;

  model UNIFAC "Ethanol from water into 1-butanol"
    extends Modelica.Icons.Example;
    constant Integer nu[3, 4] = {{1, 1, 1, 0}, {0, 0, 0, 1}, {1, 3, 1, 0}};
    constant Real R[4] = {0.9011, 0.6744, 1.0, 0.92}, Q[4] = {0.848, 0.54, 1.2, 1.4};
    constant Real a[4, 4] = {{0, 0, 986.5, 1318}, {0, 0, 986.5, 1318}, {156.4, 156.4, 0, 353.5}, {300, 300, -229.1, 0}};
    model MS
      extends OMChemSim.Streams.MaterialStream;
      extends OMChemSim.Files.ThermodynamicPackages.UNIFAC(Ng = 4, nu_cg = nu, R_g = R, Q_g = Q, a_gg = a);
    end MS;
    parameter data.Ethanol eth;
    parameter data.Water wat;
    parameter data.Onebutanol but;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {eth, wat, but};
    MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.02, 0.98, 0}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 50, z_feed = {0, 0, 1}), S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    ExtractionColumn B1(Nc = Nc, C = C, Nt = 4, redeclare model Liquids = TL.UNIFAC(Ng = 4, nu_cg = nu, R_g = R, Q_g = Q, a_gg = a));
  equation
    connect(S1.Out, B1.In_Top);
    connect(S2.Out, B1.In_Bot);
    connect(B1.Out_Top, S3.In);
    connect(B1.Out_Bot, S4.In);
  end UNIFAC;

  model TooLittleSolvent "Expected to stop: 0.01 mol/s of benzene dissolve completely in the water"
    extends Column(FS = 0.01);
  end TooLittleSolvent;

  model VapourFeed "Expected to stop: the benzene is a vapour at 370 K"
    extends Column(TS = 370);
  end VapourFeed;

  model FeedsSwapped "Expected to stop: the lighter feed enters at the top"
    extends Modelica.Icons.Example;
    parameter data.Acetone ace;
    parameter data.Water wat;
    parameter data.Benzene benz;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {ace, wat, benz};
    MSA S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.05, 0.95, 0}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 20, z_feed = {0, 0, 1}), S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    ExtractionColumn B1(Nc = Nc, C = C, Nt = 5, redeclare model Liquids = AcetoneNRTL);
  equation
    connect(S2.Out, B1.In_Top);
    connect(S1.Out, B1.In_Bot);
    connect(B1.Out_Top, S3.In);
    connect(B1.Out_Bot, S4.In);
  end FeedsSwapped;

  model NoPackage "Expected to stop: no thermodynamic package chosen"
    extends Modelica.Icons.Example;
    parameter data.Acetone ace;
    parameter data.Water wat;
    parameter data.Benzene benz;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {ace, wat, benz};
    MSA S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.05, 0.95, 0}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 20, z_feed = {0, 0, 1}), S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    ExtractionColumn B1(Nc = Nc, C = C, Nt = 5);
  equation
    connect(S1.Out, B1.In_Top);
    connect(S2.Out, B1.In_Bot);
    connect(B1.Out_Top, S3.In);
    connect(B1.Out_Bot, S4.In);
  end NoPackage;
end ExtractionChecks;
