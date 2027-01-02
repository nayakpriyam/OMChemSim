package DecanterChecks "Decanter: ways to give the temperature, packages, one liquid, and mistakes that must stop the simulation"
  import data = OMChemSim.Files.ChemsepDatabase;
  import TL = OMChemSim.Files.Models.TwoLiquids;
  import OMChemSim.Types.DecanterSpec;
  import OMChemSim.UnitOperations.Decanter;
  import MSB = OMChemSim.Examples.Decanter.MS;

  model ButanolNRTL "Parameters of the examples"
    extends TL.NRTL(A_cc = {{0, 345.11}, {2142.56, 0}}, alpha_cc = {{0, 0.4}, {0.4, 0}});
  end ButanolNRTL;

  partial model Butanol "1-butanol and water"
    extends Modelica.Icons.Example;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    parameter Integer Nc = 2;
    parameter data.GeneralProperties C[Nc] = {but, wat};
    parameter Real z[Nc] = {0.25, 0.75};
    MSB S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = z), S2(Nc = Nc, C = C), S3(Nc = Nc, C = C);
  end Butanol;

  partial model One "One decanter"
    extends Butanol;
    parameter DecanterSpec Spec = DecanterSpec.InletTemperature;
    parameter Real T = 0, Q = 0;
    Decanter B1(Nc = Nc, C = C, redeclare model Liquids = ButanolNRTL, Spec = Spec, Tout_spec = T, Q_spec = Q);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, S2.In);
    connect(B1.Out2, S3.In);
  end One;

  model TemperatureAndHeat "The heat calculated for an outlet temperature of 330 K gives this temperature in a second decanter"
    extends One(Spec = DecanterSpec.OutletTemperature, T = 330);
    MSB S4(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = z), S5(Nc = Nc, C = C), S6(Nc = Nc, C = C);
    Decanter B2(Nc = Nc, C = C, redeclare model Liquids = ButanolNRTL, Spec = DecanterSpec.HeatDuty, Q_spec = 348913.66732);
  equation
    connect(S4.Out, B2.In);
    connect(B2.Out1, S5.In);
    connect(B2.Out2, S6.In);
    assert(abs(B1.Q - 348913.66732) < 1e-2 and abs(B2.Tout - 330) < 1e-5, "Q and T do not agree");
    assert(max(abs(S2.F_p[1] * S2.x_pc[1, :] + S3.F_p[1] * S3.x_pc[1, :] - S1.F_p[1] * S1.x_pc[1, :])) < 1e-7, "Component balance");
  end TemperatureAndHeat;

  model Adiabatic
    extends One(Spec = DecanterSpec.HeatDuty);
  equation
    assert(abs(B1.Tout - 298.15) < 1e-5, "The temperature must stay the same");
  end Adiabatic;

  model HeatFromEnergyStream
    extends One(Spec = DecanterSpec.Equation);
    OMChemSim.Streams.EnergyStream E1;
  equation
    connect(E1.Out, B1.En);
    E1.Q = -1e5;
    assert(B1.Tout < 290, "The decanter must be cooled");
  end HeatFromEnergyStream;

  model TemperatureFromComposition "Temperature at which 1-butanol reaches a mole fraction of 0.03 in the water"
    extends One(Spec = DecanterSpec.Equation);
  equation
    S3.x_pc[1, 1] = 0.03;
    assert(abs(B1.Tout - 324.60602) < 1e-3 and abs(B1.rho_s[1] - 820.17894) < 1e-3 and abs(B1.rho_s[2] - 958.76442) < 1e-3, "Temperature and densities");
  end TemperatureFromComposition;

  model OneLiquid "Too little 1-butanol for two liquids: everything leaves through Out1, with a warning"
    extends One(z = {0.01, 0.99});
  equation
    assert(not B1.two and abs(S2.F_p[1] - 100) < 1e-9 and abs(S3.F_p[1]) < 1e-9 and abs(S2.x_pc[1, 1] - 0.01) < 1e-12, "All the liquid must leave through Out1");
  end OneLiquid;

  model PressureDrop
    extends Butanol;
    Decanter B1(Nc = Nc, C = C, redeclare model Liquids = ButanolNRTL, Pdel = 5000);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, S2.In);
    connect(B1.Out2, S3.In);
    assert(abs(S2.P - 96325) < 1e-6 and abs(S3.P - 96325) < 1e-6, "Pressure of the outlets");
  end PressureDrop;

  model FeedFromOutletFlow "The flow of the heavy liquid is given instead of the feed"
    extends Modelica.Icons.Example;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    parameter Integer Nc = 2;
    parameter data.GeneralProperties C[Nc] = {but, wat};
    MSB S1(Nc = Nc, C = C), S2(Nc = Nc, C = C), S3(Nc = Nc, C = C);
    Decanter B1(Nc = Nc, C = C, redeclare model Liquids = ButanolNRTL);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, S2.In);
    connect(B1.Out2, S3.In);
    S1.T = 298.15;
    S1.P = 101325;
    S1.x_pc[1, :] = {0.25, 0.75};
    S3.F_p[1] = 30;
  end FeedFromOutletFlow;

  model HeavySolvent "Water floats on chloroform (UNIQUAC): the organic liquid leaves through Out2"
    extends Modelica.Icons.Example;
    model MS
      extends OMChemSim.Streams.MaterialStream;
      extends OMChemSim.Files.ThermodynamicPackages.UNIQUAC(a = {{0, 1200}, {600, 0}});
    end MS;
    parameter data.Chloroform chl;
    parameter data.Water wat;
    parameter Integer Nc = 2;
    parameter data.GeneralProperties C[Nc] = {chl, wat};
    MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 200000, F_feed = 100, z_feed = {0.5, 0.5}), S2(Nc = Nc, C = C), S3(Nc = Nc, C = C);
    Decanter B1(Nc = Nc, C = C, redeclare model Liquids = TL.UNIQUAC(a = {{0, 1200}, {600, 0}}));
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, S2.In);
    connect(B1.Out2, S3.In);
    assert(B1.two and S2.x_pc[1, 2] > 0.9 and S3.x_pc[1, 1] > 0.8 and B1.rho_s[2] > 1300, "Chloroform is the heavy liquid");
  end HeavySolvent;

  model UNIFAC "1-butanol and water with UNIFAC"
    extends Modelica.Icons.Example;
    constant Integer nu[2, 4] = {{1, 3, 1, 0}, {0, 0, 0, 1}};
    constant Real R[4] = {0.9011, 0.6744, 1.0, 0.92}, Q[4] = {0.848, 0.54, 1.2, 1.4};
    constant Real a[4, 4] = {{0, 0, 986.5, 1318}, {0, 0, 986.5, 1318}, {156.4, 156.4, 0, 353.5}, {300, 300, -229.1, 0}};
    model MS
      extends OMChemSim.Streams.MaterialStream;
      extends OMChemSim.Files.ThermodynamicPackages.UNIFAC(Ng = 4, nu_cg = nu, R_g = R, Q_g = Q, a_gg = a);
    end MS;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    parameter Integer Nc = 2;
    parameter data.GeneralProperties C[Nc] = {but, wat};
    MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.25, 0.75}), S2(Nc = Nc, C = C), S3(Nc = Nc, C = C);
    Decanter B1(Nc = Nc, C = C, redeclare model Liquids = TL.UNIFAC(Ng = 4, nu_cg = nu, R_g = R, Q_g = Q, a_gg = a));
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, S2.In);
    connect(B1.Out2, S3.In);
    assert(B1.two, "1-butanol and water must form two liquids with UNIFAC");
  end UNIFAC;

  partial model Hexane "Water and n-hexane with an equation of state, adiabatic: the temperature must stay the same"
    extends Modelica.Icons.Example;
    replaceable model MS = OMChemSim.Streams.MaterialStream;
    replaceable model Liquids = TL.NotChosen constrainedby TL.Liquids;
    parameter data.Water wat;
    parameter data.Nhexane hex;
    parameter Integer Nc = 2;
    parameter data.GeneralProperties C[Nc] = {wat, hex};
    MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 320, P_feed = 1e6, F_feed = 100, z_feed = {0.4, 0.6}), S2(Nc = Nc, C = C, Pg = 1e6, Tguess = 320), S3(Nc = Nc, C = C, Pg = 1e6, Tguess = 320);
    Decanter B1(Nc = Nc, C = C, redeclare model Liquids = Liquids, Spec = DecanterSpec.HeatDuty);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, S2.In);
    connect(B1.Out2, S3.In);
    assert(B1.two and abs(B1.Tout - 320) < 1e-4 and S3.x_pc[1, 1] > 0.999, "Two liquids at the temperature of the inlet");
  end Hexane;

  model MSPR
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.PengRobinson;
  end MSPR;

  model MSPR78
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.PengRobinson1978;
  end MSPR78;

  model MSSRK
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end MSSRK;

  model HexanePR
    extends Hexane(redeclare model MS = MSPR, redeclare model Liquids = TL.PengRobinson);
  end HexanePR;

  model HexanePR78
    extends Hexane(redeclare model MS = MSPR78, redeclare model Liquids = TL.PengRobinson1978);
  end HexanePR78;

  model HexaneSRK
    extends Hexane(redeclare model MS = MSSRK, redeclare model Liquids = TL.SoaveRedlichKwong);
  end HexaneSRK;

  model Boils "Expected to stop: 1-butanol and water boil at 370 K and 1 atm"
    extends One(Spec = DecanterSpec.OutletTemperature, T = 370);
  end Boils;

  model NoTemperature "Expected to stop: Tout_spec is not given"
    extends One(Spec = DecanterSpec.OutletTemperature);
  end NoTemperature;

  model NoPackage "Expected to stop: no thermodynamic package chosen"
    extends Butanol;
    Decanter B1(Nc = Nc, C = C);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, S2.In);
    connect(B1.Out2, S3.In);
  end NoPackage;
end DecanterChecks;
