package PureChecks "Checks for a pure compound that boils: its temperature and pressure do not tell how much of it is vapour"
  import data = OMChemSim.Files.ChemsepDatabase;
  import Spec = OMChemSim.Types;

  model MSRL "Material stream with Raoult's law"
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.RaoultsLaw;
  end MSRL;

  model FlashRL "Flash with Raoult's law"
    extends OMChemSim.UnitOperations.Flash;
    extends OMChemSim.Files.ThermodynamicPackages.RaoultsLaw;
  end FlashRL;

  model MSSRK "Material stream with Soave-Redlich-Kwong"
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end MSSRK;

  model StateSRK "State with Soave-Redlich-Kwong"
    extends OMChemSim.Files.Models.MixtureState;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end StateSRK;

  model FlashSRK "Flash with Soave-Redlich-Kwong"
    extends OMChemSim.UnitOperations.Flash;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end FlashSRK;

  model ExpanderSRK "Expander with Soave-Redlich-Kwong"
    extends OMChemSim.UnitOperations.AdiabaticExpander;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end ExpanderSRK;

  model CompressorSRK "Compressor with Soave-Redlich-Kwong"
    extends OMChemSim.UnitOperations.AdiabaticCompressor;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end CompressorSRK;

  model FlashSteam "Hot water at 440 K and 10 bar let down to 1 atm: part of it boils, and the flash separates steam and water. Vapour fraction from the enthalpies of saturated water and steam"
    extends Modelica.Icons.Example;
    parameter data.Water wat;
    parameter Integer Nc = 1;
    parameter data.GeneralProperties C[Nc] = {wat};
    MSRL S1(Nc = Nc, C = C, IsFeed = true, T_feed = 440, P_feed = 10e5, F_feed = 10, z_feed = {1});
    MSRL S2(Nc = Nc, C = C), V(Nc = Nc, C = C), L(Nc = Nc, C = C);
    MSRL L0(Nc = Nc, C = C, IsFeed = true, FlashSpec = Spec.FlashSpec.PVF, xvap_feed = 0, P_feed = 101325, F_feed = 1, z_feed = {1}) "Saturated water", V0(Nc = Nc, C = C, IsFeed = true, FlashSpec = Spec.FlashSpec.PVF, xvap_feed = 1, P_feed = 101325, F_feed = 1, z_feed = {1}) "Saturated steam";
    OMChemSim.UnitOperations.Valve B1(Nc = Nc, C = C, Spec = Spec.ValveSpec.OutletPressure, Pout_spec = 101325);
    FlashRL B2(Nc = Nc, C = C);
    Real x(unit = "1") = (S1.H_p[1] - L0.H_p[1]) / (V0.H_p[1] - L0.H_p[1]) "Lever rule";
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out, S2.In);
    connect(S2.Out, B2.In);
    connect(B2.Out1, V.In);
    connect(B2.Out2, L.In);
    assert(abs(S2.xvap - x) < 1e-6 and abs(S2.T - L0.T) < 1e-3, "Vapour fraction " + String(S2.xvap) + " at " + String(S2.T) + " K, by hand " + String(x) + " at " + String(L0.T) + " K");
    assert(abs(V.F_p[1] - 10 * x) < 1e-5 and abs(L.F_p[1] - 10 * (1 - x)) < 1e-5, "Steam " + String(V.F_p[1]) + " mol/s, water " + String(L.F_p[1]) + " mol/s");
    assert(V.xvap > 1 - 1e-6 and L.xvap < 1e-6 and abs(B2.Q) < 1e-3, "The outlets must be saturated steam and saturated water, without heat");
  end FlashSteam;

  model OnePhaseFlash "Flash of a pure compound that is all liquid or all vapour: the outlet of the absent phase has no flow"
    extends Modelica.Icons.Example;
    parameter data.Water wat;
    parameter Integer Nc = 1;
    parameter data.GeneralProperties C[Nc] = {wat};
    MSRL S1(Nc = Nc, C = C, IsFeed = true, T_feed = 350, P_feed = 2e5, F_feed = 10, z_feed = {1}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 420, P_feed = 2e5, F_feed = 10, z_feed = {1});
    MSRL V1(Nc = Nc, C = C), L1(Nc = Nc, C = C), V2(Nc = Nc, C = C), L2(Nc = Nc, C = C);
    FlashRL B1(Nc = Nc, C = C), B2(Nc = Nc, C = C);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out1, V1.In);
    connect(B1.Out2, L1.In);
    connect(S2.Out, B2.In);
    connect(B2.Out1, V2.In);
    connect(B2.Out2, L2.In);
    assert(abs(V1.F_p[1]) < 1e-9 and abs(L1.F_p[1] - 10) < 1e-9 and abs(L1.T - 350) < 1e-4, "Liquid feed: " + String(L1.F_p[1]) + " mol/s of liquid at " + String(L1.T) + " K");
    assert(abs(L2.F_p[1]) < 1e-9 and abs(V2.F_p[1] - 10) < 1e-9 and abs(V2.T - 420) < 1e-4, "Vapour feed: " + String(V2.F_p[1]) + " mol/s of vapour at " + String(V2.T) + " K");
  end OnePhaseFlash;

  model WetExpansion "Methane expanded from 60.8 bar to 1 atm: the ideal end point is partly liquid, the outlet is a gas at first and partly liquid in the second expander. Ideal end point from the entropies of saturated liquid and vapour"
    extends Modelica.Icons.Example;
    parameter data.Methane met;
    parameter Integer Nc = 1;
    parameter data.GeneralProperties C[Nc] = {met};
    MSSRK S1(Nc = Nc, C = C, IsFeed = true, T_feed = 292, P_feed = 6079500, F_feed = 2, z_feed = {1}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 220, P_feed = 6079500, F_feed = 2, z_feed = {1});
    MSSRK S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    MSSRK L0(Nc = Nc, C = C, IsFeed = true, FlashSpec = Spec.FlashSpec.PVF, xvap_feed = 0, P_feed = 101325, F_feed = 1, z_feed = {1}), V0(Nc = Nc, C = C, IsFeed = true, FlashSpec = Spec.FlashSpec.PVF, xvap_feed = 1, P_feed = 101325, F_feed = 1, z_feed = {1});
    ExpanderSRK B1(Nc = Nc, C = C, Eff = 0.75, Spec = Spec.PressureChangerSpec.OutletPressure, Pout_spec = 101325), B2(Nc = Nc, C = C, Eff = 0.75, Spec = Spec.PressureChangerSpec.OutletPressure, Pout_spec = 101325);
    Real x[2] = {(S1.S_p[1] - L0.S_p[1]) / (V0.S_p[1] - L0.S_p[1]), (S2.S_p[1] - L0.S_p[1]) / (V0.S_p[1] - L0.S_p[1])} "Vapour fraction of the ideal end points";
    Real H[2] = {S1.H_p[1] + 0.75 * (L0.H_p[1] + x[1] * (V0.H_p[1] - L0.H_p[1]) - S1.H_p[1]), S2.H_p[1] + 0.75 * (L0.H_p[1] + x[2] * (V0.H_p[1] - L0.H_p[1]) - S2.H_p[1])} "Outlet enthalpies";
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out, S3.In);
    connect(S2.Out, B2.In);
    connect(B2.Out, S4.In);
    assert(abs(B1.xvap - x[1]) < 1e-5 and abs(B2.xvap - x[2]) < 1e-5 and x[1] < 1, "Ideal end points: vapour fractions " + String(B1.xvap) + " and " + String(B2.xvap) + ", by hand " + String(x[1]) + " and " + String(x[2]));
    assert(abs(S3.H_p[1] - H[1]) < 0.1 and abs(S4.H_p[1] - H[2]) < 0.1, "Outlet enthalpies " + String(S3.H_p[1]) + " and " + String(S4.H_p[1]) + ", by hand " + String(H[1]) + " and " + String(H[2]));
    assert(S3.xvap > 1 - 1e-9 and S3.T > V0.T + 1 and abs(S4.xvap - (H[2] - L0.H_p[1]) / (V0.H_p[1] - L0.H_p[1])) < 1e-5 and S4.xvap < 1, "The first outlet should be a gas, the second partly liquid: " + String(S3.xvap) + ", " + String(S4.xvap));
  end WetExpansion;

  model Refrigeration "Propane refrigeration: compressor, condenser to saturated liquid, valve and flash"
    extends Modelica.Icons.Example;
    parameter data.Propane c3;
    parameter Integer Nc = 1;
    parameter data.GeneralProperties C[Nc] = {c3};
    MSSRK S1(Nc = Nc, C = C, IsFeed = true, T_feed = 255, P_feed = 2e5, F_feed = 10, z_feed = {1}), S2(Nc = Nc, C = C, Pg = 12e5), S3(Nc = Nc, C = C, Pg = 12e5), S4(Nc = Nc, C = C, Pg = 2e5), V(Nc = Nc, C = C, Pg = 2e5), L(Nc = Nc, C = C, Pg = 2e5);
    CompressorSRK B1(Nc = Nc, C = C, Eff = 0.75, Spec = Spec.PressureChangerSpec.OutletPressure, Pout_spec = 12e5, Pg = 12e5);
    OMChemSim.UnitOperations.Cooler B2(Nc = Nc, C = C, Pdel = 0, Eff = 1, Spec = Spec.ThermalSpec.VapourFraction, xvapout_spec = 0, redeclare model State = StateSRK, Pg = 12e5);
    OMChemSim.UnitOperations.Valve B3(Nc = Nc, C = C, Spec = Spec.ValveSpec.OutletPressure, Pout_spec = 2e5);
    FlashSRK B4(Nc = Nc, C = C, Pg = 2e5);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out, S2.In);
    connect(S2.Out, B2.In);
    connect(B2.Out, S3.In);
    connect(S3.Out, B3.In);
    connect(B3.Out, S4.In);
    connect(S4.Out, B4.In);
    connect(B4.Out1, V.In);
    connect(B4.Out2, L.In);
    assert(abs(V.F_p[1] * V.H_p[1] + L.F_p[1] * L.H_p[1] - 10 * S3.H_p[1]) < 1e-3, "Heat balance over valve and flash not closed");
    assert(abs(V.T - L.T) < 1e-4 and abs(V.T - S4.T) < 1e-4 and V.xvap > 1 - 1e-6 and L.xvap < 1e-6 and S4.xvap > 0.1 and S4.xvap < 0.9, "Saturated vapour and liquid at the same temperature expected: " + String(V.T) + " and " + String(L.T) + " K");
  end Refrigeration;

  model PartlyBoiled "Water heated to 40 % steam, and steam cooled to 70 % steam, by the vapour fraction given in the dialog: only 0 and 1 worked before. The same states as feeds"
    extends Modelica.Icons.Example;
    parameter data.Water wat;
    parameter Integer Nc = 1;
    parameter data.GeneralProperties C[Nc] = {wat};
    MSRL S1(Nc = Nc, C = C, IsFeed = true, T_feed = 320, P_feed = 2e5, F_feed = 10, z_feed = {1}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 450, P_feed = 2e5, F_feed = 10, z_feed = {1});
    MSRL S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    MSRL F3(Nc = Nc, C = C, IsFeed = true, FlashSpec = Spec.FlashSpec.PVF, xvap_feed = 0.4, P_feed = 2e5, F_feed = 1, z_feed = {1}), F4(Nc = Nc, C = C, IsFeed = true, FlashSpec = Spec.FlashSpec.PVF, xvap_feed = 0.7, P_feed = 2e5, F_feed = 1, z_feed = {1});
    OMChemSim.UnitOperations.Heater B1(Nc = Nc, C = C, Pdel = 0, Eff = 1, Spec = Spec.ThermalSpec.VapourFraction, xvapout_spec = 0.4);
    OMChemSim.UnitOperations.Cooler B2(Nc = Nc, C = C, Pdel = 0, Eff = 1, Spec = Spec.ThermalSpec.VapourFraction, xvapout_spec = 0.7);
  equation
    connect(S1.Out, B1.In);
    connect(B1.Out, S3.In);
    connect(S2.Out, B2.In);
    connect(B2.Out, S4.In);
    assert(abs(S3.H_p[1] - F3.H_p[1]) < 0.01 and abs(S4.H_p[1] - F4.H_p[1]) < 0.01 and abs(S3.T - F3.T) < 1e-3, "Enthalpies " + String(S3.H_p[1]) + " and " + String(S4.H_p[1]) + ", as feeds " + String(F3.H_p[1]) + " and " + String(F4.H_p[1]));
    assert(abs(B1.Q - 10 * (F3.H_p[1] - S1.H_p[1])) < 1, "Heat duty " + String(B1.Q) + " W");
  end PartlyBoiled;

  model SteamCondenser "Steam partly condensed by water, with U and A given: it stays at its boiling temperature, and the heat follows from U, A and the end temperatures"
    extends Modelica.Icons.Example;
    parameter data.Water wat;
    parameter Integer Nc = 1;
    parameter data.GeneralProperties C[Nc] = {wat};
    MSRL S1(Nc = Nc, C = C, IsFeed = true, T_feed = 420, P_feed = 3e5, F_feed = 10, z_feed = {1}), S2(Nc = Nc, C = C, IsFeed = true, T_feed = 300, P_feed = 2e5, F_feed = 60, z_feed = {1});
    MSRL S3(Nc = Nc, C = C), S4(Nc = Nc, C = C);
    MSRL F3(Nc = Nc, C = C, IsFeed = true, FlashSpec = Spec.FlashSpec.PVF, xvap_feed = 0.5, P_feed = 3e5, F_feed = 1, z_feed = {1}) "Boiling water at 3 bar";
    OMChemSim.UnitOperations.HeatExchanger B1(Nc = Nc, C = C);
    Real Qh = 10 * (S1.H_p[1] - S3.H_p[1]), Qc = 60 * (S4.H_p[1] - S2.H_p[1]), LMTD = ((S1.T - S4.T) - (S3.T - S2.T)) / log((S1.T - S4.T) / (S3.T - S2.T));
  equation
    connect(S1.Out, B1.In_Hot);
    connect(B1.Out_Hot, S3.In);
    connect(S2.Out, B1.In_Cold);
    connect(B1.Out_Cold, S4.In);
    B1.U = 800;
    B1.A = 3;
    assert(abs(S3.T - F3.T) < 1e-3 and S3.xvap > 0.1 and S3.xvap < 0.9, "The steam should condense partly at " + String(F3.T) + " K: " + String(S3.T) + " K, vapour fraction " + String(S3.xvap));
    assert(abs(Qh / Qc - 1) < 1e-6 and abs(Qh / (800 * 3 * LMTD) - 1) < 1e-6 and B1.Eff > 0 and B1.Eff < 100, "Heat balance not closed");
  end SteamCondenser;
end PureChecks;
