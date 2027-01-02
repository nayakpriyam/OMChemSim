within OMChemSim.Files.Models;

package TwoLiquids "Thermodynamic packages for two liquid phases, to choose in the decanter"
  extends Modelica.Icons.VariantsPackage;
  import OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid;

  partial model Liquids "Common part: one liquid at T and P, and the light and heavy liquid that it splits into"
    parameter Integer Nc(start = 2) "Number of components";
    parameter OMChemSim.Files.ChemsepDatabase.GeneralProperties C[Nc] "Component instances array";
    Real T(unit = "K") "Temperature";
    Real P(unit = "Pa") "Pressure";
    Real z_c[Nc](each unit = "1") "Mole fractions of the whole liquid";
    Real rho_c[Nc](each unit = "mol/m3") "Molar densities of the liquid components";
    Real beta(unit = "1") "Moles of the heavy liquid per mole of the whole liquid; 0 with one liquid";
    Real xlight_c[Nc](each unit = "1") "Mole fractions of the light liquid";
    Real xheavy_c[Nc](each unit = "1") "Mole fractions of the heavy liquid";
    Real rholight(unit = "kg/m3") "Density of the light liquid";
    Real rhoheavy(unit = "kg/m3") "Density of the heavy liquid";
    Real Hsplit(unit = "kJ/kmol") "Enthalpy of the two liquids minus that of the same mixture as one liquid, per mole of the whole liquid";
  equation
    for i in 1:Nc loop
      rho_c[i] = OMChemSim.Files.ThermodynamicFunctions.LiquidDensity(C[i].LiqDen, C[i].Tc, T);
    end for;
    rholight = LiquidLiquid.density(Nc, xlight_c, C.MW, rho_c);
    rhoheavy = LiquidLiquid.density(Nc, xheavy_c, C.MW, rho_c);
  end Liquids;

  model NotChosen "No package chosen yet: stops with a message"
    extends Liquids;
  equation
    assert(T < 0, "Decanter: choose the thermodynamic package of the streams in Liquids (tab Decanter Specifications).");
    beta = 0.5;
    Hsplit = 0;
    xlight_c = z_c;
    xheavy_c = z_c;
  end NotChosen;

  model NRTL "NRTL"
    extends Liquids;
    parameter Real BIPS[Nc, Nc, 2] = OMChemSim.Files.ThermodynamicFunctions.BIPNRTL(Nc, C.CAS) "Interaction parameters: A_ij (cal/mol) and alpha_ij";
    parameter Real A_cc[Nc, Nc] = BIPS[:, :, 1];
    parameter Real alpha_cc[Nc, Nc] = BIPS[:, :, 2];
  equation
    (beta, xlight_c, xheavy_c) = LiquidLiquid.splitByDensity(LiquidLiquid.Method.NRTL, Nc, A_cc, alpha_cc, zeros(Nc), zeros(Nc), z_c, T, P, C.MW, rho_c);
    Hsplit = 0;
  end NRTL;

  model UNIQUAC "UNIQUAC"
    extends Liquids;
    parameter Real a[Nc, Nc] = OMChemSim.Files.ThermodynamicFunctions.BIPUNIQUAC(Nc, C.CAS) "Interaction parameters a_ij (cal/mol)";
    parameter Real R_c[Nc] = C.UniquacR "Volume parameters";
    parameter Real Q_c[Nc] = C.UniquacQ "Surface area parameters";
  equation
    (beta, xlight_c, xheavy_c) = LiquidLiquid.splitByDensity(LiquidLiquid.Method.UNIQUAC, Nc, a, zeros(Nc, Nc), R_c, Q_c, z_c, T, P, C.MW, rho_c);
    Hsplit = 0;
  end UNIQUAC;

  model UNIFAC "UNIFAC, with the group parameters of the streams"
    extends Liquids;
    parameter Integer Ng "Number of different groups in the mixture";
    parameter Real nu_cg[Nc, Ng] "Number of groups of each kind in each component";
    parameter Real R_g[Ng] "Volume parameters of the groups";
    parameter Real Q_g[Ng] "Surface area parameters of the groups";
    parameter Real a_gg[Ng, Ng](each unit = "K") "Interaction parameters a_mn between the groups";
  equation
    (beta, xlight_c, xheavy_c) = LiquidLiquid.splitByDensity(LiquidLiquid.Method.UNIFAC, Nc, zeros(Nc, Nc), zeros(Nc, Nc), zeros(Nc), zeros(Nc), z_c, T, P, C.MW, rho_c, cat(1, nu_cg, {R_g}, {Q_g}, a_gg));
    Hsplit = 0;
  end UNIFAC;

  model PengRobinson "Peng-Robinson"
    extends Liquids;
    parameter Real kij_c[Nc, Nc] = OMChemSim.Files.ThermodynamicFunctions.BIPPR(Nc, C.CAS) "Binary interaction parameters";
    parameter Real Tc_c[Nc](each unit = "K") = C.Tc;
    parameter Real Pc_c[Nc](each unit = "Pa") = C.Pc;
    parameter Real w_c[Nc] = C.AF "Acentric factors";
  equation
    (beta, xlight_c, xheavy_c) = LiquidLiquid.splitByDensity(LiquidLiquid.Method.PR, Nc, kij_c, zeros(Nc, Nc), Tc_c, Pc_c, z_c, T, P, C.MW, rho_c, zeros(0, 0), w_c);
    Hsplit = LiquidLiquid.heatOfSplit(LiquidLiquid.Method.PR, Nc, kij_c, Tc_c, Pc_c, w_c, z_c, beta, xlight_c, xheavy_c, T, P);
  end PengRobinson;

  model PengRobinson1978 "Peng-Robinson 1978"
    extends Liquids;
    parameter Real kij_c[Nc, Nc] = OMChemSim.Files.ThermodynamicFunctions.BIPPR(Nc, C.CAS) "Binary interaction parameters";
    parameter Real Tc_c[Nc](each unit = "K") = C.Tc;
    parameter Real Pc_c[Nc](each unit = "Pa") = C.Pc;
    parameter Real w_c[Nc] = C.AF "Acentric factors";
  equation
    (beta, xlight_c, xheavy_c) = LiquidLiquid.splitByDensity(LiquidLiquid.Method.PR78, Nc, kij_c, zeros(Nc, Nc), Tc_c, Pc_c, z_c, T, P, C.MW, rho_c, zeros(0, 0), w_c);
    Hsplit = LiquidLiquid.heatOfSplit(LiquidLiquid.Method.PR78, Nc, kij_c, Tc_c, Pc_c, w_c, z_c, beta, xlight_c, xheavy_c, T, P);
  end PengRobinson1978;

  model SoaveRedlichKwong "Soave-Redlich-Kwong"
    extends Liquids;
    parameter Real kij_c[Nc, Nc] = OMChemSim.Files.ThermodynamicFunctions.BIPSRK(Nc, C.CAS) "Binary interaction parameters";
    parameter Real Tc_c[Nc](each unit = "K") = C.Tc;
    parameter Real Pc_c[Nc](each unit = "Pa") = C.Pc;
    parameter Real w_c[Nc] = C.AF "Acentric factors";
  equation
    (beta, xlight_c, xheavy_c) = LiquidLiquid.splitByDensity(LiquidLiquid.Method.SRK, Nc, kij_c, zeros(Nc, Nc), Tc_c, Pc_c, z_c, T, P, C.MW, rho_c, zeros(0, 0), w_c);
    Hsplit = LiquidLiquid.heatOfSplit(LiquidLiquid.Method.SRK, Nc, kij_c, Tc_c, Pc_c, w_c, z_c, beta, xlight_c, xheavy_c, T, P);
  end SoaveRedlichKwong;

  annotation(
    Documentation(info = "<html><head></head><body><p>Each model calculates the two liquids in equilibrium at T and P with one thermodynamic package, and sorts them by density. Choose the package of the streams in the parameter <b>Liquids</b> of the <a href=\"modelica://OMChemSim.UnitOperations.Decanter\">Decanter</a>.</p>
<p>The parameters have the same names and default values as in the packages of the streams (<a href=\"modelica://OMChemSim.Files.ThermodynamicPackages\">ThermodynamicPackages</a>). If you give your own values to the streams, give them here too:</p>
<pre>redeclare model Liquids = OMChemSim.Files.Models.TwoLiquids.NRTL(
  A_cc = {{0, 345.11}, {2142.56, 0}}, alpha_cc = {{0, 0.4}, {0.4, 0}})</pre>
<p>Raoult's law and the Wilson equation are not in the list, because they cannot describe two liquids. The calculation and its limits are explained in <a href=\"modelica://OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid\">LiquidLiquid</a>.</p></body></html>"));
end TwoLiquids;
