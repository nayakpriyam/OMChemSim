within OMChemSim.UnitOperations;

model Decanter "Model of a decanter to separate two liquids that do not mix completely"
  extends OMChemSim.Files.Icons.Decanter;
  parameter Integer Nc(start = 2) "Number of components";
  parameter OMChemSim.Files.ChemsepDatabase.GeneralProperties C[Nc] "Component instances array";
  //========================================================================================
  replaceable model Liquids = OMChemSim.Files.Models.TwoLiquids.NotChosen constrainedby OMChemSim.Files.Models.TwoLiquids.Liquids "Thermodynamic package: the one of the streams" annotation(
    choicesAllMatching = true,
    Dialog(tab = "Decanter Specifications", group = "Thermodynamic Package"));
  parameter Real Pdel(unit = "Pa") = 0 "Pressure drop" annotation(
    Dialog(tab = "Decanter Specifications", group = "Calculation Parameters"));
  parameter OMChemSim.Types.DecanterSpec Spec = OMChemSim.Types.DecanterSpec.InletTemperature "Which value is given; the others are calculated" annotation(
    Evaluate = true,
    Dialog(tab = "Decanter Specifications", group = "Temperature"));
  parameter Real Tout_spec(unit = "K") = 0 "Temperature of both outlets" annotation(
    Dialog(tab = "Decanter Specifications", group = "Temperature", enable = Spec == OMChemSim.Types.DecanterSpec.OutletTemperature));
  parameter Real Q_spec(unit = "W") = 0 "Heat added; 0: adiabatic" annotation(
    Dialog(tab = "Decanter Specifications", group = "Temperature", enable = Spec == OMChemSim.Types.DecanterSpec.HeatDuty));
  //========================================================================================
  Real Fin(unit = "mol/s", min = 0, start = Fg) "Inlet stream molar flow rate";
  Real Pin(unit = "Pa", min = 0, start = Pg) "Inlet stream pressure";
  Real Tin(unit = "K", min = 0, start = Tg) "Inlet stream temperature";
  Real Hin(unit = "kJ/kmol", start = Htotg) "Inlet stream molar enthalpy";
  Real xin_c[Nc](each unit = "1", each min = 0, each max = 1, start = xguess) "Inlet stream component mole fraction";
  Real Pout(unit = "Pa", min = 0, start = Pg) "Pressure of both outlets";
  Real Tout(unit = "K", min = 0, start = Tg) "Temperature of both outlets";
  Real Fout_s[2](each unit = "mol/s", each min = 0, each start = Fg / 2) "Outlet stream molar flow: 1 light liquid, 2 heavy liquid";
  Real xout_sc[2, Nc](each unit = "1", each min = 0, each max = 1) "Component mole fraction: 1 light liquid, 2 heavy liquid";
  Real Hout_s[2](each unit = "kJ/kmol", each start = Hliqg) "Outlet stream molar enthalpy: 1 light liquid, 2 heavy liquid";
  Real rho_s[2](each unit = "kg/m3") "Density: 1 light liquid, 2 heavy liquid";
  Real Q(unit = "W") "Heat added (negative: heat removed)";
  Boolean two "true: two liquids. false: one liquid, which leaves through Out1";
  //========================================================================================
  OMChemSim.Files.Interfaces.matConn In(Nc = Nc) annotation(
    Placement(visible = true, transformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-100, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  OMChemSim.Files.Interfaces.matConn Out1(Nc = Nc) "Light liquid" annotation(
    Placement(visible = true, transformation(origin = {100, 40}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  OMChemSim.Files.Interfaces.matConn Out2(Nc = Nc) "Heavy liquid" annotation(
    Placement(visible = true, transformation(origin = {100, -40}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {100, -30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  OMChemSim.Files.Interfaces.enConn En annotation(
    Placement(visible = true, transformation(origin = {0, -100}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {0, -50}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  extends GuessModels.InitialGuess;
  Liquids liquids(Nc = Nc, C = C, T(start = Tg)) "The two liquids in equilibrium";
  Liquids inlet(Nc = Nc, C = C, T(start = Tg)) "The liquids at the temperature and pressure of the inlet, for the energy balance";
equation
//connector equations
  In.P = Pin;
  In.T = Tin;
  In.F = Fin;
  In.H = Hin;
  In.x_pc[1, :] = xin_c[:];
  Out1.P = Pout;
  Out1.T = Tout;
  Out1.F = Fout_s[1];
  Out1.H = Hout_s[1];
  Out1.x_pc[1, :] = xout_sc[1, :];
  Out2.P = Pout;
  Out2.T = Tout;
  Out2.F = Fout_s[2];
  Out2.H = Hout_s[2];
  Out2.x_pc[1, :] = xout_sc[2, :];
  En.Q = Q;
//=============================================================================================
  Pin - Pdel = Pout;
//Temperature. An invalid entry is replaced by the inlet value: otherwise the property package stops first, with an unclear message
//(Spec = Equation: by an equation outside this model, or through the energy stream)
  if Spec == OMChemSim.Types.DecanterSpec.InletTemperature then
    Tout = Tin;
  elseif Spec == OMChemSim.Types.DecanterSpec.OutletTemperature then
    assert(Tout_spec > 0, "Decanter: enter the outlet temperature Tout_spec (K).");
    Tout = if Tout_spec > 0 then Tout_spec else Tin;
  elseif Spec == OMChemSim.Types.DecanterSpec.HeatDuty then
    Q = Q_spec;
  end if;
//Two liquids in equilibrium. With one liquid all of it leaves through Out1; Out2 has no flow and gets the composition of the inlet
  liquids.T = Tout;
  liquids.P = Pout;
  liquids.z_c = xin_c;
  two = liquids.beta > 0;
  xout_sc[1, :] = liquids.xlight_c;
  xout_sc[2, :] = liquids.xheavy_c;
  rho_s = {liquids.rholight, liquids.rhoheavy};
//material balance (the component balances are fulfilled by the compositions of the two liquids)
  Fout_s[2] = liquids.beta * Fin;
  Fout_s[1] = (1 - liquids.beta) * Fin;
//Energy balance. The inlet stream has the enthalpy of one mixed liquid. With an equation of state this differs from the enthalpy of
//the two liquids that are really there; the difference Hsplit is added, so that Q = 0 without a change of temperature and pressure
  inlet.T = Tin;
  inlet.P = Pin;
  inlet.z_c = xin_c;
  Q = sum(Hout_s .* Fout_s) - Fin * (Hin + inlet.Hsplit);
//=============================================================================================
  assert(two, "Decanter: the liquid does not split into two liquids at " + String(Tout) + " K. All of it leaves through Out1, and Out2 has no flow.", AssertionLevel.warning);
  assert(In.xvap <= 1e-6 or abs(Tout - Tin) > 1e-3 or abs(Pdel) > 0, "Decanter: the inlet stream contains vapour (vapour fraction " + String(In.xvap) + "), but the two liquids do not boil at these conditions. A material stream knows only one liquid, which can boil too early. The heat Q of the decanter contains this error.", AssertionLevel.warning);
  assert(Out1.xvap <= 1e-6 and Out2.xvap <= 1e-6, "Decanter: the liquid would boil at " + String(Tout) + " K and " + String(Pout) + " Pa. The decanter has no outlet for vapour: lower the temperature or raise the pressure.");
  annotation(
    Documentation(info = "<html><head></head><body><p>The <b>Decanter</b> separates two liquids that do not mix completely, such as water and an organic solvent. Both leave in equilibrium with each other. The light liquid leaves through <b>Out1</b> (upper port) and the heavy liquid through <b>Out2</b> (lower port).</p>
<p>The decanter model has the following connection ports:</p>
<ol>
<li>Three Material Streams: the feed <b>In</b>, the light liquid <b>Out1</b> and the heavy liquid <b>Out2</b></li>
<li>One Energy Stream: the heat added <b>En</b></li>
</ol>
<p>Enter in the tab <b>Decanter Specifications</b>:</p>
<table border=\"1\" cellspacing=\"0\" cellpadding=\"2\">
<tr><th>Parameter</th><th>Meaning</th></tr>
<tr><td>Liquids</td><td>Thermodynamic package, from the list. <b>It must be the package of the streams</b>; without a choice the simulation stops with a message. The list contains NRTL, UNIQUAC, UNIFAC, Peng-Robinson (1976 and 1978) and Soave-Redlich-Kwong, see <a href=\"modelica://OMChemSim.Files.Models.TwoLiquids\">TwoLiquids</a></td></tr>
<tr><td>Pdel</td><td>Pressure drop, Pa (default 0)</td></tr>
<tr><td>Spec</td><td>Which value fixes the temperature, see below</td></tr>
</table>
<table border=\"1\" cellspacing=\"0\" cellpadding=\"2\">
<tr><th>Spec</th><th>Value to enter</th></tr>
<tr><td>InletTemperature (default)</td><td>None: the liquids leave at the temperature of the inlet</td></tr>
<tr><td>OutletTemperature</td><td>Temperature of both outlets (<b>Tout_spec</b>), K</td></tr>
<tr><td>HeatDuty</td><td>Heat added (<b>Q_spec</b>), W; 0 for an adiabatic decanter</td></tr>
<tr><td>Equation</td><td>None: <b>Tout</b> or <b>Q</b> is given in the equation section, or the heat through the energy stream</td></tr>
</table>
<p><b>Your own interaction parameters</b> must be given to the streams and to the decanter:</p>
<pre>OMChemSim.UnitOperations.Decanter B1(Nc = Nc, C = C,
  redeclare model Liquids = OMChemSim.Files.Models.TwoLiquids.NRTL(
    A_cc = {{0, 345.11}, {2142.56, 0}}, alpha_cc = {{0, 0.4}, {0.4, 0}}));</pre>
<p><b>Results:</b> the flows <b>Fout_s</b>, compositions <b>xout_sc</b> and densities <b>rho_s</b> of the light (1) and the heavy liquid (2), the heat <b>Q</b>, and <b>two</b>: true if there are two liquids.</p>
<p><b>Please note</b></p>
<ul>
<li>If the liquid does not split, all of it leaves through Out1, and a warning says so.</li>
<li>If the liquid would boil, the simulation stops with a message: the decanter has no outlet for vapour.</li>
<li>The parameters of the library are fitted to vapour-liquid data. Solubilities calculated with them can be far from the measured ones. Use parameters fitted to liquid-liquid data if you have them, as in the examples. The <a href=\"modelica://OMChemSim.LiquidLiquidDiagrams\">diagrams</a> show what they give.</li>
<li>A material stream always has one liquid. With an equation of state, the enthalpy of this mixed liquid differs from that of the two liquids that are really there. The decanter corrects it, so Q is the heat needed for the change of temperature and pressure only. Q is then not equal to the difference of the enthalpies shown by the streams.</li>
<li>For the same reason the inlet stream can show vapour although the two liquids do not boil. A warning says so; the other results are right, but not Q.</li>
<li>The densities are calculated from the volumes of the pure liquid components. They decide only which liquid leaves at the top.</li>
</ul>
<p>The calculation of the two liquids is explained in <a href=\"modelica://OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid\">LiquidLiquid</a>. Examples: <a href=\"modelica://OMChemSim.Examples.Decanter\">Decanter Examples</a>.</p></body></html>"));
end Decanter;
