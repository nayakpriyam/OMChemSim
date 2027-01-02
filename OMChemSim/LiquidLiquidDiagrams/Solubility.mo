within OMChemSim.LiquidLiquidDiagrams;

model Solubility "Mutual solubility of two components against the temperature"
  import OMChemSim.Files.ThermodynamicFunctions.Psat;
  final parameter Integer Nc = 2 "Number of components";
  parameter OMChemSim.Files.ChemsepDatabase.GeneralProperties C[Nc] "Component instances array";
  replaceable model Liquids = OMChemSim.Files.Models.TwoLiquids.NotChosen constrainedby OMChemSim.Files.Models.TwoLiquids.Liquids "Thermodynamic package" annotation(
    choicesAllMatching = true,
    Dialog(tab = "Diagram Specifications", group = "Thermodynamic Package"));
  parameter Real Tmin(unit = "K") = 273.15 "Lowest temperature" annotation(
    Dialog(tab = "Diagram Specifications", group = "Conditions"));
  parameter Real Tmax(unit = "K") = 373.15 "Highest temperature" annotation(
    Dialog(tab = "Diagram Specifications", group = "Conditions"));
  parameter Real P(unit = "Pa") = 101325 "Pressure" annotation(
    Dialog(tab = "Diagram Specifications", group = "Conditions"));
  parameter Integer N(min = 5) = 41 "Number of temperatures" annotation(
    Dialog(tab = "Diagram Specifications", group = "Conditions"));
  //========================================================================================
  Real T[N](each unit = "K") "Temperature";
  Real x1poor[N](each unit = "1") "Mole fraction of component 1 in the liquid that is poor in it";
  Real x1rich[N](each unit = "1") "Mole fraction of component 1 in the liquid that is rich in it";
  Real w1poor[N](each unit = "1") "Mass fraction of component 1 in the liquid that is poor in it";
  Real w1rich[N](each unit = "1") "Mass fraction of component 1 in the liquid that is rich in it";
  Boolean found "true: the components form two liquids between Tmin and Tmax";
  Boolean critical[2] "The curve begins (1) or ends (2) at a critical temperature, where the two liquids become one";
  Real Tboil(unit = "K") "Temperature above which the two liquids boil at P; 0: not between Tmin and Tmax";
  Real ysum[N](each unit = "1") "Sum of the mole fractions of the vapour over the liquids; above 1 they boil at P";
  Liquids liquids(Nc = Nc, C = C, T = Tmin, P = P, z_c = {0.5, 0.5}) "Its parameters are used";
equation
  (found, T, x1poor, x1rich, critical) = Functions.solubility(liquids.method, liquids.ll_a, liquids.ll_b, liquids.ll_r, liquids.ll_q, liquids.ll_w, liquids.ll_groups, Tmin, Tmax, P, N);
  w1poor = {x1poor[i] * C[1].MW / (x1poor[i] * C[1].MW + (1 - x1poor[i]) * C[2].MW) for i in 1:N};
  w1rich = {x1rich[i] * C[1].MW / (x1rich[i] * C[1].MW + (1 - x1rich[i]) * C[2].MW) for i in 1:N};
  ysum = {Functions.vapourSum(liquids.method, Nc, liquids.ll_a, liquids.ll_b, liquids.ll_r, liquids.ll_q, liquids.ll_w, liquids.ll_groups, {Psat(C[j].VP, T[i]) for j in 1:Nc}, {x1poor[i], 1 - x1poor[i]}, T[i], P) for i in 1:N};
  Tboil = Functions.boilingTemperature(N, T, ysum);
  assert(Tmax > Tmin and Tmin > 0, "Solubility: Tmin must be greater than 0 and smaller than Tmax.");
  assert(found, "Solubility: the two components mix completely between " + String(Tmin) + " K and " + String(Tmax) + " K with this package and its parameters, so there is no curve.");
  assert(Tboil <= 0, "Solubility: above " + String(Tboil) + " K the two liquids boil at " + String(P) + " Pa. This part of the curve needs a higher pressure.", AssertionLevel.warning);
  annotation(
    Icon(graphics = {Rectangle(lineColor = {0, 70, 70}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-100, 100}, {100, -100}}), Line(points = {{-80, 80}, {-80, -80}, {80, -80}}, color = {0, 70, 70}), Line(points = {{-70, -80}, {-64, -20}, {-44, 30}, {-10, 50}, {24, 30}, {44, -20}, {50, -80}}, color = {0, 70, 70}, thickness = 0.5, smooth = Smooth.Bezier), Text(extent = {{-200, -110}, {200, -150}}, textString = "%name")}),
    Documentation(info = "<html><head></head><body><p>Calculates how much of two components dissolves in each other between <b>Tmin</b> and <b>Tmax</b>. Use it in one of two ways: extend it, as in <a href=\"modelica://OMChemSim.LiquidLiquidDiagrams.Examples.ButanolWater\">ButanolWater</a>, or drag and drop it into a model.</p>
<p>Give the two components in <b>C</b>. In the tab <b>Diagram Specifications</b>, choose the thermodynamic package in <b>Liquids</b>, as in the <a href=\"modelica://OMChemSim.UnitOperations.Decanter\">Decanter</a>, and give the temperatures, the pressure and the number of points. The pressure only matters with an equation of state, and for the boiling point.</p>
<p><b>Diagram:</b> open a <b>New Array Parametric Plot Window</b>. Plot <code>T</code> over <code>x1poor</code> and <code>T</code> over <code>x1rich</code>. Between the two curves the mixture forms two liquids, and outside them there is one. For mass fractions use <code>w1poor</code> and <code>w1rich</code>.</p>
<p><b>Critical temperature:</b> if the two liquids become one between Tmin and Tmax, the curve begins or ends at this temperature, and both curves meet there. <code>critical</code> shows this. If the components mix completely in the whole range, the simulation stops with a message.</p>
<p><b>Please note</b></p>
<ul>
<li>A warning tells above which temperature (<code>Tboil</code>) the two liquids boil at P. At this temperature the two liquids and the vapour are in equilibrium.</li>
<li>If there are several separate ranges with two liquids, only the lowest one is calculated.</li>
<li>The parameters of the library are fitted to vapour-liquid data. Solubilities calculated with them can be far from the measured ones.</li>
<li>Parameters fitted to the solubilities at one temperature are less accurate at others.</li>
</ul></body></html>"));
end Solubility;
