within OMChemSim.LiquidLiquidDiagrams;

model Triangle "Triangle diagram of three components, with the curve of the two liquids and tie lines"
  import OMChemSim.Files.ThermodynamicFunctions.Psat;
  final parameter Integer Nc = 3 "Number of components";
  parameter OMChemSim.Files.ChemsepDatabase.GeneralProperties C[Nc] "Component instances array; component 1 is at the top of the triangle, 2 on the left, 3 on the right";
  replaceable model Liquids = OMChemSim.Files.Models.TwoLiquids.NotChosen constrainedby OMChemSim.Files.Models.TwoLiquids.Liquids "Thermodynamic package" annotation(
    choicesAllMatching = true,
    Dialog(tab = "Diagram Specifications", group = "Thermodynamic Package"));
  parameter Real T(unit = "K") = 298.15 "Temperature" annotation(
    Dialog(tab = "Diagram Specifications", group = "Conditions"));
  parameter Real P(unit = "Pa") = 101325 "Pressure" annotation(
    Dialog(tab = "Diagram Specifications", group = "Conditions"));
  parameter Integer N(min = 5) = 41 "Number of points on each side of the curve" annotation(
    Dialog(tab = "Diagram Specifications", group = "Diagram"));
  parameter Integer Nties(min = 1, max = N - 1) = 10 "Number of tie lines to draw" annotation(
    Dialog(tab = "Diagram Specifications", group = "Diagram"));
  parameter Integer start(min = 0, max = 3) = 0 "Pair of components to start at, 1: (1, 2), 2: (1, 3), 3: (2, 3); 0: automatic" annotation(
    Dialog(tab = "Diagram Specifications", group = "Diagram"));
  //========================================================================================
  Real xa[N, Nc](each unit = "1") "Mole fractions of the first liquid";
  Real xb[N, Nc](each unit = "1") "Mole fractions of the second liquid, in equilibrium with the same row of xa";
  Integer pair "Pair of components where the tie lines start: 1: (1, 2), 2: (1, 3), 3: (2, 3)";
  Boolean plait "true: the curve ends at the plait point, where the two liquids become one. false: it ends at another side of the triangle";
  Boolean other "true: another pair forms two liquids that are not part of this curve";
  Boolean three "true: three liquids form at some of these compositions; the curve is not valid there";
  Real ysum "Highest sum of the mole fractions of the vapour over the liquids; above 1 they boil at P";
  Real Xcurve[2 * N], Ycurve[2 * N] "Curve of the two liquids, to plot";
  Real Xties[N + Nties], Yties[N + Nties] "Tie lines, to plot";
  Real Xframe[4], Yframe[4] "Sides of the triangle, to plot";
  Liquids liquids(Nc = Nc, C = C, T = T, P = P, z_c = fill(1 / 3, Nc)) "Its parameters are used";
protected
  Real xc[2 * N, 2], xt[N + Nties, 2], ys[N];
equation
  (pair, xa, xb, plait, other, three) = Functions.binodal(liquids.method, liquids.ll_a, liquids.ll_b, liquids.ll_r, liquids.ll_q, liquids.ll_w, liquids.ll_groups, T, P, N, start);
  ysum = max(ys);
  for i in 1:N loop
    ys[i] = Functions.vapourSum(liquids.method, Nc, liquids.ll_a, liquids.ll_b, liquids.ll_r, liquids.ll_q, liquids.ll_w, liquids.ll_groups, {Psat(C[j].VP, T) for j in 1:Nc}, xa[i, :], T, P);
    xc[i, :] = Functions.corner(xa[i, :]);
    xc[2 * N + 1 - i, :] = Functions.corner(xb[i, :]);
  end for;
  xt = Functions.tieLines(N, Nties, xa, xb);
  Xcurve = xc[:, 1];
  Ycurve = xc[:, 2];
  Xties = xt[:, 1];
  Yties = xt[:, 2];
  Xframe = {0, 1, 0.5, 0};
  Yframe = {0, 0, 0.8660254037844386, 0};
  assert(pair > 0, if start > 0 then "Triangle: the two components chosen in start do not form two liquids at " + String(T) + " K." else "Triangle: no two of the three components form two liquids at " + String(T) + " K with this package and its parameters, so there is no curve.");
  assert(not other, "Triangle: another pair of components also forms two liquids, which are not part of this curve. Choose the pair in start to see them.", AssertionLevel.warning);
  assert(not three, "Triangle: three liquids form at some of these compositions. The diagram has only two liquids, so it is not valid there.", AssertionLevel.warning);
  assert(ysum <= 1 + 1e-6, "Triangle: some of the liquids would boil at " + String(T) + " K and " + String(P) + " Pa. This part of the curve needs a higher pressure.", AssertionLevel.warning);
  annotation(
    Icon(graphics = {Rectangle(lineColor = {0, 70, 70}, fillColor = {255, 255, 255}, fillPattern = FillPattern.Solid, extent = {{-100, 100}, {100, -100}}), Line(points = {{-80, -65}, {80, -65}, {0, 74}, {-80, -65}}, color = {0, 70, 70}), Line(points = {{-70, -65}, {-52, -20}, {-10, 10}, {30, -10}, {64, -65}}, color = {0, 70, 70}, thickness = 0.5, smooth = Smooth.Bezier), Line(points = {{-58, -40}, {52, -46}}, color = {0, 70, 70}), Line(points = {{-42, -16}, {36, -24}}, color = {0, 70, 70}), Text(extent = {{-200, -110}, {200, -150}}, textString = "%name")}),
    Documentation(info = "<html><head></head><body><p>Calculates the area with two liquids of three components at one temperature, and the tie lines. A tie line connects two liquids in equilibrium. Use the diagram to choose a solvent for an extraction. Extend the model, as in <a href=\"modelica://OMChemSim.LiquidLiquidDiagrams.Examples.AcetoneWaterBenzene\">AcetoneWaterBenzene</a>, or drag and drop it into a model.</p>
<p>Give the three components in <b>C</b>: the first is at the top of the triangle, the second on the left and the third on the right. For an extraction, enter the component to be extracted first. In the tab <b>Diagram Specifications</b>, choose the thermodynamic package in <b>Liquids</b>, as in the <a href=\"modelica://OMChemSim.UnitOperations.Decanter\">Decanter</a>, and give the temperature and the pressure. The pressure only matters with an equation of state, and for the check of boiling.</p>
<p><b>Diagram:</b> open a <b>New Array Parametric Plot Window</b>, and plot</p>
<ul>
<li><code>Yframe</code> over <code>Xframe</code>: the sides of the triangle</li>
<li><code>Ycurve</code> over <code>Xcurve</code>: the curve of the two liquids</li>
<li><code>Yties</code> over <code>Xties</code>: the tie lines</li>
</ul>
<p><b>Compositions:</b> each row of <code>xa</code> and the same row of <code>xb</code> are the mole fractions of two liquids in equilibrium. If only two of the components form two liquids, the curve ends at the <b>plait point</b>, the last row, where both liquids are equal (<code>plait</code> = true). If a second pair forms two liquids too, the area can reach from one side of the triangle to the other.</p>
<p><b>Please note</b></p>
<ul>
<li>If no two components form two liquids, the simulation stops with a message.</li>
<li>The model shows one area with two liquids. A warning tells if another pair has an area of its own; choose it in <b>start</b>.</li>
<li>Three liquids are not calculated. A warning tells if they form; the curve is then not valid.</li>
<li>A warning tells if the liquids would boil at T and P.</li>
<li>The parameters of the library are fitted to vapour-liquid data. Solubilities calculated with them can be far from the measured ones.</li>
</ul></body></html>"));
end Triangle;
