within OMChemSim.UnitOperations;

model ExtractionColumn "Model of an extraction column: two liquids in counterflow through equilibrium stages"
  extends OMChemSim.Files.Icons.ExtractionColumn;
  import OMChemSim.Files.ThermodynamicFunctions.LiquidLiquid;
  parameter Integer Nc(start = 2) "Number of components";
  parameter OMChemSim.Files.ChemsepDatabase.GeneralProperties C[Nc] "Component instances array";
  //========================================================================================
  parameter Integer Nt(min = 1, start = 5) "Number of equilibrium stages, counted from the top" annotation(
    Dialog(tab = "Column Specifications", group = "Calculation Parameters"));
  replaceable model Liquids = OMChemSim.Files.Models.TwoLiquids.NotChosen constrainedby OMChemSim.Files.Models.TwoLiquids.Liquids "Thermodynamic package: the one of the streams" annotation(
    choicesAllMatching = true,
    Dialog(tab = "Column Specifications", group = "Thermodynamic Package"));
  parameter OMChemSim.Types.ExtractionSpec Spec = OMChemSim.Types.ExtractionSpec.Adiabatic "Which value fixes the temperatures" annotation(
    Evaluate = true,
    Dialog(tab = "Column Specifications", group = "Temperature"));
  parameter Real T_spec(unit = "K") = 298.15 "Temperature of all stages" annotation(
    Dialog(tab = "Column Specifications", group = "Temperature", enable = Spec == OMChemSim.Types.ExtractionSpec.Isothermal));
  //========================================================================================
  Real Fheavy[Nt](each unit = "mol/s", each min = 0, each start = Fg) "Flow of the heavy liquid leaving each stage downwards";
  Real Flight[Nt](each unit = "mol/s", each min = 0, each start = Fg) "Flow of the light liquid leaving each stage upwards";
  Real xheavy[Nt, Nc](each unit = "1", each min = 0, each max = 1) "Mole fractions of the heavy liquid leaving each stage";
  Real xlight[Nt, Nc](each unit = "1", each min = 0, each max = 1) "Mole fractions of the light liquid leaving each stage";
  Real T[Nt](each unit = "K", each start = Tg) "Temperatures of the stages";
  Real P[Nt](each unit = "Pa", each start = Pg) "Pressures of the stages";
  Real rhoheavy[Nt](each unit = "kg/m3") "Density of the heavy liquid";
  Real rholight[Nt](each unit = "kg/m3") "Density of the light liquid";
  Real toLight_c[Nc](each unit = "1") "Part of each component that leaves with the light liquid at the top; the rest leaves with the heavy liquid";
  Real Q(unit = "W") "Heat added (negative: heat removed); 0 for an adiabatic column";
  //========================================================================================
  OMChemSim.Files.Interfaces.matConn In_Top(Nc = Nc) "Feed of the heavy liquid" annotation(
    Placement(visible = true, transformation(origin = {-100, 80}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-250, 302}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  OMChemSim.Files.Interfaces.matConn In_Bot(Nc = Nc) "Feed of the light liquid" annotation(
    Placement(visible = true, transformation(origin = {-100, -80}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {-250, -300}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  OMChemSim.Files.Interfaces.matConn Out_Top(Nc = Nc) "Light liquid" annotation(
    Placement(visible = true, transformation(origin = {100, 80}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {250, 300}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  OMChemSim.Files.Interfaces.matConn Out_Bot(Nc = Nc) "Heavy liquid" annotation(
    Placement(visible = true, transformation(origin = {100, -80}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {250, -300}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  OMChemSim.Files.Interfaces.enConn En annotation(
    Placement(visible = true, transformation(origin = {0, -100}, extent = {{-10, -10}, {10, 10}}, rotation = 0), iconTransformation(origin = {90, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  extends GuessModels.InitialGuess;
  Liquids liquids(Nc = Nc, C = C, T(start = Tg)) "Parameters of the package, and the feed at the top on its own";
protected
  Real state "0: solved. 1: only one liquid on the stage bad. 2: not converged";
  Real bad "Stage with only one liquid";
  Real fheavy[Nt, Nc], flight[Nt, Nc] "Component flows leaving each stage";
  Real rhoc[Nt, Nc] "Molar densities of the components";
equation
  P = {In_Top.P + (if Nt > 1 then (j - 1) / max(Nt - 1, 1) else 0) * (In_Bot.P - In_Top.P) for j in 1:Nt};
//All stages: equilibrium, material and energy balances
  (state, bad, fheavy, flight, T) = OMChemSim.Files.ThermodynamicFunctions.Extraction.column(liquids.method, Nc, liquids.ll_a, liquids.ll_b, liquids.ll_r, liquids.ll_q, liquids.ll_w, liquids.ll_groups, C.VapCp, C.HOV, C.Tc, Nt, In_Top.F * In_Top.x_pc[1, :], In_Bot.F * In_Bot.x_pc[1, :], In_Top.F * In_Top.H, In_Bot.F * In_Bot.H, In_Top.T, In_Bot.T, Spec == OMChemSim.Types.ExtractionSpec.Adiabatic, T_spec, P);
  for j in 1:Nt loop
    Fheavy[j] = sum(fheavy[j, :]);
    Flight[j] = sum(flight[j, :]);
//(a liquid without flow gets the composition of its feed, so that the message below can appear)
    for i in 1:Nc loop
      xheavy[j, i] = if noEvent(Fheavy[j] > 0) then fheavy[j, i] / max(Fheavy[j], 1e-100) else In_Top.x_pc[1, i];
      xlight[j, i] = if noEvent(Flight[j] > 0) then flight[j, i] / max(Flight[j], 1e-100) else In_Bot.x_pc[1, i];
    end for;
    for i in 1:Nc loop
      rhoc[j, i] = OMChemSim.Files.ThermodynamicFunctions.LiquidDensity(C[i].LiqDen, C[i].Tc, T[j]);
    end for;
    rhoheavy[j] = LiquidLiquid.density(Nc, xheavy[j, :], C.MW, rhoc[j, :]);
    rholight[j] = LiquidLiquid.density(Nc, xlight[j, :], C.MW, rhoc[j, :]);
  end for;
  for i in 1:Nc loop
    toLight_c[i] = flight[1, i] / max(flight[1, i] + fheavy[Nt, i], 1e-100);
  end for;
//The feed at the top on its own (see Liquids)
  liquids.T = In_Top.T;
  liquids.P = In_Top.P;
  liquids.z_c = In_Top.x_pc[1, :];
//Connectors
  Out_Top.P = In_Top.P;
  Out_Top.T = T[1];
  Out_Top.F = Flight[1];
  Out_Top.x_pc[1, :] = xlight[1, :];
  Out_Bot.P = In_Bot.P;
  Out_Bot.T = T[Nt];
  Out_Bot.F = Fheavy[Nt];
  Out_Bot.x_pc[1, :] = xheavy[Nt, :];
  Q = Out_Top.F * Out_Top.H + Out_Bot.F * Out_Bot.H - In_Top.F * In_Top.H - In_Bot.F * In_Bot.H;
  En.Q = Q;
//=============================================================================================
//Checks
  assert(Nt >= 1, "Extraction column: the column needs at least one stage (Nt).");
  assert(In_Top.xvap <= 1e-6 and In_Bot.xvap <= 1e-6, "Extraction column: a feed contains vapour. Both feeds must be liquid: lower the temperature or raise the pressure.");
  assert(state < 0.5 or state > 1.5, "Extraction column: there is only one liquid on stage " + String(integer(bad + 0.5)) + " (counted from the top). Either the solvent flow is so small that all of it dissolves, or so much of the other components dissolves that the two liquids mix completely. Change the flow of the solvent, the temperature or the solvent.");
  assert(state < 1.5, "Extraction column: the calculation of the stages did not converge. The two liquids are probably almost equal on some stage. Change the flow of the solvent or the number of stages.");
  assert(state > 0.5 or max(rhoheavy - rholight) > 0, "Extraction column: the liquid fed at the top is lighter than the one fed at the bottom. Connect the heavier feed to the upper port.");
  assert(state > 0.5 or min(rhoheavy - rholight) > 0 or max(rhoheavy - rholight) <= 0, "Extraction column: on some stages the liquid that should flow downwards is the lighter one. A real column does not work like this.", AssertionLevel.warning);
  assert(Out_Top.xvap <= 1e-6 and Out_Bot.xvap <= 1e-6, "Extraction column: the liquids leaving the column would boil. Lower the temperature or raise the pressure.");
  assert(state > 0.5 or Spec == OMChemSim.Types.ExtractionSpec.Isothermal or abs(Q) <= 0.01 * (abs(In_Top.F) + abs(In_Bot.F)), "Extraction column: the energy balance of the adiabatic column is not closed (" + String(Q) + " W). Choose the package of the streams in Liquids, with the same parameters.", AssertionLevel.warning);
  annotation(
    Icon(coordinateSystem(extent = {{-250, -450}, {250, 450}})),
    Diagram(coordinateSystem(extent = {{-100, -100}, {100, 100}})),
    Documentation(info = "<html><head></head><body><p>The <b>Extraction Column</b> transfers components from one liquid to another that does not mix with it, for example acetone from water to benzene. The heavy liquid enters at the top and flows downwards, and the light liquid enters at the bottom and rises. Both liquids leave each stage in equilibrium with each other.</p>
<p>The column has the following connection ports:</p>
<ol>
<li>Four Material Streams: <b>In_Top</b> (feed of the heavy liquid), <b>In_Bot</b> (feed of the light liquid), <b>Out_Top</b> (light liquid) and <b>Out_Bot</b> (heavy liquid)</li>
<li>One Energy Stream: the heat added <b>En</b></li>
</ol>
<p><b>Which feed goes where?</b> Always connect the heavier feed to the upper port. A solvent that is lighter than the other feed, such as benzene with water, enters at the bottom. A heavier solvent, such as chloroform with water, enters at the top.</p>
<p>Enter in the tab <b>Column Specifications</b>:</p>
<table border=\"1\" cellspacing=\"0\" cellpadding=\"2\">
<tr><th>Parameter</th><th>Meaning</th></tr>
<tr><td>Nt</td><td>Number of equilibrium stages, counted from the top</td></tr>
<tr><td>Liquids</td><td>Thermodynamic package, from the list. <b>It must be the package of the streams, with the same interaction parameters.</b> Without a choice the simulation stops with a message. See <a href=\"modelica://OMChemSim.Files.Models.TwoLiquids\">TwoLiquids</a></td></tr>
<tr><td>Spec</td><td><b>Adiabatic</b> (default): the temperatures follow from the energy balances. <b>Isothermal</b>: all stages are at <b>T_spec</b> (K), and the heat <b>Q</b> is calculated</td></tr>
</table>
<p>No start values are needed. The pressures of the outlets are those of the feeds at the same end.</p>
<p><b>Results:</b> for each stage the flows <b>Fheavy</b> and <b>Flight</b>, the mole fractions <b>xheavy</b> and <b>xlight</b> of the liquids that leave it, the temperature <b>T</b> and the densities <b>rhoheavy</b> and <b>rholight</b>. <b>toLight_c</b> is the part of each component that leaves with the light liquid. <b>Q</b> is the heat added.</p>
<p><b>Solvent flow for a given purity:</b> leave the flow of the solvent open, and give the mole fraction in the product instead, for example <code>S4.x_pc[1, 1] = 0.0005;</code></p>
<p><b>Please note</b></p>
<ul>
<li>The stages are equilibrium stages. A real column needs more.</li>
<li>If one of the liquids dissolves completely on a stage, the simulation stops with a message. This happens with too little solvent, or if so much of the other components dissolves that the two liquids mix completely.</li>
<li>Both feeds must be liquid. If the products would boil, the simulation stops with a message.</li>
<li>The parameters of the library are fitted to vapour-liquid data. The results can be far from measured ones, so use parameters fitted to liquid-liquid data if you have them. The <a href=\"modelica://OMChemSim.LiquidLiquidDiagrams\">diagrams</a> show what the parameters give.</li>
<li>Side feeds and stage efficiencies are not available.</li>
</ul>
<p>The calculation is explained in <a href=\"modelica://OMChemSim.Files.ThermodynamicFunctions.Extraction\">Extraction</a>. Example: <a href=\"modelica://OMChemSim.Examples.Extraction.AcetoneExtraction\">AcetoneExtraction</a>.</p></body></html>"));
end ExtractionColumn;
