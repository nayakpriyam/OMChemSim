within OMChemSim.LiquidLiquidDiagrams;

package Examples "Diagrams that can be simulated directly"
  extends Modelica.Icons.ExamplesPackage;

  model ButanolWater "Mutual solubility of 1-butanol and water with NRTL"
    extends Modelica.Icons.Example;
    import data = OMChemSim.Files.ChemsepDatabase;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    extends OMChemSim.LiquidLiquidDiagrams.Solubility(C = {but, wat}, Tmin = 273.15, Tmax = 400, P = 101325, redeclare model Liquids = OMChemSim.Files.Models.TwoLiquids.NRTL(A_cc = {{0, 345.11}, {2142.56, 0}}, alpha_cc = {{0, 0.4}, {0.4, 0}}));
    annotation(
      experiment(StartTime = 0, StopTime = 1, Tolerance = 1e-06, Interval = 0.5),
      Documentation(info = "<html><head></head><body><p>Mutual solubility of 1-butanol and water between 273.15 K and 400 K. The NRTL parameters are fitted to the recommended solubilities of the IUPAC-NIST Solubility Database at 298.2 K, as in the example <a href=\"modelica://OMChemSim.Examples.Decanter.DecanterFromDialog\">DecanterFromDialog</a>.</p>
<p>To plot it in OMEdit, open a <b>New Array Parametric Plot Window</b>. Plot <code>T</code> over <code>x1poor</code> and <code>T</code> over <code>x1rich</code>.</p>
<p><b>Results:</b> at 298.2 K the mole fractions of 1-butanol are 0.0191 and 0.488. A warning tells that the two liquids boil above 366.4 K at 101325 Pa. Far from 298.2 K the curve is less accurate: the measured solubility of 1-butanol in water first falls with the temperature, and the calculated one rises.</p></body></html>"));
  end ButanolWater;

  model AcetoneWaterBenzene "Triangle diagram of acetone, water and benzene with NRTL"
    extends Modelica.Icons.Example;
    import data = OMChemSim.Files.ChemsepDatabase;
    parameter data.Acetone ace;
    parameter data.Water wat;
    parameter data.Benzene benz;
    extends OMChemSim.LiquidLiquidDiagrams.Triangle(C = {ace, wat, benz}, T = 298.15, P = 101325, redeclare model Liquids = OMChemSim.Files.Models.TwoLiquids.NRTL(A_cc = {{0, 814.1435, -396.4935}, {1324.9767, 0, 3562.82}, {886.5703, 2405.56, 0}}, alpha_cc = {{0, 0.5663, 0.2971}, {0.5663, 0, 0.2}, {0.2971, 0.2, 0}}));
    annotation(
      experiment(StartTime = 0, StopTime = 1, Tolerance = 1e-06, Interval = 0.5),
      Documentation(info = "<html><head></head><body><p>Two liquids of acetone, water and benzene at 298.15 K, with the NRTL parameters of the example <a href=\"modelica://OMChemSim.Examples.Decanter.ExtractionStage\">ExtractionStage</a>. Acetone mixes completely with water and with benzene, but water and benzene do not mix.</p>
<p>To plot it in OMEdit, open a <b>New Array Parametric Plot Window</b>. Plot <code>Yframe</code> over <code>Xframe</code>, <code>Ycurve</code> over <code>Xcurve</code> and <code>Yties</code> over <code>Xties</code>. Acetone is at the top, water on the left and benzene on the right.</p>
<p><b>Results:</b> with little acetone, it dissolves better in benzene than in water: the tie lines rise to the right. The curve ends at the plait point, with mole fractions of 0.63 acetone, 0.25 water and 0.12 benzene.</p></body></html>"));
  end AcetoneWaterBenzene;

  annotation(
    Documentation(info = "<html><head></head><body><p>Examples of the diagrams: <a href=\"modelica://OMChemSim.LiquidLiquidDiagrams.Examples.ButanolWater\">ButanolWater</a> (mutual solubility) and <a href=\"modelica://OMChemSim.LiquidLiquidDiagrams.Examples.AcetoneWaterBenzene\">AcetoneWaterBenzene</a> (triangle diagram).</p></body></html>"));
end Examples;
