within OMChemSim;
package LiquidLiquidDiagrams "Diagrams of two liquids: mutual solubility of two components, and triangle diagram of three components"
  extends Modelica.Icons.VariantsPackage;
  annotation(
    Documentation(info = "<html><head></head><body><p>Diagrams of liquids that do not mix completely:</p>
<table border=\"1\" cellspacing=\"0\" cellpadding=\"2\">
<tr><th>Model</th><th>Use</th></tr>
<tr><td><a href=\"modelica://OMChemSim.LiquidLiquidDiagrams.Solubility\">Solubility</a></td><td>Mutual solubility of two components against the temperature</td></tr>
<tr><td><a href=\"modelica://OMChemSim.LiquidLiquidDiagrams.Triangle\">Triangle</a></td><td>Triangle diagram of three components at one temperature, with tie lines</td></tr>
</table>
<p>Both work with NRTL, UNIQUAC, UNIFAC, Peng-Robinson (1976 and 1978) and Soave-Redlich-Kwong. The <a href=\"modelica://OMChemSim.LiquidLiquidDiagrams.Examples\">Examples</a> can be simulated directly.</p></body></html>"));
end LiquidLiquidDiagrams;
