within OMChemSim.Examples;

package Extraction "Example of Simulating an Extraction Column"
  extends Modelica.Icons.ExamplesPackage;

  model MS "Extension of Material Stream with NRTL, for acetone, water and benzene"
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.NRTL(A_cc = {{0, 814.1435, -396.4935}, {1324.9767, 0, 3562.82}, {886.5703, 2405.56, 0}}, alpha_cc = {{0, 0.5663, 0.2971}, {0.5663, 0, 0.2}, {0.2971, 0.2, 0}});
    annotation(
      Documentation(info = "<html><head></head><body><p>Non-executable model: <a href=\"modelica://OMChemSim.Streams.MaterialStream\">MaterialStream</a> with the <a href=\"modelica://OMChemSim.Files.ThermodynamicPackages.NRTL\">NRTL</a> property package, used in <a href=\"modelica://OMChemSim.Examples.Extraction.AcetoneExtraction\">AcetoneExtraction</a>. The interaction parameters are explained in the example <a href=\"modelica://OMChemSim.Examples.Decanter.ExtractionStage\">ExtractionStage</a> of the decanter.</p></body></html>"));
  end MS;

  model AcetoneExtraction "Extraction of acetone from water with benzene"
    extends Modelica.Icons.Example;
    import data = OMChemSim.Files.ChemsepDatabase;
    parameter data.Acetone ace;
    parameter data.Water wat;
    parameter data.Benzene benz;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {ace, wat, benz};
    OMChemSim.Examples.Extraction.MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.05, 0.95, 0}) annotation(
      Placement(visible = true, transformation(origin = {-80, 42}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.Examples.Extraction.MS S2(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 20, z_feed = {0, 0, 1}) annotation(
      Placement(visible = true, transformation(origin = {-80, -54}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.UnitOperations.ExtractionColumn B1(Nc = Nc, C = C, Nt = 5, redeclare model Liquids = OMChemSim.Files.Models.TwoLiquids.NRTL(A_cc = {{0, 814.1435, -396.4935}, {1324.9767, 0, 3562.82}, {886.5703, 2405.56, 0}}, alpha_cc = {{0, 0.5663, 0.2971}, {0.5663, 0, 0.2}, {0.2971, 0.2, 0}})) annotation(
      Placement(visible = true, transformation(origin = {0, -6}, extent = {{-40, -72}, {40, 72}}, rotation = 0)));
    OMChemSim.Examples.Extraction.MS S3(Nc = Nc, C = C) annotation(
      Placement(visible = true, transformation(origin = {80, 42}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.Examples.Extraction.MS S4(Nc = Nc, C = C) annotation(
      Placement(visible = true, transformation(origin = {80, -54}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  equation
    connect(S1.Out, B1.In_Top) annotation(
      Line(points = {{-70, 42}, {-40, 42}}, color = {0, 70, 70}));
    connect(S2.Out, B1.In_Bot) annotation(
      Line(points = {{-70, -54}, {-40, -54}}, color = {0, 70, 70}));
    connect(B1.Out_Top, S3.In) annotation(
      Line(points = {{40, 42}, {70, 42}}, color = {0, 70, 70}));
    connect(B1.Out_Bot, S4.In) annotation(
      Line(points = {{40, -54}, {70, -54}}, color = {0, 70, 70}));
    annotation(
      experiment(StartTime = 0, StopTime = 1, Tolerance = 1e-06, Interval = 0.5),
      Documentation(info = "<html><head></head><body><p>Benzene takes acetone out of water in an <a href=\"modelica://OMChemSim.UnitOperations.ExtractionColumn\">extraction column</a>. The water is heavier and enters at the top; the benzene enters at the bottom.</p>
<p><b>Component system:</b> acetone, water, benzene (NRTL)<br><b>Feed S1:</b> 100 mol/s at 298.15 K and 101325 Pa, mole fractions 0.05, 0.95, 0<br><b>Solvent S2:</b> 20 mol/s of benzene at the same conditions<br><b>Column:</b> 5 stages, adiabatic</p>
<p><b>Interaction parameters:</b> those of the example <a href=\"modelica://OMChemSim.Examples.Decanter.ExtractionStage\">ExtractionStage</a> of the decanter. They are given to the streams and to the column.</p>
<p><b>Results:</b> 98.8 % of the acetone leaves with the benzene (S3, 25.08 mol/s, mole fraction 0.197 of acetone). The water (S4, 94.92 mol/s) still has a mole fraction of 0.00064 of acetone. A single stage with the same flows, as in ExtractionStage, takes out only 70 %. The absorption column of DWSIM in its extractor mode gives the same compositions on every stage.</p></body></html>"));
  end AcetoneExtraction;

  annotation(
    Documentation(info = "<html><head></head><body><p>Example of the <a href=\"modelica://OMChemSim.UnitOperations.ExtractionColumn\">extraction column</a>: <a href=\"modelica://OMChemSim.Examples.Extraction.AcetoneExtraction\">AcetoneExtraction</a>, acetone from water to benzene.</p></body></html>"));
end Extraction;
