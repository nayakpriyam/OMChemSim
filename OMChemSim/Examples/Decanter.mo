within OMChemSim.Examples;

package Decanter "Examples of Simulating a Decanter"
  extends Modelica.Icons.ExamplesPackage;

  model MS "Extension of Material Stream with NRTL, for 1-butanol and water"
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.NRTL(A_cc = {{0, 345.11}, {2142.56, 0}}, alpha_cc = {{0, 0.4}, {0.4, 0}});
    annotation(
      Documentation(info = "<html><head></head><body><p>Non-executable model: <a href=\"modelica://OMChemSim.Streams.MaterialStream\">MaterialStream</a> with the <a href=\"modelica://OMChemSim.Files.ThermodynamicPackages.NRTL\">NRTL</a> property package, used in <a href=\"modelica://OMChemSim.Examples.Decanter.DecanterFromDialog\">DecanterFromDialog</a>. The interaction parameters are explained there.</p></body></html>"));
  end MS;

  model DecanterFromDialog "Two liquids of 1-butanol and water, with all the values entered in the dialogs"
    extends Modelica.Icons.Example;
    import data = OMChemSim.Files.ChemsepDatabase;
    parameter data.Onebutanol but;
    parameter data.Water wat;
    parameter Integer Nc = 2;
    parameter data.GeneralProperties C[Nc] = {but, wat};
    OMChemSim.Examples.Decanter.MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 101325, F_feed = 100, z_feed = {0.25, 0.75}) annotation(
      Placement(visible = true, transformation(origin = {-70, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.Examples.Decanter.MS S2(Nc = Nc, C = C) annotation(
      Placement(visible = true, transformation(origin = {70, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.Examples.Decanter.MS S3(Nc = Nc, C = C) annotation(
      Placement(visible = true, transformation(origin = {70, -30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.UnitOperations.Decanter B1(Nc = Nc, C = C, redeclare model Liquids = OMChemSim.Files.Models.TwoLiquids.NRTL(A_cc = {{0, 345.11}, {2142.56, 0}}, alpha_cc = {{0, 0.4}, {0.4, 0}})) annotation(
      Placement(visible = true, transformation(origin = {0, 0}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
  equation
    connect(S1.Out, B1.In) annotation(
      Line(points = {{-60, 0}, {-20, 0}}, color = {0, 70, 70}));
    connect(B1.Out1, S2.In) annotation(
      Line(points = {{20, 6}, {40, 6}, {40, 30}, {60, 30}}, color = {0, 70, 70}));
    connect(B1.Out2, S3.In) annotation(
      Line(points = {{20, -6}, {40, -6}, {40, -30}, {60, -30}}, color = {0, 70, 70}));
    annotation(
      experiment(StartTime = 0, StopTime = 1, Tolerance = 1e-06, Interval = 0.5),
      Documentation(info = "<html><head></head><body><p>A mixture of 1-butanol and water splits into two liquids in a <a href=\"modelica://OMChemSim.UnitOperations.Decanter\">Decanter</a>. The feed is given in the tab <b>Feed</b> of S1, and the thermodynamic package in the tab <b>Decanter Specifications</b> of B1, so the model has no equations besides the connections.</p>
<p><b>Component system:</b> 1-butanol, water (NRTL)<br><b>Feed:</b> 100 mol/s at 298.15 K and 101325 Pa, mole fractions 0.25, 0.75<br><b>Decanter:</b> at the temperature and pressure of the feed</p>
<p><b>Interaction parameters:</b> those of the library are fitted to vapour-liquid data and give 0.006 and 0.40 for the mole fractions of 1-butanol in the two liquids. The parameters used here are fitted to the recommended values of the IUPAC-NIST Solubility Database at 298.2 K, 0.0191 and 0.488, with alpha = 0.4. They must be given to the streams and to the decanter.</p>
<p><b>Results:</b> the light liquid S2, 49.24 mol/s, contains most of the 1-butanol (mole fraction 0.488). The heavy liquid S3, 50.76 mol/s, is water with a mole fraction of 0.0191 of 1-butanol. The densities are 839 and 979 kg/m3.</p></body></html>"));
  end DecanterFromDialog;

  model MSAcetone "Extension of Material Stream with NRTL, for acetone, water and benzene"
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.NRTL(A_cc = {{0, 814.1435, -396.4935}, {1324.9767, 0, 3562.82}, {886.5703, 2405.56, 0}}, alpha_cc = {{0, 0.5663, 0.2971}, {0.5663, 0, 0.2}, {0.2971, 0.2, 0}});
    annotation(
      Documentation(info = "<html><head></head><body><p>Non-executable model: <a href=\"modelica://OMChemSim.Streams.MaterialStream\">MaterialStream</a> with the <a href=\"modelica://OMChemSim.Files.ThermodynamicPackages.NRTL\">NRTL</a> property package, used in <a href=\"modelica://OMChemSim.Examples.Decanter.ExtractionStage\">ExtractionStage</a>. The interaction parameters are explained there.</p></body></html>"));
  end MSAcetone;

  model ExtractionStage "One stage of an extraction: acetone goes from water to benzene in a mixer and a decanter"
    extends Modelica.Icons.Example;
    import data = OMChemSim.Files.ChemsepDatabase;
    parameter data.Acetone ace;
    parameter data.Water wat;
    parameter data.Benzene benz;
    parameter Integer Nc = 3;
    parameter data.GeneralProperties C[Nc] = {ace, wat, benz};
    OMChemSim.Examples.Decanter.MSAcetone S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 200000, F_feed = 100, z_feed = {0.05, 0.95, 0}) annotation(
      Placement(visible = true, transformation(origin = {-90, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.Examples.Decanter.MSAcetone S2(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = 200000, F_feed = 20, z_feed = {0, 0, 1}) annotation(
      Placement(visible = true, transformation(origin = {-90, -30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.UnitOperations.Mixer B1(Nc = Nc, NI = 2, C = C) annotation(
      Placement(visible = true, transformation(origin = {-50, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.Examples.Decanter.MSAcetone S3(Nc = Nc, C = C) annotation(
      Placement(visible = true, transformation(origin = {-14, 0}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.UnitOperations.Decanter B2(Nc = Nc, C = C, redeclare model Liquids = OMChemSim.Files.Models.TwoLiquids.NRTL(A_cc = {{0, 814.1435, -396.4935}, {1324.9767, 0, 3562.82}, {886.5703, 2405.56, 0}}, alpha_cc = {{0, 0.5663, 0.2971}, {0.5663, 0, 0.2}, {0.2971, 0.2, 0}})) annotation(
      Placement(visible = true, transformation(origin = {36, 0}, extent = {{-20, -20}, {20, 20}}, rotation = 0)));
    OMChemSim.Examples.Decanter.MSAcetone S4(Nc = Nc, C = C) annotation(
      Placement(visible = true, transformation(origin = {90, 30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
    OMChemSim.Examples.Decanter.MSAcetone S5(Nc = Nc, C = C) annotation(
      Placement(visible = true, transformation(origin = {90, -30}, extent = {{-10, -10}, {10, 10}}, rotation = 0)));
  equation
    connect(S1.Out, B1.In[1]) annotation(
      Line(points = {{-80, 30}, {-60, 30}, {-60, 0}}, color = {0, 70, 70}));
    connect(S2.Out, B1.In[2]) annotation(
      Line(points = {{-80, -30}, {-60, -30}, {-60, 0}}, color = {0, 70, 70}));
    connect(B1.Out, S3.In) annotation(
      Line(points = {{-40, 0}, {-24, 0}}, color = {0, 70, 70}));
    connect(S3.Out, B2.In) annotation(
      Line(points = {{-4, 0}, {16, 0}}, color = {0, 70, 70}));
    connect(B2.Out1, S4.In) annotation(
      Line(points = {{56, 6}, {70, 6}, {70, 30}, {80, 30}}, color = {0, 70, 70}));
    connect(B2.Out2, S5.In) annotation(
      Line(points = {{56, -6}, {70, -6}, {70, -30}, {80, -30}}, color = {0, 70, 70}));
    annotation(
      experiment(StartTime = 0, StopTime = 1, Tolerance = 1e-06, Interval = 0.5),
      Documentation(info = "<html><head></head><body><p>Water with acetone (S1) is mixed with benzene (S2). The mixture S3 splits in the <a href=\"modelica://OMChemSim.UnitOperations.Decanter\">Decanter</a> into benzene with most of the acetone (S4) and water (S5).</p>
<p><b>Component system:</b> acetone, water, benzene (NRTL)<br><b>Feed S1:</b> 100 mol/s at 298.15 K and 200000 Pa, mole fractions 0.05, 0.95, 0<br><b>Solvent S2:</b> 20 mol/s of benzene at the same conditions<br><b>Decanter:</b> at the temperature and pressure of S3</p>
<p><b>Interaction parameters:</b> acetone with water and with benzene from the table of the library (vapour-liquid data). Benzene and water are not in the table. Their parameters are fitted to the recommended values of the IUPAC-NIST Solubility Database at 298.2 K, a mole fraction of 0.000409 of benzene in water and of 0.0030 of water in benzene, with alpha = 0.2.</p>
<p><b>Results:</b> the benzene takes up 70 % of the acetone, 3.51 mol/s. The mole fraction of acetone falls from 0.05 in S1 to 0.0154 in S5.</p>
<p><b>Why 200000 Pa?</b> A material stream knows only one liquid. The mixture S3, calculated as one liquid, would begin to boil at a pressure that is far too high. With less benzene this is above 1 atm, and the temperature of the mixer could then not be calculated.</p></body></html>"));
  end ExtractionStage;

  annotation(
    Documentation(info = "<html><head></head><body><p>Examples of the <a href=\"modelica://OMChemSim.UnitOperations.Decanter\">Decanter</a>:</p><ul><li><a href=\"modelica://OMChemSim.Examples.Decanter.DecanterFromDialog\">DecanterFromDialog</a>: 1-butanol and water, with all the values entered in the dialogs</li><li><a href=\"modelica://OMChemSim.Examples.Decanter.ExtractionStage\">ExtractionStage</a>: a mixer and a decanter as one stage of an extraction</li></ul></body></html>"));
end Decanter;
