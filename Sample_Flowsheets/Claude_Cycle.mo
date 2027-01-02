package Claude_Cycle "Claude process for liquefying methane: two regenerators, an expander and a throttle valve"

  model MS "Extension of Material Stream with Soave-Redlich-Kwong"
    extends OMChemSim.Streams.MaterialStream;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end MS;

  model StateSRK "Soave-Redlich-Kwong for the efficiency of the heat exchangers"
    extends OMChemSim.Files.Models.MixtureState;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end StateSRK;

  model Compressor "Extension of Adiabatic Compressor with Soave-Redlich-Kwong"
    extends OMChemSim.UnitOperations.AdiabaticCompressor;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end Compressor;

  model Separator "Extension of Flash with Soave-Redlich-Kwong"
    extends OMChemSim.UnitOperations.Flash;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end Separator;

  model Expander "Extension of Adiabatic Expander with Soave-Redlich-Kwong"
    extends OMChemSim.UnitOperations.AdiabaticExpander;
    extends OMChemSim.Files.ThermodynamicPackages.SoaveRedlichKwong;
  end Expander;

  model Flowsheet "Claude process for liquefying methane"
    extends Modelica.Icons.Example;
    import data = OMChemSim.Files.ChemsepDatabase;
    //=====================================================================
    //Compound
    parameter data.Methane C1;
    parameter Integer Nc = 1;
    parameter data.GeneralProperties C[Nc] = {C1};
    //=====================================================================
    //Conditions to study
    parameter Real Tthrottle(unit = "K") = 198.5 "Temperature before the throttle valve (S7)";
    parameter Real SplitRatio(unit = "1") = 0.75 "Fraction of S5 that goes to the throttle valve; the rest goes to the expander";
    parameter Real Phigh(unit = "Pa") = 6079500 "Pressure after the compressor";
    parameter Real Plow(unit = "Pa") = 101325 "Pressure after the valve and the expander";
    //=====================================================================
    //Material streams
    //Start values: only the pressure level is given for each stream and unit
    MS S1(Nc = Nc, C = C, IsFeed = true, T_feed = 298.15, P_feed = Plow, F_feed = 1, z_feed = {1}) "Methane feed" annotation(
      Placement(transformation(origin = {-300, 60}, extent = {{-10, -10}, {10, 10}})));
    MS S2(Nc = Nc, C = C, Pg = Plow) "Feed and recycle to the compressor" annotation(
      Placement(transformation(origin = {-210, 60}, extent = {{-10, -10}, {10, 10}})));
    MS S3(Nc = Nc, C = C, Pg = Phigh) "Compressed gas" annotation(
      Placement(transformation(origin = {-130, 60}, extent = {{-10, -10}, {10, 10}})));
    MS S4(Nc = Nc, C = C, Pg = Phigh) "Cooled gas to REG_I" annotation(
      Placement(transformation(origin = {-50, 60}, extent = {{-10, -10}, {10, 10}})));
    MS S5(Nc = Nc, C = C, Pg = Phigh) "Gas from REG_I" annotation(
      Placement(transformation(origin = {30, 60}, extent = {{-10, -10}, {10, 10}})));
    MS S6(Nc = Nc, C = C, Pg = Phigh) "Gas to REG_II" annotation(
      Placement(transformation(origin = {110, 60}, extent = {{-10, -10}, {10, 10}})));
    MS S7(Nc = Nc, C = C, Pg = Phigh) "Cold gas to the throttle valve" annotation(
      Placement(transformation(origin = {190, 60}, extent = {{-10, -10}, {10, 10}})));
    MS S8(Nc = Nc, C = C, Pg = Plow) "Throttled methane, partly liquid" annotation(
      Placement(transformation(origin = {270, 60}, extent = {{-10, -10}, {10, 10}})));
    MS S9(Nc = Nc, C = C, Pg = Plow) "Liquid methane product" annotation(
      Placement(transformation(origin = {380, 44}, extent = {{-10, -10}, {10, 10}})));
    MS S10(Nc = Nc, C = C, Pg = Plow) "Vapour of the separator" annotation(
      Placement(transformation(origin = {350, -50}, extent = {{10, -10}, {-10, 10}})));
    MS S11(Nc = Nc, C = C, Pg = Phigh) "Gas to the expander" annotation(
      Placement(transformation(origin = {110, -130}, extent = {{-10, -10}, {10, 10}})));
    MS S12(Nc = Nc, C = C, Pg = Plow) "Gas from the expander" annotation(
      Placement(transformation(origin = {210, -130}, extent = {{-10, -10}, {10, 10}})));
    MS S13(Nc = Nc, C = C, Pg = Plow) "Cold low-pressure gas to REG_II" annotation(
      Placement(transformation(origin = {200, -50}, extent = {{10, -10}, {-10, 10}})));
    MS S14(Nc = Nc, C = C, Pg = Plow) "Low-pressure gas from REG_II to REG_I" annotation(
      Placement(transformation(origin = {80, 130}, extent = {{10, -10}, {-10, 10}})));
    MS S15(Nc = Nc, C = C, Pg = Plow) "Recycle to the compressor" annotation(
      Placement(transformation(origin = {-110, -50}, extent = {{10, -10}, {-10, 10}})));
    //=====================================================================
    //Unit operations
    OMChemSim.UnitOperations.Mixer MIX_002(Nc = Nc, C = C, NI = 2, Pg = Plow) "Mixes the feed and the recycle" annotation(
      Placement(transformation(origin = {-250, 60}, extent = {{-10, -10}, {10, 10}})));
    Compressor COMPRESSOR(Nc = Nc, C = C, Eff = 0.75, Spec = OMChemSim.Types.PressureChangerSpec.OutletPressure, Pout_spec = Phigh, Pg = Phigh) "Compressor to the high pressure" annotation(
      Placement(transformation(origin = {-170, 60}, extent = {{-10, -10}, {10, 10}})));
    OMChemSim.UnitOperations.Cooler COOLER(Nc = Nc, C = C, Eff = 1, Pdel = 0, Spec = OMChemSim.Types.ThermalSpec.OutletTemperature, Tout_spec = 300, Pg = Phigh) "Cooler to 300 K" annotation(
      Placement(transformation(origin = {-90, 60}, extent = {{-10, -10}, {10, 10}})));
    OMChemSim.UnitOperations.HeatExchanger REG_I(Nc = Nc, C = C, redeclare model State = StateSRK, Pg = Phigh) "First regenerator: U = 50 W/(m2.K), A = 5 m2" annotation(
      Placement(transformation(origin = {-10, 60}, extent = {{-10, -10}, {10, 10}})));
    OMChemSim.UnitOperations.Splitter SPLT_014(Nc = Nc, C = C, No = 2, Pg = Phigh) "To the throttle valve and to the expander" annotation(
      Placement(transformation(origin = {70, 60}, extent = {{-10, -10}, {10, 10}})));
    OMChemSim.UnitOperations.HeatExchanger REG_II(Nc = Nc, C = C, redeclare model State = StateSRK, Pg = Phigh) "Second regenerator: hot outlet at Tthrottle, A = 10 m2" annotation(
      Placement(transformation(origin = {150, 60}, extent = {{-10, 10}, {10, -10}})));
    OMChemSim.UnitOperations.Valve VALV_021(Nc = Nc, C = C, Spec = OMChemSim.Types.ValveSpec.OutletPressure, Pout_spec = Plow, Pg = Plow) "Throttle valve" annotation(
      Placement(transformation(origin = {230, 60}, extent = {{-10, -10}, {10, 10}})));
    Separator SEPARATOR(Nc = Nc, C = C, Pg = Plow) "Separates liquid and vapour" annotation(
      Placement(transformation(origin = {310, 60}, extent = {{-10, -20}, {10, 20}})));
    Expander EXPANDER(Nc = Nc, C = C, Eff = 0.75, Spec = OMChemSim.Types.PressureChangerSpec.OutletPressure, Pout_spec = Plow, Pg = Plow) "Expander to the low pressure" annotation(
      Placement(transformation(origin = {160, -130}, extent = {{-10, -10}, {10, 10}})));
    OMChemSim.UnitOperations.Mixer MIX_029(Nc = Nc, C = C, NI = 2, Pg = Plow) "Mixes the expanded gas and the vapour of the separator" annotation(
      Placement(transformation(origin = {250, -50}, extent = {{10, -10}, {-10, 10}})));
    //=====================================================================
    //Energy streams
    OMChemSim.Streams.EnergyStream ESTR_006 "Compressor power" annotation(
      Placement(transformation(origin = {-200, 10}, extent = {{-10, -10}, {10, 10}})));
    OMChemSim.Streams.EnergyStream ESTR_009 "Cooler duty" annotation(
      Placement(transformation(origin = {-60, 10}, extent = {{-10, -10}, {10, 10}})));
    OMChemSim.Streams.EnergyStream ESTR_028 "Expander power" annotation(
      Placement(transformation(origin = {190, -170}, extent = {{-10, -10}, {10, 10}})));
    //=====================================================================
    //Results
    Real yL(unit = "1") "Fraction of the compressed gas (S4) that is liquefied";
    Real Wnet(unit = "kW") "Net power: compressor less expander";
  equation
    yL = S9.F_p[1] / S4.F_p[1];
    Wnet = (COMPRESSOR.Q + EXPANDER.Q) / 1000;
    //Two values for each heat exchanger
    REG_I.U = 50;
    REG_I.A = 5;
    REG_II.Thout = Tthrottle;
    REG_II.A = 10;
    //Split between the throttle valve and the expander
    SPLT_014.SpecVal_s = {SplitRatio, 1 - SplitRatio};
    connect(S1.Out, MIX_002.In[1]) annotation(
      Line(points = {{-290, 60}, {-260, 60}}, color = {0, 70, 70}));
    connect(S15.Out, MIX_002.In[2]) annotation(
      Line(points = {{-120, -50}, {-272, -50}, {-272, 60}, {-260, 60}}, color = {0, 70, 70}));
    connect(MIX_002.Out, S2.In) annotation(
      Line(points = {{-240, 60}, {-220, 60}}, color = {0, 70, 70}));
    connect(S2.Out, COMPRESSOR.In) annotation(
      Line(points = {{-200, 60}, {-180, 60}}, color = {0, 70, 70}));
    connect(COMPRESSOR.Out, S3.In) annotation(
      Line(points = {{-160, 60}, {-140, 60}}, color = {0, 70, 70}));
    connect(S3.Out, COOLER.In) annotation(
      Line(points = {{-120, 60}, {-100, 60}}, color = {0, 70, 70}));
    connect(COOLER.Out, S4.In) annotation(
      Line(points = {{-80, 60}, {-60, 60}}, color = {0, 70, 70}));
    connect(S4.Out, REG_I.In_Hot) annotation(
      Line(points = {{-40, 60}, {-20, 60}}, color = {0, 70, 70}));
    connect(REG_I.Out_Hot, S5.In) annotation(
      Line(points = {{0, 60}, {20, 60}}, color = {0, 70, 70}));
    connect(S5.Out, SPLT_014.In) annotation(
      Line(points = {{40, 60}, {60, 60}}, color = {0, 70, 70}));
    connect(SPLT_014.Out[1], S6.In) annotation(
      Line(points = {{80, 60}, {100, 60}}, color = {0, 70, 70}));
    connect(SPLT_014.Out[2], S11.In) annotation(
      Line(points = {{80, 60}, {90, 60}, {90, -130}, {100, -130}}, color = {0, 70, 70}));
    connect(S6.Out, REG_II.In_Hot) annotation(
      Line(points = {{120, 60}, {140, 60}}, color = {0, 70, 70}));
    connect(REG_II.Out_Hot, S7.In) annotation(
      Line(points = {{160, 60}, {180, 60}}, color = {0, 70, 70}));
    connect(S7.Out, VALV_021.In) annotation(
      Line(points = {{200, 60}, {220, 60}}, color = {0, 70, 70}));
    connect(VALV_021.Out, S8.In) annotation(
      Line(points = {{240, 60}, {260, 60}}, color = {0, 70, 70}));
    connect(S8.Out, SEPARATOR.In) annotation(
      Line(points = {{280, 60}, {300, 60}}, color = {0, 70, 70}));
    connect(SEPARATOR.Out1, S10.In) annotation(
      Line(points = {{320, 68}, {410, 68}, {410, -50}, {360, -50}}, color = {0, 70, 70}));
    connect(SEPARATOR.Out2, S9.In) annotation(
      Line(points = {{320, 52}, {340, 52}, {340, 44}, {370, 44}}, color = {0, 70, 70}));
    connect(S11.Out, EXPANDER.In) annotation(
      Line(points = {{120, -130}, {150, -130}}, color = {0, 70, 70}));
    connect(EXPANDER.Out, S12.In) annotation(
      Line(points = {{170, -130}, {200, -130}}, color = {0, 70, 70}));
    connect(S12.Out, MIX_029.In[1]) annotation(
      Line(points = {{220, -130}, {290, -130}, {290, -50}, {260, -50}}, color = {0, 70, 70}));
    connect(S10.Out, MIX_029.In[2]) annotation(
      Line(points = {{340, -50}, {260, -50}}, color = {0, 70, 70}));
    connect(MIX_029.Out, S13.In) annotation(
      Line(points = {{240, -50}, {210, -50}}, color = {0, 70, 70}));
    connect(S13.Out, REG_II.In_Cold) annotation(
      Line(points = {{190, -50}, {150, -50}, {150, 50}}, color = {0, 70, 70}));
    connect(REG_II.Out_Cold, S14.In) annotation(
      Line(points = {{150, 70}, {150, 130}, {90, 130}}, color = {0, 70, 70}));
    connect(S14.Out, REG_I.In_Cold) annotation(
      Line(points = {{70, 130}, {-10, 130}, {-10, 70}}, color = {0, 70, 70}));
    connect(REG_I.Out_Cold, S15.In) annotation(
      Line(points = {{-10, 50}, {-10, -50}, {-100, -50}}, color = {0, 70, 70}));
    connect(ESTR_006.Out, COMPRESSOR.En) annotation(
      Line(points = {{-190, 10}, {-170, 10}, {-170, 53}}, color = {255, 0, 0}));
    connect(COOLER.En, ESTR_009.In) annotation(
      Line(points = {{-80, 50}, {-80, 10}, {-70, 10}}, color = {255, 0, 0}));
    connect(EXPANDER.En, ESTR_028.In) annotation(
      Line(points = {{160, -137}, {160, -170}, {180, -170}}, color = {255, 0, 0}));
    annotation(
      Diagram(coordinateSystem(extent = {{-330, -200}, {430, 160}})),
      experiment(StartTime = 0, StopTime = 1, Tolerance = 1e-06, Interval = 1),
      Documentation(info = "<html>
<p>The <b>Claude process</b> liquefies methane by combining three steps: isobaric cooling, throttling, and an expansion that delivers work. The feed is mixed with the recycled gas, compressed and cooled to 300 K. It is then cooled further by the cold low-pressure gas in two regenerators. Between them, part of the gas is taken out and expanded. The rest is throttled and partly liquefies.</p>
<p><b>Property package:</b> Soave-Redlich-Kwong<br><b>Feed (S1):</b> 1 mol/s of methane at 298.15 K and 101325 Pa<br><b>High pressure:</b> 60.795 bar<br><b>Compressor and expander:</b> adiabatic, efficiency 0.75<br><b>REG_I:</b> U = 50 W/(m2.K), A = 5 m2<br><b>REG_II:</b> hot outlet at <b>Tthrottle</b>, A = 10 m2</p>
<p>The recycles are closed by direct connections and all equations are solved together: no recycle block is needed.</p>
<p><b>Pure compound:</b> methane boils at one temperature, so pressure and temperature do not tell how much of it is vapour. This is the state after the throttle valve, in the separator and at the ideal end point of the expander. The library finds the vapour fraction there from the enthalpy or entropy. The separator has to work at the conditions of its feed (BTdef and BPdef false).</p>
<p><b>Result, compared with the same flowsheet in DWSIM:</b></p>
<table border=\"1\" cellspacing=\"0\" cellpadding=\"4\">
<tr><th></th><th>OMChemSim</th><th>DWSIM</th></tr>
<tr><td>Fraction of the compressed gas that is liquefied (yL)</td><td>0.1168</td><td>0.1156</td></tr>
<tr><td>Compressed gas S4, mol/s</td><td>8.559</td><td>8.891</td></tr>
<tr><td>Liquid methane S9, mol/s</td><td>1.000</td><td>1.028</td></tr>
<tr><td>Compressor power, kW</td><td>178.1</td><td>181.6</td></tr>
<tr><td>Expander power, kW</td><td>8.94</td><td>9.44</td></tr>
</table>
<p>In the steady state the liquid product must be equal to the feed. The recycles in the DWSIM file are converged only to within its tolerance, which explains most of the difference in the flows.</p>
<p><b>Studies:</b> change <b>Tthrottle</b> or <b>SplitRatio</b>. A lower temperature before the valve, or more gas to the valve, liquefies a larger fraction. The regenerators set the limit: with SplitRatio = 0.75 the lowest Tthrottle is about 197.3 K, and with Tthrottle = 198.5 K the highest SplitRatio is about 0.80. Beyond it the simulation stops with the message that the temperatures cross.</p>
</html>"));
  end Flowsheet;

end Claude_Cycle;
