within OMChemSim.Files.Models;

partial model LiquidHoldup "Well-mixed liquid in a vessel: composition, enthalpy, level and outlet flow"
  extends OMChemSim.Files.Models.Holdup;
  parameter OMChemSim.Files.ChemsepDatabase.GeneralProperties C[Nc] "Component instances array";
  parameter Real Volume(unit = "m3") = 2 "Volume of the vessel" annotation(
    Dialog(tab = "Dynamics", group = "Vessel", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic));
  parameter Real Height(unit = "m") = 2 "Height of the vessel; its cross-section is Volume/Height" annotation(
    Dialog(tab = "Dynamics", group = "Vessel", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic));
  parameter OMChemSim.Types.LevelSpec LevelSpec = OMChemSim.Types.LevelSpec.OutletCoefficient "What fixes the outlet flow" annotation(
    Evaluate = true,
    Dialog(tab = "Dynamics", group = "Outlet flow", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic));
  parameter Real OutletCoef(unit = "m2.5/s") = 0.01 "Volumetric outlet flow at a level of 1 m" annotation(
    Dialog(tab = "Dynamics", group = "Outlet flow", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic and LevelSpec == OMChemSim.Types.LevelSpec.OutletCoefficient));
  parameter Real Level_spec(unit = "m") = Height / 2 "Fixed level" annotation(
    Dialog(tab = "Dynamics", group = "Outlet flow", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic and LevelSpec == OMChemSim.Types.LevelSpec.FixedLevel));
  parameter Real Level_start(unit = "m") = Height / 2 "Level at the start" annotation(
    Dialog(tab = "Dynamics", group = "Start", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic and InitialState == OMChemSim.Types.InitialState.GivenValues and LevelSpec <> OMChemSim.Types.LevelSpec.FixedLevel));
  parameter Real T_start(unit = "K") = 298.15 "Temperature at the start" annotation(
    Dialog(tab = "Dynamics", group = "Start", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic and InitialState == OMChemSim.Types.InitialState.GivenValues));
  parameter Real x_start[Nc](each unit = "1") = fill(1 / Nc, Nc) "Mole fractions at the start, in the order of C; they must add up to 1" annotation(
    Dialog(tab = "Dynamics", group = "Start", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic and InitialState == OMChemSim.Types.InitialState.GivenValues));
//Given by the unit: the state of the liquid, which is that of the outlet because the vessel is well mixed
  Real Thold(unit = "K") "Temperature of the liquid";
  Real Hhold(unit = "kJ/kmol") "Molar enthalpy of the liquid";
  Real xhold_c[Nc](each unit = "1") "Mole fractions of the liquid";
  Real xvaphold(unit = "1") "Vapour fraction of the contents; must be 0";
  Real Fhold(unit = "mol/s") "Molar flow of the outlet";
  Real Vliq(unit = "m3") "Liquid volume (0 in steady state)";
  Real Level(unit = "m", start = Height / 2) "Liquid level (0 in steady state)";
protected
  constant Real tauLevel(unit = "s") = 1 "Time constant of a fixed level";
  Real vliq_c[Nc](each unit = "m3/mol") "Molar volume of each pure liquid";
initial equation
  if IsDynamic and InitialState == OMChemSim.Types.InitialState.GivenValues then
    for i in 1:Nc - 1 loop
      xhold_c[i] = x_start[i] / sum(x_start);
    end for;
    Thold = T_start;
    Level = if LevelSpec == OMChemSim.Types.LevelSpec.FixedLevel then Level_spec else Level_start;
  end if;
equation
  if IsDynamic then
    assert(Volume > 0 and Height > 0, "Liquid holdup: the Volume and the Height of the vessel must be greater than 0.");
    assert(InitialState == OMChemSim.Types.InitialState.SteadyState or min(x_start) >= 0 and abs(sum(x_start) - 1) < 1.5e-4, "Liquid holdup: the mole fractions x_start must not be negative and must add up to 1; they add up to " + String(sum(x_start)) + ".");
    assert(InitialState == OMChemSim.Types.InitialState.SteadyState or LevelSpec == OMChemSim.Types.LevelSpec.FixedLevel or Level_start > 0 and Level_start <= Height, "Liquid holdup: Level_start = " + String(Level_start) + " m must be greater than 0 and not above the Height of the vessel, " + String(Height) + " m.");
    assert(LevelSpec <> OMChemSim.Types.LevelSpec.FixedLevel or Level_spec > 0 and Level_spec <= Height, "Liquid holdup: Level_spec = " + String(Level_spec) + " m must be greater than 0 and not above the Height of the vessel, " + String(Height) + " m.");
    assert(Level <= Height * (1 + 1e-6), "Liquid holdup: the vessel overflows, the level has reached its Height of " + String(Height) + " m. Use a larger vessel, a larger OutletCoef or a smaller feed.");
    assert(xvaphold < 1e-3, "Liquid holdup: the contents start to boil (vapour fraction " + String(xvaphold) + "). This holdup is for a liquid only.");
    for i in 1:Nc loop
      M_c[i] = M * xhold_c[i];
    end for;
    E = M * Hhold;
    for i in 1:Nc loop
      vliq_c[i] = 1 / OMChemSim.Files.ThermodynamicFunctions.LiquidDensity(C[i].LiqDen, C[i].Tc, Thold);
    end for;
    Vliq = sum(M_c[i] * vliq_c[i] for i in 1:Nc);
    Level = Vliq * Height / Volume;
    if LevelSpec == OMChemSim.Types.LevelSpec.OutletCoefficient then
      Fhold * Vliq = M * OMChemSim.Files.OtherFunctions.LevelFlow(Level, OutletCoef);
    elseif LevelSpec == OMChemSim.Types.LevelSpec.FixedLevel then
//Not the equation Level = Level_spec: it would make the component holdups depend on each other, and OpenModelica 1.27
//does not solve that (it ends "successfully" without results). This gives the flow directly: what comes in goes out by volume,
//and a deviation, such as by thermal expansion, decays within tauLevel
      sum(Macc_c[i] * vliq_c[i] for i in 1:Nc) = (Level_spec * Volume / Height - Vliq) / tauLevel;
    end if;
  else
    vliq_c = zeros(Nc);
    Vliq = 0;
    Level = 0;
  end if;
  annotation(
    Documentation(info = "<html><head></head><body><p><a href=\"modelica://OMChemSim.Files.Models.Holdup\">Holdup</a> of a well-mixed liquid in a vessel with vertical walls, at constant pressure. The unit that extends it gives the state of the liquid (Thold, Hhold, xhold_c, xvaphold) and the outlet flow Fhold, which are all those of its outlet stream.</p>
<p>The outlet flow is chosen with <b>LevelSpec</b>:</p><ul><li><b>OutletCoefficient</b>: from the level, Fv = OutletCoef sqrt(Level), in m<sup>3</sup>/s</li><li><b>FixedLevel</b>: the flow that keeps the level at Level_spec. When the liquid expands or shrinks, the level can differ from it by a fraction of a millimetre</li><li><b>Equation</b>: one equation for the flow in the model, for example from a level controller</li></ul>
<p>The liquid volume is the sum of the volumes of the pure liquids (ideal mixing). The calculation stops with a message when the vessel overflows or when its contents start to boil.</p></body></html>"));
end LiquidHoldup;
