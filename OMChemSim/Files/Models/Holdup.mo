within OMChemSim.Files.Models;

partial model Holdup "Material and energy held in a unit, in steady state (default) or dynamic"
  parameter Integer Nc(start = 2) "Number of components";
  parameter OMChemSim.Types.Dynamics Dynamics = OMChemSim.Types.Dynamics.SteadyState "Steady state, or dynamic with a holdup" annotation(
    Evaluate = true,
    Dialog(tab = "Dynamics"));
  parameter OMChemSim.Types.InitialState InitialState = OMChemSim.Types.InitialState.SteadyState "Start from the steady state or from given values" annotation(
    Evaluate = true,
    Dialog(tab = "Dynamics", group = "Start", enable = Dynamics == OMChemSim.Types.Dynamics.Dynamic));
  Real M_c[Nc](each unit = "mol", each nominal = 1e4) "Holdup of each component (0 in steady state)";
  Real M(unit = "mol", start = 1e4, nominal = 1e4) "Total holdup (0 in steady state)";
  Real E(unit = "J", nominal = 1e8) "Energy of the holdup (0 in steady state)";
  Real Macc_c[Nc](each unit = "mol/s") "Accumulation of each component: in - out + formed by reaction";
  Real Macc(unit = "mol/s") "Total accumulation";
  Real Eacc(unit = "W") "Accumulation of energy: in - out + heat added";
protected
  final parameter Boolean IsDynamic = Dynamics == OMChemSim.Types.Dynamics.Dynamic annotation(Evaluate = true);
initial equation
  if IsDynamic and InitialState == OMChemSim.Types.InitialState.SteadyState then
    for i in 1:Nc loop
      der(M_c[i]) = 0;
    end for;
    der(E) = 0;
  end if;
equation
//The unit gives Macc_c, Macc and Eacc with its balances; the same balances hold in steady state, where they are 0
  if IsDynamic then
    for i in 1:Nc loop
      der(M_c[i]) = Macc_c[i];
    end for;
    der(E) = Eacc;
    M = sum(M_c);
  else
    for i in 1:Nc loop
      Macc_c[i] = 0;
      M_c[i] = 0;
    end for;
    Macc = 0;
    Eacc = 0;
    M = 0;
    E = 0;
  end if;
  annotation(
    Documentation(info = "<html><head></head><body><p>Common part of all units that can be dynamic: the option <b>Dynamics</b>, the start of the calculation, and the change of the holdup with time. In steady state, the default, the accumulations are 0.</p>
<p>A unit that extends this model writes each balance once, with the accumulation in it. This balance then holds in both cases:</p>
<pre>Fout = sum(Fin_s) - Macc;
xout_c[i] * Fout = sum(xin_sc[:, i] .* Fin_s) - Macc_c[i];
Hout * Fout = sum(Hin_s .* Fin_s) + Q - Eacc;</pre>
<p>For a dynamic calculation the unit also relates M_c and E to its state. <a href=\"modelica://OMChemSim.Files.Models.LiquidHoldup\">LiquidHoldup</a> does this for a vessel with one liquid phase.</p>
<p>Energy E: for a liquid at constant pressure it is the enthalpy. For a closed vessel of constant volume it is the internal energy, M H - P V.</p></body></html>"));
end Holdup;
