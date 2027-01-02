within OMChemSim.Files.OtherFunctions;

function PurePhase "Relation between the phase position of a pure compound and its pressure and boiling pressure; 0 if it is fulfilled"
  extends Modelica.Icons.Function;
  input Real phase "Phase position: below 0 liquid, 0 to 1 boiling (then it is the vapour mole fraction), above 1 vapour";
  input Real P(unit = "Pa") "Pressure";
  input Real Pbubl(unit = "Pa") "Boiling pressure at the temperature of the compound";
  input Boolean retrograde "true: above the critical temperature";
  output Real f;
protected
  Real b "Logarithm of the pressure ratio: above 0 liquid, 0 boiling, below 0 vapour. It is nearly linear in the temperature";
algorithm
  if retrograde then
    f := phase - 2;
  else
//A stream within 1e-7 below the boiling pressure counts as liquid, as in the other streams. The tiny slope while boiling is
//for streams with a given temperature: each temperature then has one phase position. It is less than the 1e-7 by which
//FeedVapourFraction sets a saturated vapour apart from that liquid
    b := log(max(P, 1e-60) / max(Pbubl, 1e-60)) + 1e-7;
    f := b - (if phase < 0 then -phase elseif phase <= 1 then -4e-8 * phase else -4e-8 - (phase - 1));
  end if;
//Not inlined: OpenModelica would solve the logarithm for a pressure, and the solver would then work on rounding errors in Pa
  annotation(
    Inline = false,
    Documentation(info = "<html><head></head><body><p>A pure compound boils at one temperature, so its temperature and pressure do not tell how much of it is vapour. Streams and flashes of a pure compound therefore have a variable <code>phase</code> that runs through liquid, boiling and vapour. While the compound boils, this relation sets its pressure to the boiling pressure, which gives the temperature, and <code>phase</code> is free to follow from the enthalpy or entropy. For a liquid or a vapour, <code>phase</code> follows from the pressure ratio, and the temperature from the enthalpy or entropy.</p></body></html>"));
end PurePhase;
