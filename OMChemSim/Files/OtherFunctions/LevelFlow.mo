within OMChemSim.Files.OtherFunctions;

function LevelFlow "Volumetric flow out of a vessel from its liquid level"
  extends Modelica.Icons.Function;
  input Real Level(unit = "m") "Liquid level above the outlet";
  input Real Coef(unit = "m2.5/s") "Volumetric flow at a level of 1 m";
  output Real Fv(unit = "m3/s") "Volumetric flow: Coef * sqrt(Level)";
protected
  constant Real small(unit = "m") = 1e-4 "Below about this level the flow is proportional to the level";
algorithm
//sqrt has an infinite slope at 0: close to an empty vessel the flow becomes linear (relative error below 3e-5 from 1 cm upwards)
  Fv := Coef * Level / (Level ^ 2 + small ^ 2) ^ 0.25;
  annotation(
    smoothOrder = 2,
    Documentation(info = "<html><head></head><body><p>Flow through an opening at the bottom of a vessel (Torricelli): proportional to the square root of the level. For an opening with the area A and the discharge coefficient Cd, <code>Coef = Cd A sqrt(2 g)</code>.</p><p>Below a level of about 0.1 mm the flow is proportional to the level, so that a vessel can run empty without a numerical error.</p></body></html>"));
end LevelFlow;
