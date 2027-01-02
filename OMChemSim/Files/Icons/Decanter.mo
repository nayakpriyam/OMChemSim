within OMChemSim.Files.Icons;

model Decanter "Basic graphical representation of Decanter"
  annotation(
    Icon(graphics = {Line(points = {{-70, 50}, {70, 50}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-70, -50}, {70, -50}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-70, 50}, {-88, 44}, {-100, 22}, {-100, -22}, {-88, -44}, {-70, -50}}, color = {0, 70, 70}, thickness = 0.3, smooth = Smooth.Bezier), Line(points = {{70, 50}, {88, 44}, {100, 22}, {100, -22}, {88, -44}, {70, -50}}, color = {0, 70, 70}, thickness = 0.3, smooth = Smooth.Bezier), Line(points = {{-70, 50}, {-70, -50}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{70, 50}, {70, -50}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-70, 0}, {70, 0}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-50, -18}, {-20, -18}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{0, -18}, {30, -18}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-25, -32}, {5, -32}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{25, -32}, {55, -32}}, color = {0, 70, 70}, thickness = 0.3), Text(extent = {{-500, -80}, {500, -130}}, textString = "%name", fontSize = 10)}),
    Documentation(info = "<html>
<p>
Model that has only basic icon for decanter unit operation (No declarations and no equations).
</p>
</html>"));
end Decanter;
