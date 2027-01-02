within OMChemSim.Files.Icons;

model ExtractionColumn "Basic graphical representation of Extraction Column"

annotation(
    Icon(coordinateSystem(extent = {{-250, -450}, {250, 450}}, initialScale = 0.1), graphics = {Line(points = {{-90, 400}, {-90, -400}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{90, 400}, {90, -400}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-90, 400}, {-30, 440}, {30, 440}, {90, 400}}, color = {0, 70, 70}, thickness = 0.3, smooth = Smooth.Bezier), Line(rotation = 180, points = {{-90, 400}, {-30, 440}, {30, 440}, {90, 400}}, color = {0, 70, 70}, thickness = 0.3, smooth = Smooth.Bezier), Line(points = {{-250, 300}, {-90, 300}}, color = {0, 70, 70}, thickness = 0.3), Line(rotation = 180, points = {{-250, 300}, {-90, 300}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{90, 300}, {250, 300}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-250, -300}, {-90, -300}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-90, 200}, {90, 200}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-90, 70}, {90, 70}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-90, -70}, {90, -70}}, color = {0, 70, 70}, thickness = 0.3), Line(points = {{-90, -200}, {90, -200}}, color = {0, 70, 70}, thickness = 0.3), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{-64, 164}, {-36, 136}}), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{-14, 129}, {14, 101}}), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{36, 164}, {64, 136}}), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{-64, 29}, {-36, 1}}), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{-14, -6}, {14, -34}}), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{36, 29}, {64, 1}}), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{-64, -106}, {-36, -134}}), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{-14, -141}, {14, -169}}), Ellipse(lineColor = {0, 70, 70}, lineThickness = 0.3, extent = {{36, -106}, {64, -134}}), Text(extent = {{-500, -460}, {500, -520}}, textString = "%name", fontSize = 10)}),
    Diagram(coordinateSystem(extent = {{-250, -450}, {250, 450}})),
    __OpenModelica_commandLineOptions = "",
  Documentation(info = "<html>
<p>
Model that has only basic icon for extraction column unit operation (No declarations and no equations).
</p>
</html>"));
end ExtractionColumn;
