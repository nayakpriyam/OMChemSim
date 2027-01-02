.. _liquid-diagrams:

Liquid-Liquid Diagrams
======================

Some liquids do not mix completely, such as water and an organic solvent. Two diagrams show when they form two liquids, and how much of
each component these liquids contain. Use them to check the parameters of a :ref:`property package <property-packages>`, to find the
conditions of a :ref:`decanter <tanks>`, or to choose a solvent for an extraction.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Model
     - Diagram
   * - ``Solubility``
     - Mutual solubility of two components against the temperature
   * - ``Triangle``
     - Two liquids of three components at one temperature, with tie lines

Both are in ``OMChemSim.LiquidLiquidDiagrams``. They work with NRTL, UNIQUAC, UNIFAC, Peng-Robinson (1976 and 1978) and
Soave-Redlich-Kwong. The package ``OMChemSim.LiquidLiquidDiagrams.Examples`` has an example of each, ``ButanolWater`` and
``AcetoneWaterBenzene``, that can be simulated directly.

.. note::

   The interaction parameters in the tables of the library are fitted to vapour-liquid data. Solubilities calculated with them can be far
   from the measured ones, and a mixture can even seem to form three liquids. Use parameters fitted to liquid-liquid data if you have
   them, as in the examples below.

Mutual solubility of two components
-----------------------------------

This example calculates the curve of 1-butanol and water with NRTL. The parameters are fitted to the measured solubilities at 298.2 K, as
in the example of the :ref:`decanter <tanks>`.

1. Create this model:

   .. code-block:: modelica

      model ButanolWater
        import data = OMChemSim.Files.ChemsepDatabase;
        parameter data.Onebutanol but;
        parameter data.Water wat;
        extends OMChemSim.LiquidLiquidDiagrams.Solubility(
          C = {but, wat}, Tmin = 273.15, Tmax = 400,
          redeclare model Liquids =
            OMChemSim.Files.Models.TwoLiquids.NRTL(
              A_cc = {{0, 345.11}, {2142.56, 0}},
              alpha_cc = {{0, 0.4}, {0.4, 0}}));
      end ButanolWater;

2. Click on **Simulate**.

3. In the **Plotting** perspective, click on **New Array Parametric Plot Window**.

4. In the **Variables Browser**, plot the first curve: hold the Shift key and tick ``x1poor`` for the horizontal axis. Release the key
   and tick ``T`` for the vertical axis.

5. Plot the second curve in the same way: hold the Shift key and tick ``x1rich``, then tick ``T`` without it.

The diagram should look like this:

.. image:: ../images/solubility-butanol-water.png
   :alt: Mole fractions of 1-butanol in the two liquids between 273 K and 400 K
   :width: 600px

Between the curves, the mixture forms two liquids, and the curves give their compositions. At 298.2 K these are 0.0191 and 0.488, the
values that the parameters are fitted to.

The further the temperature is from 298.2 K, the less accurate is the curve, because the parameters do not change with the temperature.
The `recommended solubility of 1-butanol in water <https://srdata.nist.gov/solubility/IUPAC/SDS-15/SDS-15.pdf>`_ falls from 10.4 mass
percent at 273 K to 6.6 at 313 K. The calculated one rises from 4.7 to 9.5.

The results are arrays, with one element for each temperature:

.. list-table::
   :header-rows: 1
   :widths: 26 74

   * - Variable
     - Meaning
   * - ``T``
     - Temperature, K
   * - ``x1poor``, ``x1rich``
     - Mole fraction of the first component in the liquid that holds less of it, and in the one that holds more
   * - ``w1poor``, ``w1rich``
     - The same as mass fractions
   * - ``critical``
     - Whether the curve begins or ends at a critical temperature, where both liquids become one
   * - ``Tboil``
     - Temperature above which the two liquids boil at the pressure ``P``; 0 if they do not

A warning also tells the boiling temperature. Here it is 366.4 K at 101325 Pa, so the part above it needs a higher pressure.

If the liquids become one between ``Tmin`` and ``Tmax``, the two curves meet at this critical temperature. If the components mix
completely at all temperatures, there is no curve, and the simulation stops with a message.

Triangle diagram of three components
------------------------------------

This example shows how acetone distributes between water and benzene at 298.15 K, with the parameters of the example
``ExtractionStage`` of the decanter.

1. Create this model. The first component of ``C`` is at the top of the triangle, the second on the left and the third on the right:

   .. code-block:: modelica

      model AcetoneWaterBenzene
        import data = OMChemSim.Files.ChemsepDatabase;
        parameter data.Acetone ace;
        parameter data.Water wat;
        parameter data.Benzene benz;
        extends OMChemSim.LiquidLiquidDiagrams.Triangle(
          C = {ace, wat, benz}, T = 298.15,
          redeclare model Liquids =
            OMChemSim.Files.Models.TwoLiquids.NRTL(
              A_cc = {{0, 814.1435, -396.4935},
                      {1324.9767, 0, 3562.82},
                      {886.5703, 2405.56, 0}},
              alpha_cc = {{0, 0.5663, 0.2971},
                          {0.5663, 0, 0.2},
                          {0.2971, 0.2, 0}}));
      end AcetoneWaterBenzene;

2. Click on **Simulate**.

3. In the **Plotting** perspective, click on **New Array Parametric Plot Window**. Plot these three pairs, each with the Shift key held for
   the first variable: ``Xframe`` and ``Yframe`` (triangle), ``Xcurve`` and ``Ycurve`` (curve), ``Xties`` and ``Yties`` (tie lines).

The diagram should look like this. The names of the components are added here:

.. image:: ../images/triangle-acetone-water-benzene.png
   :alt: Triangle diagram of acetone, water and benzene with the curve of the two liquids, tie lines and the plait point
   :width: 600px

Below the curve, the mixture forms two liquids. Each tie line connects two liquids in equilibrium. At the **plait point** both liquids are
equal, and above the curve there is only one.

The compositions are in the arrays ``xa`` and ``xb``: the same row in both gives the mole fractions of two liquids in equilibrium.
``N`` is the number of rows, and ``Nties`` the number of tie lines that are drawn.

Please note:

- If a second pair of the components forms two liquids too, the area can reach from one side of the triangle to another. It then has no
  plait point, and ``plait`` is 0 (false).
- The diagram shows one area with two liquids. A warning tells if another pair has an area of its own. To see it, choose the pair in
  ``start``.
- Three liquids are not calculated. A warning tells if they form, because the diagram is then not valid.
- If no two of the components form two liquids, the simulation stops with a message.
- The simulation can take some seconds, because there are many points close to the plait point.
