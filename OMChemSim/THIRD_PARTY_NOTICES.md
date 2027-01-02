# Third-party data in OMChemSim

OMChemSim is released under the BSD 3-Clause License (see `LICENSE`). It contains data from the sources below. The data keep their own license.

## ChemSep pure component data

- **Source:** the pure component data files of ChemSep (`chemsep1.xml` and `chemsep2.xml`), https://www.chemsep.org
- **Copyright:** Copyright (c) Harry Kooijman and Ross Taylor
- **License:** Artistic License 2.0, see `Resources/Licenses/Artistic-2.0.txt`
- **In OMChemSim:** the component models in `Files/ChemsepDatabase`

This is a modified version of the data. It is not made or supported by the authors of ChemSep. You may copy, change and redistribute it under the Artistic License 2.0. It differs from the original as follows:

- The data are converted from XML to Modelica. Every component is a separate model.
- The values of these components are corrected:

| Component | Changed value |
|---|---|
| `Carbontetrachloride` | Chao-Seader acentric factor |
| `Diisopropylamine` | Critical volume |
| `Heptadecanal`, `Nonadecanal`, `Pentadecanal` | Vapour pressure and liquid density |
| `OneOneOneThreeThreeThreeHexafluoropropane` (R236fa) | Acentric factor and normal boiling point |
| `Trifluoromethane` (R23) | Vapour pressure |
| `TwoThreeThreeThreeTetrafluoroPropene` (R1234yf) | Liquid density |
| `Water` | Upper temperature limit of the liquid heat capacity |

## Binary interaction parameters

These tables are in `Files/ThermodynamicFunctions`. The help page of each one describes its data and names the original publications.

| Table | Source |
|---|---|
| `BIPNRTL`, `BIPPR`, `BIPSRK`, `BIPUNIQUAC`, `BIPWilson` | Parameter files distributed with ChemSep, mostly from the DECHEMA Chemistry Data Series |
| `BIPLKP` | U. Plöcker, H. Knapp, J. Prausnitz, Ind. Eng. Chem. Process Des. Dev. 17 (1978) 324-332, as distributed with DWSIM |
