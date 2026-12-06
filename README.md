# TGA Kinetics in MATLAB: Friedman, KAS, and OFW

MATLAB scripts for **isoconversional (model-free) kinetic analysis** of thermogravimetric analysis (TGA) data. From TGA runs at several heating rates, the scripts calculate the apparent activation energy (Ea) as a function of conversion (α), along with the pre-exponential factor and thermodynamic parameters (ΔH, ΔG, ΔS).

## Methods

| Script | Method | Linear plot | Slope |
|---|---|---|---|
| `Friedman.m` | Friedman (differential) | ln(dα/dt) vs 1/T | −Ea/R |
| `KAS.m` | Kissinger–Akahira–Sunose (integral) | ln(β/T²) vs 1/T | −Ea/R |
| `OFW.m` | Ozawa–Flynn–Wall (integral, Doyle approximation) | log₁₀(β) vs 1/T | −0.4567·Ea/R |

Conversion is calculated from the mass-loss data as:

α = (m₀ − m) / (m₀ − m_f)

Thermodynamic parameters use the Eyring relations:

- ΔH = Ea − R·T
- ΔG = Ea + R·T·ln(k_B·T / (h·A))
- ΔS = (ΔH − ΔG) / T

## Input data format

One Excel file with TGA data for **three heating rates**, arranged in column blocks (data starting at row 4):

| Heating rate | Time (s) | Weight (mg) | Temperature (°C) |
|---|---|---|---|
| β₁ | Column A | Column B | Column C |
| β₂ | Column E | Column F | Column G |
| β₃ | Column I | Column J | Column K |

`OFW.m` uses only the weight and temperature columns.

## How to run

1. Put your TGA Excel file in the same folder as the scripts.
2. At the top of each script, edit:
   - `inputFile`: your Excel file name
   - `sheetName`: the sheet containing the data
   - `heatingRates`: your heating rates (°C/min), in the same order as the column blocks
   - `ranges`: the cell ranges, if your layout differs
   - `alpha_vals`: the conversion range to analyze (default 0.10–0.80)
3. Run the script in MATLAB.

## Outputs

Each script saves:

- an Excel file with Ea, regression statistics (slope, R², standard error, RMSE), the pre-exponential factor, and ΔH, ΔG, ΔS at each conversion level
- a regression plot (`.fig`) showing the isoconversional lines
- an Ea vs α plot (`.fig`)

## Notes

- The pre-exponential factor is an **apparent** value. Friedman and KAS assume f(α) = 1 and g(α) = 1, and OFW uses a simplified estimate. Adjust these for your own reaction model if needed.
- Choose a conversion range where the main decomposition occurs; values near α = 0 or 1 are usually noisy.

## Requirements

MATLAB R2019a or later (uses `readmatrix`, `readtable`, and `writetable`).

## Author

Inayath Nelliyali
