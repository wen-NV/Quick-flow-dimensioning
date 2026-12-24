
# Detailed Fluid Path Calculator

A Streamlit app for estimating liquid and gas flow through an ordered fluid path. It balances the available pressure drop against tube friction and local losses from bends, barbs, L-barbs, orifices, and valves.

## Start the app

Create and activate a Python environment, then install the dependencies:

```bash
pip install -r requirements.txt
streamlit run quick_flow_dimensioning.py
```

Installing the requirements also installs the pinned `general-fluid-function` release from GitHub. Update its version in `requirements.txt` to adopt a newer release.

## 1. Set fluid and pressure conditions

Enter:

- **Inlet pressure** and **outlet pressure** in bar.
- **Temperature** in °C.
- A pure fluid, or a two-component mixture and the fraction of component 1.

For a mixture, select **Mole fraction**, **Mass fraction**, or **Liquid volume fraction**. Enter component 1's fraction between 0 and 1 (for example, 0.25 means 25%); component 2's fraction is calculated as 1 minus that value. Mole fractions describe amounts in moles, mass fractions describe masses, and liquid volume fractions describe pure-liquid volumes before mixing at the selected temperature and mean pressure. Liquid volumes may change on mixing, so this is not a fraction of the final mixed volume. For gases, use mole or mass fractions. The selected basis is converted to one composition, which is retained for the inlet, mean and outlet phase checks and the flow calculation.

Air is available as a standalone selection under **Pure fluid** and uses Thermo's predefined dry-air mixture of nitrogen, oxygen and argon.

**Outlet pressure means the absolute pressure in the large receiving volume after discharge.** The final row includes discharge to that volume. For gases, enter the absolute inlet reservoir pressure. The final bore's static pressure can be higher than the receiving pressure when discharge chokes.

Inputs must be finite numbers. Absolute pressures, diameters, bend radius and valve Cv/Kv must be greater than zero. Temperature must be above -273.15°C. Straight-tube and restrictor lengths may be zero. A bend's total length must include its arc. A final valve requires its outlet ID for discharge.

The phase table checks inlet, mean and outlet pressure at the selected temperature. A fluid classified as gas at all three pressures uses the compressible solver. Gas–liquid transitions require a two-phase model. The pressure checks can miss local cavitation or flashing inside a restriction.

## 2. Build the ordered flow path

The table is read from top to bottom. One row represents one physical component. The **Name** column is optional and is only used as a result label.

Direct calls to `solve_detailed_flow()` follow the same rule: omit `count` or set it to 1. Other count values are rejected. Represent repeated components with separate rows so their connections are calculated in the correct order; the final discharge loss is still added only once.

Use the built-in table controls to add or delete rows. Use the **Move** column to rearrange a row:

- `↑` moves it up one position.
- `↓` moves it down one position.

If an edit batch includes deletions and moves, deleted rows are removed first. Move requests then act on the surviving rows in original row-number order, using each row's current neighbor. New rows are appended afterward, and the displayed order is renumbered. Edits remain attached to their original component throughout.

The flow path schematic below the editor updates as you add, remove, or reorder components. Follow the symbols and arrows from left to right, from the inlet to the receiving volume. Scroll sideways within the schematic for paths wider than the screen.

Fields that do not apply to the selected component type are automatically shown as `—` and are ignored by the calculation. All lengths and diameters in the table are in **mm**.

| Component type | Required inputs |
| --- | --- |
| Straight tube | Tube ID, Tube length |
| Bend tube | Tube ID, total centreline Tube length (including the bend), centreline Bend radius |
| Barb | Restrictor inlet ID, Restrictor outlet ID, Restrictor length |
| LBarb | Restrictor inlet ID, Restrictor outlet ID, Restrictor length |
| Orifice | Restrictor inlet ID, Restrictor outlet ID, Restrictor length |
| Compression fitting | Restrictor inlet ID, Restrictor outlet ID, Restrictor length |
| Valve Cv | Valve Cv/Kv (enter Cv); outlet ID if final row |
| Valve Kv | Valve Cv/Kv (enter Kv); outlet ID if final row |

### Path rules

- Tubes, fittings, and valves may connect directly in series.
- Each adjacent outlet-to-inlet diameter change is modeled as one abrupt contraction or expansion, including changes between two tube rows. Matching bores add no transition loss.
- Contraction coefficients use the chart's area ratio A2/A1 = (smaller ID / larger ID)². The solver uses the laminar curve up to Re = 2000 and the turbulent curves from Re = 4000. Between these values it linearly interpolates pressure loss between the two endpoint conditions. This transition treatment is a modeling approximation, not a curve supplied by the chart. Reynolds number and velocity refer to the smaller bore. Tube friction still uses its separate friction-factor correlation.
- Each interface loss appears in the downstream component's result row, in addition to that component's own loss.
- Inside a Barb, LBarb, Orifice, or Compression fitting, the entire entered length is approximated as one bore with diameter (inlet ID + outlet ID) / 2. Friction and the reported Reynolds number use this average diameter. No additional internal contraction/expansion loss is assumed because the internal profile is unknown.
- The existing LBarb bend coefficient of 1.15 uses velocity at the same average diameter.
- A compression fitting uses the same inlet/outlet-ID and length inputs as a barb.
- Valve inlet/outlet IDs are optional except for the outlet ID of a final valve. A transition at a valve port is included only when both bores at that interface are known. Unknown bores are not inferred from components farther along the path; Cv/Kv loss still applies.
- Any supported component may be the final row. The discharge calculation uses its outlet ID. Adding a same-bore, zero-length tube moves the discharge term to the new final row.

Example path:

```text
Straight tube → Barb → Bend tube → LBarb → Straight tube → Orifice
```

The final orifice is valid because it is the outlet.

### What "Orifice" means in this app

The Orifice option represents our constant-bore restrictor: its inlet ID, internal bore ID, and outlet ID are the same. Enter that bore diameter in both **Restrictor inlet ID** and **Restrictor outlet ID**, and enter the passage length in **Restrictor length**.

It uses the same simplified calculation as a Barb or Compression fitting: bore friction plus the applicable connection losses. With identical dimensions and neighboring components, these three types produce identical results. LBarb adds a bend loss with K = 1.15.

Connection losses account for contraction from a larger upstream tube or expansion into a larger downstream tube. The final component of any type also includes discharge into a large volume, using its outlet velocity.

This option does not apply a thin, sharp-edged orifice-plate discharge coefficient (Cd) or a dedicated flow-meter correlation. Actual entrance shape, hidden bore changes, and very short passages can affect losses beyond this approximation. Revisit the model if the physical restrictor geometry changes.

## 3. Calculate and interpret results

Click **Calculate flow** after configuring the path.

The app displays:

- Solved volumetric flow rate in L/min
- Available pressure drop and calculated losses in bar
- Fluid density and dynamic viscosity
- Per-component pressure-loss and Reynolds-number table
- Pressure-loss bar chart

The liquid solver uses constant density with Darcy–Weisbach losses and a discharge coefficient of K = 1. The gas solver balances mass flow through the ordered path using the isothermal ideal-gas momentum equation, including acceleration as density falls. It uses smooth-wall Churchill friction and treats local loss coefficients as equivalent passage resistance. It checks each modeled bore for critical flow and reports pressure losses as changes in isothermal total pressure. The final row includes the discharge into the receiving volume. [NASA isothermal-flow analysis](https://ntrs.nasa.gov/api/citations/19760005229/downloads/19760005229.pdf)

Gas results include mass flow and standard flow in SLPM referenced to 0 °C and 1.01325 bar(a). Check the reference conditions on the flow meter when comparing measured values. Actual inlet and outlet-bore flows are shown with their respective pressures. For a choked valve at fixed temperature, increasing inlet pressure can raise mass flow while actual inlet L/min stays the same. The density shown is the ideal-gas value at the mean input pressure. The viscosity is obtained from Thermo at the entered temperature and mean pressure.

### Save and reopen a simulation

Use **Save simulation as CSV** to download the fluid settings, ordered flow path, and any calculated results in a spreadsheet-friendly file. In Google Sheets, choose **File → Import → Upload**, select the CSV, and turn off automatic conversion to numbers, dates, and formulas if you intend to load the file back into the calculator. Keep the section headings and blank separator rows when editing the sheet.

**Load simulation** accepts CSV and JSON files saved by the calculator. Changing an input in a CSV imports the revised setup and clears the saved results. Click **Calculate flow** to generate results for the revised setup. **Save simulation as JSON** is also available for app-to-app use.

Simulations saved with the previous gas calculation reopen with their original inputs and require recalculation.

Both filenames include the date and time the app prepares the download, for example `quick-flow-simulation_2026-11-25_14-30-05.csv`.

## Notes and limitations

- Confirm the geometry, units, material properties, and component coefficients independently before using results for design decisions.
- The bend-loss data is based on the available 90° bend correlations; bend tubes use a fixed 90° angle in the current UI. Tube length includes the bend arc and any straight portions, and must be at least π × bend radius / 2. Friction uses this total length; the local bend loss is added separately. For example, a 50 mm bend radius requires at least 78.54 mm of centreline length.
- The tabulated bend-coefficient data covers radius/ID ratios of 2.26–11.71 and Reynolds numbers of 10–100000. Outside those ranges the nearest endpoint coefficient is used as an approximation. Radius-ratio warnings appear before calculation, while Reynolds-number warnings are based only on the final solved flow. Warnings do not prevent calculation, and do not replace the actual dimensions in the friction calculation. The default 50 mm radius and 3.175 mm ID give r/D ≈ 15.75, so the default bend uses the 11.71 curve and shows a warning.
- Gas calculations assume constant temperature, ideal-gas behavior and smooth bores. Predictions of internal choking use the entered bore sizes and simplified local-loss coefficients. High-pressure real-gas effects, temperature changes, and downstream shock structure are outside this model.
- Gas valves are represented by equivalent isentropic nozzles calibrated from Cv/Kv. Manufacturer data such as the pressure-drop ratio factor xT are needed for valve-specific choking limits. [Emerson valve sizing handbook](https://www.emerson.com/is/content/emerson/it/final-control/flow-controls/valves/documents/control-valve-handbook-en-3661206.pdf#page=120)

- streamlit web for quick flow calculation.

  https://quick-flow-dimensioning-nvision-quantum-using.streamlit.app/

