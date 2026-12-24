import sys
import csv
import importlib
import json
import math
from datetime import datetime, timedelta, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st
from thermo import Mixture

import detailed_flow
import general_function as process_functions
from flow_schematic import draw_flow_path
from simulation_csv import GAS_RESULT_FIELDS, PATH_COLUMNS, PHASE_COLUMNS, RESULT_FIELDS, read_simulation_csv, write_simulation_csv

# Streamlit retains imported modules between reruns; reload this local solver
# so edits to detailed_flow.py are applied without restarting the app.
detailed_flow = importlib.reload(detailed_flow)


# ✅ Get the current directory dynamically
#BASE_DIR = Path(__file__).resolve().parent
#PROJECT_PATH = BASE_DIR / "Process_Parameters"


st.set_page_config(page_title="Detailed Fluid Path Calculator", layout="wide")
st.title("🌊 Detailed Fluid Path Calculator")
st.write("Estimate flow rate from tube friction and a selectable restriction on each tube section.")

with st.expander("How to use this app", expanded=False):
    st.markdown(
        """
1. Set inlet/outlet absolute pressure, temperature, and either a pure fluid or a two-component mixture. 
2. For a mixture, choose mole, mass, or liquid volume fractions. Enter component 1's fraction from 0 to 1; component 2 supplies the remainder. Liquid volume fractions refer to pure liquids before mixing, at the selected temperature and mean pressure; their volumes need not remain additive after mixing. For gases, use mole or mass fractions.
3. The Fluid phase check table shows the detected phase at inlet, mean, and outlet pressures directly. Warnings appear for any solid, mixed, or unknown phases. Gas flow is only valid when gas is detected at all three pressures.
4. Build the flow path in the table from top to bottom. One row is one component.
5. Select the component type in the third column "Type" first, then fill only the fields that are not marked `—`.
6. The second column "Name" field is optional. You can also name each component for later tracking, or it will be named automatically with type and number.
7. Use **Move** `↑` or `↓` to change the component order. 
8. Use the **+** button in the end row to add a new row at the bottom, or click the whole row at the left button and then click "trash bin" at the top right of the table to delete a row.
9. Click **Calculate flow** to see total flow, fluid properties, and also pressure loss by component.
10. Click **Save simulation** to download a CSV or JSON file of the current inputs and results. You can later reload this file to restore the same inputs and results by clicking **Upload**.



**Path rule:** Fittings and valves may connect directly in series. For a fitting-to-fitting interface, the calculation uses the previous component's outlet ID and the next component's inlet ID. A final fitting may discharge directly to the outlet.

**Outlet pressure:** is assumed to be the absolute pressure in the space the liquid flows into. It might be the open atmosphere or a pressurized vessel, take care to specify the correct absolute pressure. 

**Final row requirements:** it needs outlet diameter to calculate opening’s area, the exit velocity and check whether the discharge can choke. A final valve requires its **Restrictor outlet ID (mm)**.

**Bend-data limits:** The tabulated bend coefficients cover r/D = 2.26–11.71 and Re = 10–100000. Outside these ranges, the nearest endpoint is used and a warning is displayed. Geometry warnings appear before calculation; Reynolds-number warnings use the final solved flow. Calculation remains available. These limits apply to the bend coefficient, not to the dimensions used for tube friction.

**Gases:** Select Air, Nitrogen, Hydrogen, or a gas mixture. The gas solver assumes an ideal gas at constant temperature and treats inlet pressure as reservoir pressure. Reported gas volumes are at inlet conditions and at the final outlet bore.

All path-table dimensions are in **mm**. For a bend tube, **Tube length** is the total centreline length, including the curved section. **Bend radius** is measured to the centreline; the bend angle is fixed at 90°. The total length must be at least π × radius / 2.
        """
    )

fluid_modes = ["Pure fluid", "Two-component mixture"]
fluid_options = ["water", "acetone", "ethanol", "methanol", "toluene", "MTBE", "air", "nitrogen", "hydrogen"]
mixture_component_options = [name for name in fluid_options if name != "air"]
fraction_bases = ["Mole fraction", "Mass fraction", "Liquid volume fraction"]
component_types = [
    "Straight tube", "Bend tube", "Barb", "LBarb", "Orifice",
    "Compression fitting", "Valve Cv", "Valve Kv",
]
simulation_format = "quick-flow-simulation"


def finite_number(value):
    return type(value) in (int, float) and math.isfinite(value)


def validate_saved_result(result, rows):
    if not isinstance(result, dict) or not all(finite_number(result.get(field)) for field in RESULT_FIELDS):
        raise ValueError("Invalid simulation result summary.")
    if GAS_RESULT_FIELDS.keys() & result.keys() and not all(
        finite_number(result.get(field)) and result[field] > 0 for field in GAS_RESULT_FIELDS
    ):
        raise ValueError("Invalid saved gas flow results.")
    if "standard_flow_l_min" in result and (
        "mass_flow_kg_s" not in result
        or not finite_number(result["standard_flow_l_min"])
        or result["standard_flow_l_min"] <= 0
    ):
        raise ValueError("Invalid saved standard flow.")
    breakdown = result.get("breakdown")
    if not rows or not isinstance(breakdown, list) or len(breakdown) != len(rows):
        raise ValueError("The saved pressure-loss breakdown does not match the flow path.")
    for item, row in zip(breakdown, rows):
        if (
            not isinstance(item, dict)
            or not isinstance(item.get("Component"), str)
            or item.get("Type") != row["Type"]
            or not all(finite_number(item.get(field)) for field in ("ΔP (Pa)", "Re"))
        ):
            raise ValueError("Invalid saved pressure-loss breakdown.")
    warnings = result.get("warnings")
    if not isinstance(warnings, list) or not all(isinstance(warning, str) for warning in warnings):
        raise ValueError("Invalid saved calculation warnings.")


def validate_saved_phase(phase):
    if not isinstance(phase, dict):
        raise ValueError("Invalid saved fluid phase check.")
    rows, messages = phase.get("rows"), phase.get("messages")
    if not isinstance(rows, list) or len(rows) != 3 or any(
        not isinstance(row, dict)
        or set(row) != set(PHASE_COLUMNS)
        or not isinstance(row["Location"], str)
        or not isinstance(row["Detected phase"], str)
        or not finite_number(row["Pressure (bar(a))"])
        or not finite_number(row["Temperature (°C)"])
        for row in rows
    ):
        raise ValueError("Invalid saved fluid phase rows.")
    if not isinstance(messages, list) or any(
        not isinstance(message, list) or len(message) != 2
        or message[0] not in ("warning", "info") or not isinstance(message[1], str)
        for message in messages
    ):
        raise ValueError("Invalid saved fluid phase messages.")


def load_simulation():
    upload = st.session_state.simulation_upload
    if upload is None:
        st.session_state.pop("simulation_import_message", None)
        return
    try:
        if upload.name.lower().endswith(".csv"):
            saved = read_simulation_csv(upload.getvalue().decode("utf-8-sig"))
        else:
            saved = json.load(upload)
        if (
            not isinstance(saved, dict)
            or saved.get("format") != simulation_format
            or type(saved.get("version")) is not int
            or saved["version"] != 1
        ):
            raise ValueError("Choose a supported Quick Flow simulation file.")
        inputs = saved["inputs"]
        mode = inputs["fluid_mode"]
        if mode not in fluid_modes:
            raise ValueError("Invalid fluid type.")
        for field in ("p_inlet_bar", "p_outlet_bar", "temperature_c"):
            if not finite_number(inputs[field]):
                raise ValueError(f"Invalid value for {field}.")
        if min(inputs["p_inlet_bar"], inputs["p_outlet_bar"]) < 0.001:
            raise ValueError("Absolute pressures must be at least 0.001 bar(a).")
        widget_values = {
            "fluid_mode": mode, "p_inlet_bar": float(inputs["p_inlet_bar"]),
            "p_outlet_bar": float(inputs["p_outlet_bar"]), "temperature_c": float(inputs["temperature_c"]),
        }
        choices = {"pure_fluid": fluid_options} if mode == "Pure fluid" else {
            "component_1": mixture_component_options,
            "component_2": mixture_component_options,
            "fraction_basis": fraction_bases,
        }
        for field, options in choices.items():
            if inputs[field] not in options:
                raise ValueError(f"Invalid selection for {field}.")
            widget_values[field] = inputs[field]
        if mode == "Two-component mixture":
            fraction = inputs["component_1_fraction"]
            if not finite_number(fraction) or not 0.001 <= fraction <= 0.999:
                raise ValueError("Invalid component 1 fraction.")
            widget_values["component_1_fraction"] = float(fraction)
        rows = inputs["path"]
        if not isinstance(rows, list) or any(
            not isinstance(row, dict)
            or set(row) != set(PATH_COLUMNS)
            or row["Type"] not in component_types
            or any(value is not None and not isinstance(value, str) for value in row.values())
            for row in rows
        ):
            raise ValueError("Invalid saved flow path.")
        result = saved.get("results")
        phase = saved.get("phase_check")
        if result is not None:
            validate_saved_result(result, rows)
            validate_saved_phase(phase)
            if "mass_flow_kg_s" not in result and any(
                "gas" in row["Detected phase"].lower().split(" + ") for row in phase["rows"]
            ):
                result = phase = None
            elif "mass_flow_kg_s" in result and widget_values["temperature_c"] <= -273.15:
                raise ValueError("Saved gas flow requires a temperature above absolute zero.")
        table = pd.DataFrame(rows, columns=PATH_COLUMNS, dtype="object")
        table["Move"] = ""
    except (ValueError, KeyError, TypeError, OverflowError, RecursionError, csv.Error) as error:
        st.session_state.simulation_import_message = (False, f"Could not load simulation. {error}")
        return

    st.session_state.update(widget_values)
    st.session_state.path_table = table
    st.session_state.path_editor_revision = st.session_state.get("path_editor_revision", 0) + 1
    st.session_state.solved_simulation = (
        ({**widget_values, "path": rows}, result, phase) if result is not None else None
    )
    message = "Simulation loaded."
    if result is None:
        message = "Simulation inputs loaded. Click Calculate flow to generate results."
    st.session_state.simulation_import_message = (True, message)


save_slot = st.container()
st.file_uploader(
    "Load simulation", type=["csv", "json"], key="simulation_upload",
    on_change=load_simulation, help="Upload a CSV or JSON simulation file saved by this app.",
)
if "simulation_import_message" in st.session_state:
    loaded, message = st.session_state.simulation_import_message
    (st.success if loaded else st.error)(message)

st.header("1. Fluid and pressure")
st.session_state.setdefault("p_inlet_bar", 1.8)
st.session_state.setdefault("p_outlet_bar", 1.0)
st.session_state.setdefault("temperature_c", 25.0)
c1, c2, c3, c4 = st.columns(4)
with c1:
    p_inlet_bar = st.number_input(
        "Inlet absolute pressure (bar(a))", min_value=0.001, step=0.1, key="p_inlet_bar",
    )
with c2:
    p_outlet_bar = st.number_input(
        "Outlet absolute pressure (bar(a))", min_value=0.001, step=0.1,
        key="p_outlet_bar",
        help="Pressure in the large receiving volume after the final component discharges.",
    )
with c3:
    fluid_mode = st.selectbox("Fluid type", fluid_modes, key="fluid_mode")
with c4:
    temperature_c = st.number_input("Temperature (°C)", step=1.0, key="temperature_c")

inputs = {
    "p_inlet_bar": p_inlet_bar, "p_outlet_bar": p_outlet_bar,
    "temperature_c": temperature_c, "fluid_mode": fluid_mode,
}
if fluid_mode == "Pure fluid":
    fluid = st.selectbox("Fluid (thermo)", fluid_options, key="pure_fluid")
    inputs["pure_fluid"] = fluid
else:
    st.session_state.setdefault("component_2", mixture_component_options[1])
    st.session_state.setdefault("component_1_fraction", 0.5)
    fraction_basis = st.selectbox(
        "Mixture fraction basis",
        fraction_bases,
        key="fraction_basis",
    )
    c1, c2, c3 = st.columns(3)
    with c1:
        component_1 = st.selectbox("Component 1", mixture_component_options, key="component_1")
    with c2:
        component_2 = st.selectbox("Component 2", mixture_component_options, key="component_2")
    with c3:
        component_1_fraction = st.number_input(
            f"Component 1 {fraction_basis.lower()}",
            min_value=0.001, max_value=0.999, step=0.01,
            key="component_1_fraction",
        )
    inputs.update(
        component_1=component_1, component_2=component_2,
        component_1_fraction=component_1_fraction, fraction_basis=fraction_basis,
    )
    st.caption(f"Component 2 {fraction_basis.lower()}: {1 - component_1_fraction:.3f}")
    if fraction_basis == "Liquid volume fraction":
        st.caption(
            "Use pure-liquid volumes before mixing, at the selected temperature and mean pressure. "
            "Volumes may change on mixing. For gases, choose mole or mass fractions."
        )
phase_section = st.container()
temperature_k = temperature_c + 273.15


def resolve_fluid():
    if not math.isfinite(temperature_k) or temperature_k <= 0:
        st.error("Temperature must be finite and above -273.15°C.")
        return None
    if not all(math.isfinite(value) and value > 0 for value in (p_inlet_bar, p_outlet_bar)):
        st.error("Inlet and outlet absolute pressures must be finite and greater than zero.")
        return None
    if fluid_mode == "Pure fluid":
        return inputs["pure_fluid"]
    if component_1 == component_2:
        st.error("Choose two different components for a mixture.")
        return None
    if not math.isfinite(component_1_fraction) or not 0 < component_1_fraction < 1:
        st.error(f"Component 1 {fraction_basis.lower()} must be finite and between zero and one.")
        return None
    fractions = [component_1_fraction, 1 - component_1_fraction]
    if fraction_basis == "Mole fraction":
        composition = {"zs": fractions}
    elif fraction_basis == "Mass fraction":
        composition = {"ws": fractions}
    else:
        composition = {"Vfls": fractions}
    try:
        return Mixture(
            IDs=[component_1, component_2],
            T=temperature_k,
            P=((p_inlet_bar + p_outlet_bar) / 2) * 100_000,
            **composition,
        )
    except (ValueError, TypeError, AttributeError, ZeroDivisionError, OverflowError) as error:
        st.error(f"Unable to determine mixture properties: {error}")
        return None


def check_fluid_phase(fluid):
    phase_names = {
        "l": "Liquid", "g": "Gas", "s": "Solid",
        "l/g": "Liquid + gas", "s/l": "Solid + liquid",
        "s/g": "Solid + gas", "s/l/g": "Solid + liquid + gas",
    }
    phase_conditions = [
        ("Inlet", p_inlet_bar),
        ("Mean", (p_inlet_bar + p_outlet_bar) / 2),
        ("Outlet", p_outlet_bar),
    ]
    phase_rows = []
    phase_errors = []
    phases = []
    for location, pressure_bar in phase_conditions:
        phase, error = detailed_flow.check_fluid_phase(
            fluid, temperature_c + 273.15, pressure_bar * 100_000,
        )
        phase_rows.append({
            "Location": location,
            "Pressure (bar(a))": pressure_bar,
            "Temperature (°C)": temperature_c,
            "Detected phase": phase_names.get(phase, "Unknown"),
        })
        phases.append(phase)
        if error:
            phase_errors.append(f"{location}: {error}")

    messages = []

    def warning(message):
        messages.append(["warning", message])

    def info(message):
        messages.append(["info", message])

    if all(phase == "g" for phase in phases):
        info("Compressible gas flow uses an isothermal ideal-gas model. Choking is assessed along the solved path.")
    elif any(phase and "g" in phase.split("/") for phase in phases):
        warning(
            "The phase check indicates a gas–liquid transition or an unresolved gas phase. "
            "The compressible solver requires gas at all three pressures."
        )
    elif any(phase != "l" for phase in phases):
        warning(
            "A solid, mixed or unknown phase was detected. The current liquid-flow model may not apply. "
            "Calculation remains available."
        )
    if phase_errors:
        warning("Unable to determine some fluid phases: " + " ".join(phase_errors))

    return {"rows": phase_rows, "messages": messages}


st.header("2. Ordered flow path")
default_path = pd.DataFrame([
    {"Name": "Feed tube", "Type": "Straight tube", "Tube ID (mm)": "4.0", "Tube length (mm)": "25.0", "Restrictor inlet ID (mm)": "—", "Restrictor outlet ID (mm)": "—", "Restrictor length (mm)": "—", "Valve Cv/Kv": "—", "Bend radius (mm)": "—", "Move": ""},
    {"Name": "Barb", "Type": "Barb", "Tube ID (mm)": "—", "Tube length (mm)": "—", "Restrictor inlet ID (mm)": "2.4", "Restrictor outlet ID (mm)": "2.4", "Restrictor length (mm)": "34.0", "Valve Cv/Kv": "—", "Bend radius (mm)": "—", "Move": ""},
    {"Name": "Outlet tube", "Type": "Bend tube", "Tube ID (mm)": "3.175", "Tube length (mm)": "80.0", "Restrictor inlet ID (mm)": "—", "Restrictor outlet ID (mm)": "—", "Restrictor length (mm)": "—", "Valve Cv/Kv": "—", "Bend radius (mm)": "50.0", "Move": ""},
])
if "path_table" not in st.session_state:
    st.session_state.path_table = default_path
elif "Move" not in st.session_state.path_table.columns:
    st.session_state.path_table = st.session_state.path_table.copy()
    st.session_state.path_table["Move"] = ""
if "Order" not in st.session_state.path_table.columns:
    st.session_state.path_table = st.session_state.path_table.copy()
    st.session_state.path_table.insert(0, "Order", range(1, len(st.session_state.path_table) + 1))
else:
    st.session_state.path_table["Order"] = range(1, len(st.session_state.path_table) + 1)
if "path_editor_revision" not in st.session_state:
    st.session_state.path_editor_revision = 0

type_fields = {
    "Straight tube": {"Tube ID (mm)", "Tube length (mm)"},
    "Bend tube": {"Tube ID (mm)", "Tube length (mm)", "Bend radius (mm)"},
    "Barb": {"Restrictor inlet ID (mm)", "Restrictor outlet ID (mm)", "Restrictor length (mm)"},
    "Orifice": {"Restrictor inlet ID (mm)", "Restrictor outlet ID (mm)", "Restrictor length (mm)"},
    "LBarb": {"Restrictor inlet ID (mm)", "Restrictor outlet ID (mm)", "Restrictor length (mm)"},
    "Compression fitting": {"Restrictor inlet ID (mm)", "Restrictor outlet ID (mm)", "Restrictor length (mm)"},
    "Valve Cv": {"Restrictor inlet ID (mm)", "Restrictor outlet ID (mm)", "Valve Cv/Kv"},
    "Valve Kv": {"Restrictor inlet ID (mm)", "Restrictor outlet ID (mm)", "Valve Cv/Kv"},
}
input_columns = set().union(*type_fields.values())

def normalize_path(table):
    """Set non-applicable cells to — and clear newly applicable cells."""
    normalized = table.copy()
    for index, row in normalized.iterrows():
        kind = row["Type"] if row["Type"] in type_fields else "Straight tube"
        normalized.at[index, "Type"] = kind
        for column in input_columns:
            if column not in type_fields[kind]:
                normalized.at[index, column] = "—"
            else:
                cell = normalized.at[index, column]
                value = "" if pd.isna(cell) else str(cell).strip()
                is_valve_bore = kind in {"Valve Cv", "Valve Kv"} and column in {
                    "Restrictor inlet ID (mm)", "Restrictor outlet ID (mm)"
                }
                if is_valve_bore and value in {"", "—", "-", "None", "optional"}:
                    normalized.at[index, column] = "optional"
                elif value in {"—", "-", "None", "optional"}:
                    normalized.at[index, column] = ""
    return normalized

def sync_path_table(editor_key):
    """Save table edits and set non-applicable component fields to —."""
    changes = st.session_state[editor_key]
    updated = st.session_state.path_table.copy()
    for row_index, values in changes.get("edited_rows", {}).items():
        for column, value in values.items():
            updated.at[row_index, column] = value

    # Editor row numbers refer to the original table. Keep those index labels
    # until all deletions and moves are finished so each action finds its row.
    updated = updated.drop(index=changes.get("deleted_rows", []))
    for row_index, values in sorted(changes.get("edited_rows", {}).items()):
        if row_index not in updated.index:
            continue  # A deleted row cannot also be moved.
        direction = values.get("Move")
        if direction not in {"↑", "↓"}:
            continue
        order = list(updated.index)
        current_position = order.index(row_index)
        target_position = current_position - 1 if direction == "↑" else current_position + 1
        if 0 <= target_position < len(order):
            order[current_position], order[target_position] = order[target_position], order[current_position]
            updated = updated.loc[order]
    added_rows = changes.get("added_rows", [])
    if added_rows:
        updated = pd.concat([updated, pd.DataFrame(added_rows)], ignore_index=True)
    if "Move" not in updated.columns:
        updated["Move"] = ""
    updated["Move"] = ""
    if "Order" not in updated.columns:
        updated.insert(0, "Order", range(1, len(updated) + 1))
    else:
        updated["Order"] = range(1, len(updated) + 1)
    # Reset positions only after all actions have used the original row labels.
    st.session_state.path_table = normalize_path(updated).reset_index(drop=True)
    st.session_state.path_editor_revision += 1

editor_key = f"path_editor_{st.session_state.path_editor_revision}"
path = st.data_editor(
    st.session_state.path_table,
    num_rows="dynamic",
    width="stretch",
    key=editor_key,
    on_change=sync_path_table,
    args=(editor_key,),
    disabled=["Order"],
    column_config={
        "Order": st.column_config.NumberColumn("Order", format="%d", width="small"),
        "Name": st.column_config.TextColumn(),
        "Type": st.column_config.SelectboxColumn(options=component_types, required=True),
        "Tube ID (mm)": st.column_config.TextColumn(),
        "Tube length (mm)": st.column_config.TextColumn(
            help="Total tube centreline length, including the curved section for a bend tube."
        ),
        "Restrictor inlet ID (mm)": st.column_config.TextColumn(),
        "Restrictor outlet ID (mm)": st.column_config.TextColumn(),
        "Restrictor length (mm)": st.column_config.TextColumn(),
        "Valve Cv/Kv": st.column_config.TextColumn(),
        "Bend radius (mm)": st.column_config.TextColumn(help="Radius measured to the tube centreline; bend angle is 90°."),
        "Move": st.column_config.SelectboxColumn(options=["", "↑", "↓"], width="small"),
    },
)
st.caption("Use Move ↑ or ↓ to reorder a row.  Fields with — are not used by the selected component.")
st.caption(
    "Each adjacent diameter change is counted once and included in the downstream component's loss. "
    "Enter optional valve inlet/outlet IDs to include transitions at those valve ports; "
    "transitions at unknown valve bores are omitted."
)
st.caption(
    "Fitting friction and LBarb bend loss use the average of inlet and outlet IDs. "
    "No additional internal diameter-change loss is assumed. "
    "Every path is assumed to discharge into a large receiving volume oropen space. Discharge loss is added once to the final row, "
    "using its outlet velocity. A final valve requires an outlet ID."
)

path_inputs = path[PATH_COLUMNS].astype(object)
inputs["path"] = path_inputs.where(path_inputs.notna(), None).to_dict(orient="records")
if inputs["path"]:
    st.subheader("Flow path schematic")
    schematic = draw_flow_path(inputs["path"], p_inlet_bar, p_outlet_bar)
    st.pyplot(schematic, width=round(schematic.get_figwidth() * 100))

saved_run = st.session_state.get("solved_simulation")
result = phase = None
if saved_run is not None:
    saved_inputs, saved_result, saved_phase = saved_run
    if saved_inputs == inputs:
        result, phase = saved_result, saved_phase
    else:
        del st.session_state.solved_simulation

fluid = None
with phase_section:
    if phase is None:
        fluid = resolve_fluid()
        if fluid is not None:
            phase = check_fluid_phase(fluid)
    if phase is not None:
        st.caption(
            "Density and viscosity come from thermo at the selected temperature and mean pressure of inlet and outlet."
        )
        st.subheader("Fluid phase check")
        st.dataframe(pd.DataFrame(phase["rows"], columns=PHASE_COLUMNS), hide_index=True, width="stretch")
        for level, message in phase["messages"]:
            (st.warning if level == "warning" else st.info)(message)
        st.caption(
            "Phase checks use the same selected temperature at inlet, mean and outlet pressure. "
            "They do not rule out local cavitation or flashing inside a restriction."
        )


validation_errors = []

def required_number(row, column, allow_zero=False):
    value = str(row[column]).strip()
    if value in {"", "-", "—"}:
        validation_errors.append(f"{row['Name']}: enter a value for {column}.")
        return 0.0
    try:
        number = float(value)
    except ValueError:
        validation_errors.append(f"{row['Name']}: {column} must be a number.")
        return 0.0
    if not math.isfinite(number):
        validation_errors.append(f"{row['Name']}: {column} must be a finite number.")
        return 0.0
    if number < 0 or (number == 0 and not allow_zero):
        rule = "zero or greater" if allow_zero else "greater than zero"
        validation_errors.append(f"{row['Name']}: {column} must be {rule}.")
        return 0.0
    return number

def optional_number(row, column):
    """Return an optional valve-bore value in mm, or None when left optional."""
    if pd.isna(row[column]):
        return None
    value = str(row[column]).strip()
    if value.lower() in {"", "-", "—", "optional", "none"}:
        return None
    try:
        number = float(value)
    except ValueError:
        validation_errors.append(f"{row['Name']}: {column} must be a number or optional.")
        return None
    if not math.isfinite(number) or number <= 0:
        validation_errors.append(f"{row['Name']}: {column} must be finite and greater than zero when provided.")
        return None
    return number

components = []
for _, row in path.iterrows():
    kind = row["Type"]
    component = {"name": row["Name"], "type": kind, "count": 1, "bend_angle_deg": 90.0}
    if kind in {"Straight tube", "Bend tube"}:
        component["id_m"] = required_number(row, "Tube ID (mm)") / 1000
        component["length_m"] = required_number(
            row, "Tube length (mm)", allow_zero=(kind == "Straight tube"),
        ) / 1000
        if kind == "Bend tube":
            component["bend_radius_m"] = required_number(row, "Bend radius (mm)") / 1000
    elif kind in {"Barb", "Orifice", "LBarb", "Compression fitting"}:
        component["inlet_id_m"] = required_number(row, "Restrictor inlet ID (mm)") / 1000
        component["outlet_id_m"] = required_number(row, "Restrictor outlet ID (mm)") / 1000
        component["restrictor_length_m"] = required_number(row, "Restrictor length (mm)", allow_zero=True) / 1000
    else:
        component["valve_coefficient"] = required_number(row, "Valve Cv/Kv")
        inlet_id = optional_number(row, "Restrictor inlet ID (mm)")
        outlet_id = optional_number(row, "Restrictor outlet ID (mm)")
        if inlet_id is not None:
            component["inlet_id_m"] = inlet_id / 1000
        if outlet_id is not None:
            component["outlet_id_m"] = outlet_id / 1000
    components.append(component)

if components and components[-1]["type"] in {"Valve Cv", "Valve Kv"}:
    if components[-1].get("outlet_id_m") is None:
        validation_errors.append("Enter the final valve's outlet ID to calculate discharge loss.")

bend_geometry_warnings = []
for component in components:
    bend_geometry_warnings.extend(detailed_flow.bend_range_warnings(component))
for warning in bend_geometry_warnings:
    st.warning(warning)

pressure_drop_pa = (p_inlet_bar - p_outlet_bar) * 100_000
calculate_clicked = st.button("Calculate flow", type="primary", disabled=phase is None)
if calculate_clicked and pressure_drop_pa <= 0:
    st.warning("Outlet pressure must be lower than inlet pressure.")
elif calculate_clicked and validation_errors:
    st.error(" ".join(validation_errors))
elif calculate_clicked:
    try:
        if fluid is None:
            fluid = resolve_fluid()
        result = detailed_flow.solve_detailed_flow(
            pressure_inlet_pa=p_inlet_bar * 100_000,
            pressure_outlet_pa=p_outlet_bar * 100_000,
            temperature_k=temperature_k,
            fluid=fluid,
            path_components=components,
            functions=process_functions,
        )
        st.session_state.solved_simulation = (inputs, result, phase)
    except (ValueError, ZeroDivisionError, TypeError, AttributeError, OverflowError) as error:
        st.error(f"Unable to calculate this path: {error}")

if result is not None and "mass_flow_kg_s" in result and "standard_flow_l_min" not in result:
    result["standard_flow_l_min"] = detailed_flow.standard_flow_l_min(
        result["flow_l_min"], p_inlet_bar * 100_000, temperature_k,
    )

simulation = {"format": simulation_format, "version": 1, "inputs": inputs, "results": result, "phase_check": phase}
try:
    saved_json = json.dumps(simulation, ensure_ascii=False, allow_nan=False, indent=2)
except (TypeError, ValueError):
    save_slot.error("Could not save simulation. Check the inputs and results for non-finite values.")
else:
    browser_offset = st.context.timezone_offset
    save_timezone = timezone(timedelta(minutes=-browser_offset)) if browser_offset is not None else None
    timestamp = datetime.now(save_timezone).strftime("%Y-%m-%d_%H-%M-%S")
    filename = f"quick-flow-simulation_{timestamp}"
    csv_download, json_download = save_slot.columns(2)
    csv_download.download_button(
        "Save simulation as CSV",
        data=write_simulation_csv(simulation),
        file_name=f"{filename}.csv",
        key="save_simulation_csv",
        mime="text/csv",
        on_click="ignore",
        help="Download a simulation file you can open in Google Sheets.",
    )
    json_download.download_button(
        "Save simulation as JSON",
        data=saved_json,
        file_name=f"{filename}.json",
        key="save_simulation_json",
        mime="application/json",
        on_click="ignore",
        help="Download the simulation in the original save format.",
    )

if result is not None:
    for warning in result["warnings"]:
        if warning not in bend_geometry_warnings:
            st.warning(warning)

    st.header("3. Results")
    gas_result = "mass_flow_kg_s" in result
    if gas_result:
        m1, standard, m2, m3, m4, m5 = st.columns(6)
        m1.metric("Mass flow", f"{result['mass_flow_kg_s'] * 1000:.4g} g/s")
        standard.metric("Standard flow", f"{result['standard_flow_l_min']:.4g} SLPM")
    else:
        m1, m2, m3, m4, m5 = st.columns(5)
        m1.metric("Solved flow rate", f"{result['flow_l_min']:.2f} L/min")
    m2.metric("Pressure drop", f"{pressure_drop_pa / 100_000:.2f} bar")
    m3.metric("Calculated losses", f"{result['total_loss_pa'] / 100_000:.2f} bar")
    m4.metric("Mean-pressure density" if gas_result else "Density", f"{result['density_kg_m3']:.3g} kg/m³")
    m5.metric("Viscosity", f"{result['viscosity_pa_s'] * 1000:.3f} mPa·s")
    if gas_result:
        st.caption(
            "Standard flow is referenced to 0 °C and 1.01325 bar(a). "
            f"Actual inlet flow {result['flow_l_min']:.4g} L/min at {p_inlet_bar:.4g} bar(a). "
            f"Actual outlet flow {result['outlet_flow_l_min']:.4g} L/min "
            f"at {result['outlet_static_pressure_pa'] / 100_000:.4g} bar(a) in the final bore."
        )
    breakdown = pd.DataFrame(result["breakdown"])
    # Keep numeric pressure losses for plotting; format only the table copy.
    breakdown["ΔP (bar)"] = breakdown["ΔP (Pa)"] / 100_000
    display_breakdown = breakdown.copy()
    display_breakdown["ΔP (bar)"] = display_breakdown["ΔP (bar)"].map(lambda value: f"{value:.4f}")
    display_breakdown["Reynolds number"] = display_breakdown["Re"].map(lambda value: f"{value:,.0f}")
    st.subheader("Pressure-loss breakdown")
    st.dataframe(
        display_breakdown[["Component", "Type", "ΔP (bar)", "Reynolds number"]],
        width="stretch",
        hide_index=True,
    )
    fig, ax = plt.subplots(figsize=(9, 3.5))
    # Use row positions so repeated component names do not overlap.
    positions = list(range(len(breakdown)))
    ax.bar(positions, breakdown["ΔP (bar)"], color="#2b5c8f")
    ax.set_xticks(positions)
    ax.set_xticklabels(breakdown["Component"])
    ax.set_ylabel("Pressure loss (bar)")
    ax.set_title("Loss by path component")
    ax.tick_params(axis="x", rotation=20)
    st.pyplot(fig)
    plt.close(fig)
