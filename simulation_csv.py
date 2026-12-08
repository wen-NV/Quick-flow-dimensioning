"""Tabular export and import for a Quick Flow simulation snapshot."""

import csv
import hashlib
import io
import json
import math


PATH_COLUMNS = [
    "Name", "Type", "Tube ID (mm)", "Tube length (mm)", "Restrictor inlet ID (mm)",
    "Restrictor outlet ID (mm)", "Restrictor length (mm)", "Valve Cv/Kv", "Bend radius (mm)",
]
PHASE_COLUMNS = ["Location", "Pressure (bar(a))", "Temperature (°C)", "Detected phase"]
BREAKDOWN_COLUMNS = ["Component", "Type", "ΔP (Pa)", "Re"]
SETTINGS = {
    "p_inlet_bar": "Inlet absolute pressure (bar(a))",
    "p_outlet_bar": "Outlet absolute pressure (bar(a))",
    "temperature_c": "Temperature (°C)",
    "fluid_mode": "Fluid type",
    "pure_fluid": "Pure fluid",
    "component_1": "Component 1",
    "component_2": "Component 2",
    "fraction_basis": "Mixture fraction basis",
    "component_1_fraction": "Component 1 fraction",
}
NUMBER_SETTINGS = {"p_inlet_bar", "p_outlet_bar", "temperature_c", "component_1_fraction"}
RESULT_FIELDS = {
    "flow_l_min": "Solved flow (L/min)",
    "flow_m3_s": "Solved flow (m³/s)",
    "total_loss_pa": "Calculated pressure losses (Pa)",
    "density_kg_m3": "Density (kg/m³)",
    "viscosity_pa_s": "Dynamic viscosity (Pa·s)",
}
GAS_RESULT_FIELDS = {
    "mass_flow_kg_s": "Mass flow (kg/s)",
    "outlet_flow_l_min": "Actual flow at outlet bore (L/min)",
    "outlet_static_pressure_pa": "Outlet bore static pressure (Pa)",
}
STANDARD_FLOW_RESULT = {"standard_flow_l_min": "Standard flow (SLPM at 0 °C, 1.01325 bar(a))"}


def spreadsheet_cell(value):
    if isinstance(value, str) and (
        value.startswith(("'", "\t", "\r", "\n")) or value.lstrip().startswith(("=", "+", "-", "@"))
    ):
        # Keep user-supplied text from being evaluated as a spreadsheet formula.
        try:
            if math.isfinite(float(value)):
                return value
        except ValueError:
            pass
        return "'" + value
    return value


def input_checksum(inputs):
    # CSV represents both a missing cell and an empty cell with a blank.
    canonical = {
        **inputs,
        "path": [{column: row[column] or "" for column in PATH_COLUMNS} for row in inputs["path"]],
    }
    encoded = json.dumps(canonical, ensure_ascii=False, sort_keys=True).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def write_simulation_csv(simulation):
    output = io.StringIO(newline="")
    writer = csv.writer(output)

    def section(title, columns, rows):
        writer.writerow([title])
        writer.writerow(columns)
        writer.writerows([spreadsheet_cell(value) for value in row] for row in rows)
        writer.writerow([])

    inputs = simulation["inputs"]
    result = simulation["results"]
    phase = simulation["phase_check"]
    writer.writerow([simulation["format"], simulation["version"]])
    writer.writerow([])
    section("Fluid settings", ["Setting", "Value"], (
        (label, inputs[field]) for field, label in SETTINGS.items() if field in inputs
    ))
    section("Ordered flow path", PATH_COLUMNS, (
        (row[column] for column in PATH_COLUMNS) for row in inputs["path"]
    ))
    if result is not None:
        section("Results", ["Metric", "Value"], (
            (label, result[field])
            for field, label in (RESULT_FIELDS | GAS_RESULT_FIELDS | STANDARD_FLOW_RESULT).items()
            if field in result
        ))
        section("Pressure-loss breakdown", BREAKDOWN_COLUMNS, (
            (row[column] for column in BREAKDOWN_COLUMNS) for row in result["breakdown"]
        ))
        section("Calculation warnings", ["Message"], ((warning,) for warning in result["warnings"]))
    if phase is not None:
        section("Fluid phase check", PHASE_COLUMNS, (
            (row[column] for column in PHASE_COLUMNS) for row in phase["rows"]
        ))
        section("Fluid phase messages", ["Level", "Message"], phase["messages"])
    if result is not None:
        section("Save metadata", ["Field", "Value"], [("Inputs checksum", input_checksum(inputs))])
    return output.getvalue()


def read_simulation_csv(contents):
    reader = csv.reader(io.StringIO(contents, newline=""), strict=True)
    first_row = next(reader, [])
    if len(first_row) < 2:
        raise ValueError("Choose a Quick Flow simulation CSV file.")
    file_format, version = first_row[:2]
    sections = {}
    title = None
    for row in reader:
        if not any(row):
            title = None
        elif title is None:
            title = row[0]
            if title in sections or any(row[1:]):
                raise ValueError("Invalid CSV section heading.")
            sections[title] = []
        else:
            sections[title].append(row)

    def table(title, columns):
        rows = sections.get(title)
        if not rows or rows[0][:len(columns)] != columns or any(rows[0][len(columns):]):
            raise ValueError(f"Missing or invalid CSV section: {title}.")
        for row in rows[1:]:
            if any(row[len(columns):]):
                raise ValueError(f"Unexpected values in CSV section: {title}.")
            # Sheets may trim or pad blank cells. Reverse the text escape on import.
            cells = [cell.removeprefix("'") for cell in row[:len(columns)]]
            yield (cells + [""] * len(columns))[:len(columns)]

    settings = dict(table("Fluid settings", ["Setting", "Value"]))
    inputs = {
        field: float(settings[label]) if field in NUMBER_SETTINGS else settings[label]
        for field, label in SETTINGS.items() if label in settings
    }
    inputs["path"] = [dict(zip(PATH_COLUMNS, row)) for row in table("Ordered flow path", PATH_COLUMNS)]
    result = phase = None
    if "Results" in sections:
        metadata = dict(table("Save metadata", ["Field", "Value"]))
        if metadata.get("Inputs checksum") == input_checksum(inputs):
            summary = dict(table("Results", ["Metric", "Value"]))
            result = {field: float(summary[label]) for field, label in RESULT_FIELDS.items()}
            result.update({
                field: float(summary[label])
                for field, label in (GAS_RESULT_FIELDS | STANDARD_FLOW_RESULT).items() if label in summary
            })
            result["breakdown"] = [
                dict(zip(BREAKDOWN_COLUMNS, (name, kind, float(loss), float(reynolds))))
                for name, kind, loss, reynolds in table("Pressure-loss breakdown", BREAKDOWN_COLUMNS)
            ]
            result["warnings"] = [message for (message,) in table("Calculation warnings", ["Message"])]
            phase = {
                "rows": [
                    dict(zip(PHASE_COLUMNS, (location, float(pressure), float(temperature), detected)))
                    for location, pressure, temperature, detected in table("Fluid phase check", PHASE_COLUMNS)
                ],
                "messages": list(table("Fluid phase messages", ["Level", "Message"])),
            }
    return {"format": file_format, "version": int(version), "inputs": inputs, "results": result, "phase_check": phase}
