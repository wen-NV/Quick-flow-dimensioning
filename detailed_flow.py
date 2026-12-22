"""Ordered fluid-path solver using Process_Parameters hydraulic helpers."""

from __future__ import annotations

import math
from typing import Any

from fluids.constants import R
from fluids.friction import Churchill_1977
from scipy.optimize import brentq
from thermo import Chemical, Mixture


STANDARD_PRESSURE_PA = 101_325
STANDARD_TEMPERATURE_K = 273.15


def standard_flow_l_min(actual_flow_l_min: float, pressure_pa: float, temperature_k: float) -> float:
    """Express an ideal-gas volume rate at 0 °C and 1 atm."""
    return actual_flow_l_min * (pressure_pa / STANDARD_PRESSURE_PA) * (STANDARD_TEMPERATURE_K / temperature_k)


def create_fluid(name: str, temperature_k: float, pressure_pa: float) -> Chemical | Mixture:
    """Air is a predefined mixture; other names identify pure substances."""
    if name.strip().lower() == "air":
        return Mixture("air", T=temperature_k, P=pressure_pa)
    return Chemical(name, T=temperature_k, P=pressure_pa)


def bend_range_warnings(component: dict[str, Any], reynolds: float | None = None) -> list[str]:
    """Describe endpoint approximations without preventing calculation."""
    if component.get("type") != "Bend tube":
        return []
    diameter = component.get("id_m", 0)
    radius = component.get("bend_radius_m", 0)
    if not all(math.isfinite(value) and value > 0 for value in (diameter, radius)):
        return []  # Invalid geometry is handled by input validation.

    name = component.get("name")
    name = name.strip() if isinstance(name, str) and name.strip() else "Bend tube"
    warnings = []
    ratio = radius / diameter
    if ratio < 2.26 or ratio > 11.71:
        reference_ratio = 2.26 if ratio < 2.26 else 11.71
        warnings.append(
            f"{name}: r/D = {ratio:.4g} is outside the tabulated range 2.26–11.71. "
            f"The bend coefficient uses the r/D = {reference_ratio:g} curve; "
            "the result is an approximation."
        )
    if reynolds is not None and math.isfinite(reynolds) and (reynolds < 10 or reynolds > 100000):
        reference_re = 10 if reynolds < 10 else 100000
        warnings.append(
            f"{name}: solved Re = {reynolds:.6g} is outside the tabulated range 10–100000. "
            f"The bend coefficient uses its Re = {reference_re:g} endpoint value; "
            "the result is an approximation."
        )
    return warnings


def check_fluid_phase(
    fluid: str | Chemical | Mixture, temperature_k: float, pressure_pa: float,
) -> tuple[str | None, str | None]:
    """Return (phase, error) at one condition without changing the input fluid."""
    try:
        if not math.isfinite(temperature_k) or temperature_k <= 0:
            raise ValueError("Temperature must be finite and above 0 K (-273.15°C).")
        if not math.isfinite(pressure_pa) or pressure_pa <= 0:
            raise ValueError("Absolute pressure must be finite and positive.")
        if isinstance(fluid, str):
            sample = create_fluid(fluid, temperature_k, pressure_pa)
        elif isinstance(fluid, Chemical):
            sample = Chemical(fluid.CAS, T=temperature_k, P=pressure_pa)
        else:
            sample = Mixture(IDs=fluid.IDs, zs=fluid.zs, T=temperature_k, P=pressure_pa)
        return sample.phase, None
    except (ValueError, TypeError, AttributeError, ZeroDivisionError, OverflowError) as error:
        return None, str(error)


def _gas_passage_inlet(total_pressure, critical_pressure, resistance): # total_pressure is p_total for downstream, critical_pressure is p_static, resistance is 2 p*² ln(p1/p2) = 2 p*² ln(p_static / p_static + Δp)
    """March upstream using p_total = p_static × exp(velocity² / (2 R T))."""
    critical_total = critical_pressure * math.sqrt(math.e)
    choked = total_pressure < critical_total
    if resistance == 0:
        return max(total_pressure, critical_total), choked
    if choked:
        outlet_static = critical_pressure
    else:
        outlet_static = brentq(
            lambda p: p * math.exp(0.5 * (critical_pressure / p)**2) - total_pressure,
            critical_pressure, total_pressure, xtol=1e-10,
        )

    # Integrated momentum equation: p1² - p2² - 2 p*² ln(p1/p2)
    # = p*² (f L/D + K). Solve on the subcritical velocity branch.
    def momentum_residual(delta):
        return (
            delta * (2 * outlet_static + delta)
            - 2 * critical_pressure**2 * math.log1p(delta / outlet_static)
            - resistance
        )

    delta = brentq(momentum_residual, 0, 2 * math.sqrt(resistance), xtol=1e-10)
    inlet_static = outlet_static + delta
    return inlet_static * math.exp(0.5 * (critical_pressure / inlet_static)**2), choked


def _gas_valve_inlet(downstream_pressure, pressure_scale, gamma):
    """Equivalent isentropic nozzle calibrated to the valve's low-drop Cv/Kv."""
    exponent = (gamma - 1) / gamma
    critical_ratio = (2 / (gamma + 1))**(1 / exponent)

    def flow_factor(ratio):
        return ratio**(1 / gamma) * math.sqrt(-math.expm1(exponent * math.log(ratio)) / exponent)

    critical_inlet = pressure_scale / flow_factor(critical_ratio)
    if downstream_pressure <= critical_inlet * critical_ratio:
        return critical_inlet, True
    ratio = brentq(
        lambda r: downstream_pressure * flow_factor(r) / r - pressure_scale,
        critical_ratio, 1, xtol=1e-15,
    )
    return downstream_pressure / ratio, False


def solve_detailed_flow(
    *, pressure_inlet_pa: float, pressure_outlet_pa: float, temperature_k: float,
    fluid: str | Chemical | Mixture, path_components: list[dict[str, Any]], functions: Any,
) -> dict[str, Any]:
    """Solve an ordered path, counting each adjacent bore transition once.

    Interface losses are assigned to the downstream component's result row.
    Unknown optional valve bores do not imply a transition across the valve.
    Outlet pressure is in a large receiving volume. One discharge loss is
    assigned to the final row; a final valve must have an explicit outlet ID.
    """
    pressure_drop_pa = pressure_inlet_pa - pressure_outlet_pa
    if not all(math.isfinite(value) for value in (pressure_inlet_pa, pressure_outlet_pa, pressure_drop_pa)):
        raise ValueError("Inlet and outlet pressures must be finite.")
    if pressure_inlet_pa <= 0 or pressure_outlet_pa <= 0:
        raise ValueError("Inlet and outlet absolute pressures must be greater than zero.")
    if pressure_drop_pa <= 0:
        raise ValueError("Inlet pressure must be greater than outlet pressure.")
    if not math.isfinite(temperature_k) or temperature_k <= 0:
        raise ValueError("Temperature must be finite and above 0 K (-273.15°C).")
    if not path_components:
        raise ValueError("Add at least one path component.")

    mean_pressure = pressure_outlet_pa + pressure_drop_pa / 2
    if isinstance(fluid, str):
        chemical = create_fluid(fluid, temperature_k, mean_pressure)
    elif isinstance(fluid, Mixture):
        chemical = Mixture(IDs=fluid.IDs, zs=fluid.zs, T=temperature_k, P=mean_pressure)
    elif isinstance(fluid, Chemical):
        chemical = Chemical(fluid.CAS, T=temperature_k, P=mean_pressure)
    else:
        chemical = fluid
    rho, mu = chemical.rho, chemical.mu
    if not rho or not mu or not math.isfinite(rho) or not math.isfinite(mu) or rho <= 0 or mu <= 0:
        raise ValueError(f"Thermo could not determine density or viscosity for {fluid!r}.")

    is_gas = False
    if isinstance(chemical, (Chemical, Mixture)):
        phases = [chemical.phase]
        for pressure in (pressure_inlet_pa, pressure_outlet_pa):
            phase, _ = check_fluid_phase(chemical, temperature_k, pressure)
            phases.append(phase)
        is_gas = all(phase == "g" for phase in phases)
        if not is_gas and any(phase and "g" in phase.split("/") for phase in phases):
            raise ValueError("The fluid must stay in one phase across the path. Gas–liquid flow requires a two-phase model.")

    # Express gas loss coefficients at fixed density so the correlations use
    # Reynolds number based on mass flux. The gas march uses local pressure.
    gas_rt = R * temperature_k * 1000 / chemical.MW if is_gas else None
    if is_gas:
        rho = mean_pressure / gas_rt

    def friction_factor(reynolds):
        reynolds = max(reynolds, 1e-12)
        return Churchill_1977(reynolds, eD=0) if is_gas else functions.friction_factor(reynolds)

    def bend_zeta(reynolds: float, radius_ratio: float, angle_deg: float) -> float:
        """Interpolate available 90° bend data, then scale for bend angle."""
        if radius_ratio <= 0 or angle_deg <= 0:
            raise ValueError("Bend radius and angle must be positive.")
        ratios = [2.26, 3.04, 6.53, 11.71]
        zetas = [functions.get_zeta_bend(max(reynolds, 10), ratio) for ratio in ratios]
        if radius_ratio <= ratios[0]:
            zeta_90 = zetas[0]
        elif radius_ratio >= ratios[-1]:
            zeta_90 = zetas[-1]
        else:
            for lower, upper, zeta_lower, zeta_upper in zip(ratios, ratios[1:], zetas, zetas[1:]):
                if lower <= radius_ratio <= upper:
                    fraction = (radius_ratio - lower) / (upper - lower)
                    zeta_90 = zeta_lower + fraction * (zeta_upper - zeta_lower)
                    break
        return zeta_90 * angle_deg / 90

    restriction_types = {"Barb", "LBarb", "Orifice", "Compression fitting"}
    tube_types = {"Straight tube", "Bend tube"}

    def upstream_connection_id(index: int) -> float | None:
        """Find the nearest known bore immediately upstream of a component."""
        for component in reversed(path_components[:index]):
            kind = component["type"]
            if kind in tube_types:
                return float(component["id_m"])
            if kind in restriction_types:
                return float(component["outlet_id_m"])
            if kind in {"Valve Cv", "Valve Kv"} and component.get("outlet_id_m") is not None:
                return float(component["outlet_id_m"])
            # Cv/Kv describes valve loss; its optional outlet bore may be unknown.
        return None

    def downstream_connection_id(index: int) -> float | None:
        """Find the nearest known bore immediately downstream of a component."""
        for component in path_components[index + 1:]:
            kind = component["type"]
            if kind in tube_types:
                return float(component["id_m"])
            if kind in restriction_types:
                return float(component["inlet_id_m"])
            if kind in {"Valve Cv", "Valve Kv"} and component.get("inlet_id_m") is not None:
                return float(component["inlet_id_m"])
            # Cv/Kv describes valve loss; its optional inlet bore may be unknown.
        return None

    def component_bore(component: dict[str, Any], side: str) -> float | None:
        """Return the actual bore at one end; never look past a component."""
        value = (component["id_m"] if component["type"] in tube_types
                 else component.get(f"{side}_id_m"))
        if value is None:
            return None
        diameter = float(value)
        if not math.isfinite(diameter) or diameter <= 0:
            raise ValueError("Connection IDs must be finite and positive.")
        return diameter


    interfaces = [
        (component_bore(upstream, "outlet"), component_bore(downstream, "inlet"))
        for upstream, downstream in zip(path_components, path_components[1:])
    ]

    def interface_loss(flow: float, from_id: float | None, to_id: float | None) -> float:
        """Abrupt transition loss, referenced to velocity in the smaller bore."""
        if from_id is None or to_id is None or from_id == to_id:
            return 0.0
        diameter = min(from_id, to_id)
        velocity = flow / (math.pi * diameter**2 / 4)
        reynolds = functions.reynolds_number(flow, diameter, rho, mu)
        if to_id < from_id:
            if reynolds <= 2000:
                zeta = functions.get_zeta_in(to_id, from_id, regime="laminar")
            elif reynolds >= 4000:
                zeta = functions.get_zeta_in(
                    to_id, from_id, regime="turbulent", Re=reynolds,
                )
            else:
                # The source chart has no transition-region curve. Approximate
                # it by connecting PRESSURE LOSSES at Re = 2000 and Re = 4000.
                laminar_zeta = functions.get_zeta_in(to_id, from_id, regime="laminar")
                turbulent_zeta = functions.get_zeta_in(
                    to_id, from_id, regime="turbulent", Re=4000,
                )
                if not all(math.isfinite(value) and value >= 0
                           for value in (laminar_zeta, turbulent_zeta)):
                    raise ValueError("Interface loss coefficient must be finite and non-negative.")

                velocity_2000 = 2000 * mu / (rho * diameter)
                velocity_4000 = 4000 * mu / (rho * diameter)
                loss_2000 = laminar_zeta * rho * velocity_2000**2 / 2
                loss_4000 = turbulent_zeta * rho * velocity_4000**2 / 2
                weight = (reynolds - 2000) / (4000 - 2000)
                return (1 - weight) * loss_2000 + weight * loss_4000
        else:
            zeta = functions.OutletDrag_coefficient(from_id, to_id)
        if not math.isfinite(zeta) or zeta < 0:
            raise ValueError("Interface loss coefficient must be finite and non-negative.")
        return zeta * rho * velocity**2 / 2

    def component_losses(flow: float):
        for index, component in enumerate(path_components, 1):
            kind = component["type"]
            raw_name = component.get("name")
            name = raw_name.strip() if isinstance(raw_name, str) else ""
            name = name or f"{kind} {index}"
            count = component.get("count", 1)
            if count != 1:
                raise ValueError(
                    f"{name}: each row must represent one component. "
                    "Add separate rows for repeated components."
                )
            loss, reynolds = 0.0, 0.0
            bore = None

            if kind == "Straight tube":
                diameter = float(component["id_m"])
                length = float(component["length_m"])
                if not math.isfinite(diameter) or diameter <= 0:
                    raise ValueError("Straight tube ID must be finite and positive.")
                if not math.isfinite(length) or length < 0:
                    raise ValueError("Straight tube length must be finite and non-negative.")
                reynolds = functions.reynolds_number(flow, diameter, rho, mu)
                bore = diameter
                if is_gas:
                    velocity = flow / (math.pi * diameter**2 / 4)
                    loss = friction_factor(reynolds) * length / diameter * rho * velocity**2 / 2
                else:
                    loss = functions.tube_loss(flow, rho, mu, diameter, length)

            elif kind == "Bend tube":
                diameter = float(component["id_m"])
                length = float(component.get("length_m", 0))
                if not math.isfinite(diameter) or diameter <= 0:
                    raise ValueError("Bend ID must be finite and positive.")
                if not math.isfinite(length) or length <= 0:
                    raise ValueError("Bend total tube length must be finite and positive.")
                velocity = flow / (math.pi * diameter**2 / 4)
                reynolds = functions.reynolds_number(flow, diameter, rho, mu)
                radius = float(component.get("bend_radius_m", 0))
                angle = float(component.get("bend_angle_deg", 90))
                if not all(math.isfinite(value) and value > 0 for value in (radius, angle)):
                    raise ValueError("Bend radius and angle must be finite and positive.")
                ratio = radius / diameter
                bore = diameter
                arc_length = radius * math.radians(angle)
                if length < arc_length and not math.isclose(length, arc_length, rel_tol=1e-9, abs_tol=1e-12):
                    raise ValueError(
                        f"{name}: total tube length must include the bend arc "
                        f"and be at least {arc_length * 1000:.6g} mm."
                    )
                friction = friction_factor(reynolds)
                loss = (
                    friction * length / diameter + bend_zeta(reynolds, ratio, angle)
                ) * rho * velocity**2 / 2

            elif kind in {"Barb", "Orifice", "LBarb", "Compression fitting"}:
                inlet_id = float(component["inlet_id_m"])
                outlet_id = float(component["outlet_id_m"])
                length = float(component.get("restrictor_length_m", 0))
                if (not all(math.isfinite(value) for value in (inlet_id, outlet_id, length))
                        or inlet_id <= 0 or outlet_id <= 0 or length < 0):
                    raise ValueError(f"{kind} inlet ID, outlet ID, and length must be valid.")

                # Approximate the whole fitting as one average-diameter bore.
                mean_id = (inlet_id + outlet_id) / 2
                bore = mean_id
                velocity = flow / (math.pi * mean_id**2 / 4)
                reynolds = functions.reynolds_number(flow, mean_id, rho, mu)
                friction = friction_factor(reynolds)
                friction_loss = friction * length / mean_id * rho * velocity**2 / 2

                bend_loss = 0.0
                if kind == "LBarb":
                    bend_loss = 1.15 * rho * velocity**2 / 2

                loss = friction_loss + bend_loss

            elif kind in {"Valve Cv", "Valve Kv"}:
                coefficient = float(component["valve_coefficient"])
                if not math.isfinite(coefficient) or coefficient <= 0:
                    raise ValueError("Valve Cv/Kv must be finite and greater than zero.")
                # Validate supplied bores even for a valve with no neighbors.
                component_bore(component, "inlet")
                component_bore(component, "outlet")
                

                reference_id = (component.get("inlet_id_m")
                                or component.get("outlet_id_m")
                                or upstream_connection_id(index - 1)
                                or downstream_connection_id(index - 1)
                            )

                if reference_id is not None:
                    reynolds = functions.reynolds_number(flow, reference_id, rho, mu)
                specific_gravity = rho / 997.0
                if kind == "Valve Cv":
                    loss = specific_gravity * (flow * 15_850.323 / coefficient) ** 2 * 6_894.757
                else:
                    loss = specific_gravity * (flow * 3600 / coefficient) ** 2 * 100_000
            else:
                raise ValueError(f"Unknown component type: {kind}")

            if not math.isfinite(loss) or loss < 0:
                raise ValueError(f"{name}: calculated pressure loss must be finite and non-negative.")
            yield {"Component": name, "Type": kind, "Re": reynolds}, bore, loss

    def losses(flow: float):
        total = 0.0
        rows = []
        for index, (row, _, loss) in enumerate(component_losses(flow)):
            if index > 0:
                loss += interface_loss(flow, *interfaces[index - 1])

            if index == len(path_components) - 1:
                # Every path discharges into a large volume, regardless of
                # whether its final component is a tube, fitting or valve.
                final_outlet_id = component_bore(path_components[-1], "outlet")
                if final_outlet_id is None:
                    raise ValueError(
                        "Enter the final valve's outlet ID to calculate discharge loss."
                    )
                outlet_area = math.pi * final_outlet_id**2 / 4
                outlet_velocity = flow / outlet_area
                outlet_loss = rho * outlet_velocity**2 / 2
                loss += outlet_loss

            if not math.isfinite(loss) or loss < 0:
                raise ValueError(f"{row['Component']}: calculated pressure loss must be finite and non-negative.")
            total += loss
            rows.append({**row, "ΔP (Pa)": loss})
        if not math.isfinite(total):
            raise ValueError("Total pressure loss must be finite.")
        return total, rows

    if is_gas:
        final_id = component_bore(path_components[-1], "outlet")
        if final_id is None:
            raise ValueError("Enter the final valve's outlet ID to calculate discharge loss.")
        outlet_area = math.pi * final_id**2 / 4
        thermal_speed = math.sqrt(gas_rt)
        has_valve = any(component["type"] in {"Valve Cv", "Valve Kv"} for component in path_components)
        gamma = chemical.isentropic_exponent if has_valve else None
        if has_valve and (gamma is None or not math.isfinite(gamma) or gamma <= 1):
            raise ValueError("Gas valve sizing requires a heat capacity ratio greater than one.")

        def march(mass_flow):
            outlet_critical = mass_flow * thermal_speed / outlet_area # the minimum static pressure the final bore can have
            outlet_static = max(pressure_outlet_pa, outlet_critical)  # takes the higher of the receiving pressure and that critical pressure
            pressure = outlet_static * math.exp(0.5 * (outlet_critical / outlet_static)**2) #converts the bore’s static pressure to the isothermal total pressure.
            rows = []
            choked = ["discharge"] if outlet_static > pressure_outlet_pa else []

            def passage(diameter, loss, location):
                nonlocal pressure
                area = math.pi * diameter**2 / 4
                critical = mass_flow * thermal_speed / area
                pressure, limited = _gas_passage_inlet(pressure, critical, 2 * mean_pressure * loss)
                if limited:
                    choked.append(location)

            flow = mass_flow / rho
            stages = list(component_losses(flow))
            for index in reversed(range(len(stages))):
                row, bore, loss = stages[index]
                downstream = pressure if rows else pressure_outlet_pa
                component = path_components[index]
                name = row["Component"]
                outlet_id = component_bore(component, "outlet")
                inlet_id = component_bore(component, "inlet")
                if outlet_id is not None and outlet_id != bore:
                    passage(outlet_id, 0, f"{name} outlet")
                if bore is None:
                    pressure, limited = _gas_valve_inlet(pressure, math.sqrt(mean_pressure * loss), gamma)
                    if limited:
                        choked.append(name)
                else:
                    passage(bore, loss, name)
                if inlet_id is not None and inlet_id != bore:
                    passage(inlet_id, 0, f"{name} inlet")
                if index > 0:
                    from_id, to_id = interfaces[index - 1]
                    if from_id is not None and to_id is not None and from_id != to_id:
                        passage(min(from_id, to_id), interface_loss(flow, from_id, to_id), f"entry to {name}")
                rows.append({**row, "ΔP (Pa)": max(0.0, pressure - downstream)})
            return pressure, rows[::-1], outlet_static, choked

        max_mass = pressure_inlet_pa * outlet_area / (math.sqrt(math.e) * thermal_speed)

        def pressure_residual(fraction):
            if fraction == 0:
                return -pressure_drop_pa
            return march(fraction * max_mass)[0] - pressure_inlet_pa

        # A critical discharge at the inlet pressure bounds even a zero-length path.
        mass_flow = max_mass * brentq(pressure_residual, 0, 1.000001, xtol=1e-14)
        calculated_inlet, breakdown, outlet_static, choked = march(mass_flow)
        total = calculated_inlet - pressure_outlet_pa
        if abs(calculated_inlet - pressure_inlet_pa) > max(1e-6, pressure_drop_pa * 1e-6):
            raise ValueError("Unable to converge to pressure balance. Check gas inputs and flow-regime correlations.")

        warnings = []
        if choked:
            warnings.append("Choked gas flow predicted at " + ", ".join(dict.fromkeys(reversed(choked))) + ".")
        if has_valve:
            warnings.append("Gas valves are approximated as equivalent nozzles using Cv/Kv. Manufacturer gas-sizing data are needed for valve-specific choking limits.")
        for component, row in zip(path_components, breakdown):
            warnings.extend(bend_range_warnings(component, row["Re"]))

        flow = mass_flow * gas_rt / pressure_inlet_pa
        return {
            "flow_m3_s": flow, "flow_l_min": flow * 60_000, "total_loss_pa": total,
            "mass_flow_kg_s": mass_flow,
            "standard_flow_l_min": standard_flow_l_min(flow * 60_000, pressure_inlet_pa, temperature_k),
            "outlet_flow_l_min": mass_flow * gas_rt / outlet_static * 60_000,
            "outlet_static_pressure_pa": outlet_static,
            "density_kg_m3": rho, "viscosity_pa_s": mu, "breakdown": breakdown, "warnings": warnings,
        }

    # At zero flow, losses are zero. Do not evaluate the hydraulic helpers at
    # zero: their laminar friction factors contain 64 / Re.
    lower, upper = 0.0, 0.01
    max_flow_m3_s = 10.0
    upper_loss = losses(upper)[0]
    while upper_loss < pressure_drop_pa and upper < max_flow_m3_s:
        upper = min(upper * 2, max_flow_m3_s)
        upper_loss = losses(upper)[0]
    if upper_loss < pressure_drop_pa:
        raise ValueError(
            "Unable to bracket a flow solution within the search limit "
            f"({max_flow_m3_s:g} m³/s). Check path resistance and pressure inputs."
        )
    # Stop on pressure balance, not just a narrow flow interval: friction
    # correlations can have discontinuities at flow-regime boundaries.
    tolerance_pa = max(1e-6, pressure_drop_pa * 1e-6)
    for _ in range(80):
        flow = (lower + upper) / 2
        total, breakdown = losses(flow)
        residual_pa = pressure_drop_pa - total
        if abs(residual_pa) <= tolerance_pa:
            break
        if total < pressure_drop_pa:
            lower = flow
        else:
            upper = flow
    # Reuse the last evaluation for validation and the returned breakdown.
    if abs(residual_pa) > tolerance_pa:
        raise ValueError(
            "Unable to converge to pressure balance: "
            f"available ΔP = {pressure_drop_pa:.6g} Pa, "
            f"calculated loss = {total:.6g} Pa, "
            f"residual = {residual_pa:.6g} Pa "
            f"(tolerance {tolerance_pa:.6g} Pa). "
            "Check component inputs and flow-regime correlations."
        )
    # Assess Re only at the accepted solution, never during trial evaluations.
    warnings = []
    for component, row in zip(path_components, breakdown):
        warnings.extend(bend_range_warnings(component, row["Re"]))
    return {
        "flow_m3_s": flow, "flow_l_min": flow * 60_000, "total_loss_pa": total,
        "density_kg_m3": rho, "viscosity_pa_s": mu, "breakdown": breakdown,
        "warnings": warnings,
    }
