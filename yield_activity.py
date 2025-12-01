"""
Console tool to compute thick-target yield and activity for specified
projectile–target combinations. Input parameters are provided using
named command-line options (e.g. --target Sc45 --projectile p ...).

All comments and messages are written in British English.
"""

import sys
import math
import argparse


# ---------------------------------------------------------
# Physical constants
# ---------------------------------------------------------

NA = 6.02214076e23               # Avogadro constant [1/mol]
e_charge = 1.602176634e-19       # Elementary charge [C]

# 44Ti half-life
T_HALF_YEARS = 59.1
SEC_PER_YEAR = 365.25 * 24 * 3600
T_HALF_SEC = T_HALF_YEARS * SEC_PER_YEAR
LAMBDA = math.log(2.0) / T_HALF_SEC  # Decay constant [1/s]


# ---------------------------------------------------------
# Allowed projectile–target combinations
# ---------------------------------------------------------

ALLOWED = {
    "p":     ["Sc45"],
    "d":     ["Sc45"],
    "alpha": ["Ca42", "Ca43", "Ca44"],
    "Li7":   ["Ca40"],
}

# Molar masses [g/mol] of isotopes
MOLAR_MASS = {
    "Sc45": 44.955908,
    "Ca40": 39.962590,
    "Ca42": 41.958618,
    "Ca43": 42.958767,
    "Ca44": 43.955482,
}


# ---------------------------------------------------------
# Load table file (two columns: energy, value)
# ---------------------------------------------------------

def load_table(filename: str):
    """
    Load a two-column table from a text file.

    Lines starting with '#' or empty lines are ignored.
    The first column is interpreted as energy [MeV],
    the second as a generic value (cross-section, stopping power, etc.).
    """
    E = []
    V = []
    try:
        with open(filename, "r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.split()
                if len(parts) < 2:
                    continue
                try:
                    E.append(float(parts[0]))
                    V.append(float(parts[1]))
                except ValueError:
                    print(
                        f"Warning: could not parse line in {filename}: {line}",
                        end="",
                    )
                    continue
    except FileNotFoundError:
        print(f"Error: could not open file '{filename}'.")
        return None, None

    if len(E) < 2:
        print(f"Error: file '{filename}' contains too few data points.")
        return None, None

    # Ensure increasing energies
    for i in range(1, len(E)):
        if E[i] <= E[i - 1]:
            print(
                f"Error: energies in '{filename}' are not strictly increasing."
            )
            return None, None

    return E, V


# ---------------------------------------------------------
# Linear interpolation
# ---------------------------------------------------------

def interp(E, V, x: float) -> float:
    """
    Piecewise-linear interpolation for a monotonic grid E.
    Values outside the table range are clamped to the edge values.
    """
    if x <= E[0]:
        E0, V0 = E[0], V[0]
        E1, V1 = E[1], V[1]
        slope = (V1 - V0) / (E1 - E0)
        V_extrap = V0 + slope * (x - E0)
        return max(0.0, V_extrap)
    if x >= E[-1]:
        return V[-1]

    lo = 0
    hi = len(E) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if E[mid] == x:
            return V[mid]
        if E[mid] < x:
            lo = mid
        else:
            hi = mid

    t = (x - E[lo]) / (E[hi] - E[lo])
    return V[lo] * (1.0 - t) + V[hi] * t


# ---------------------------------------------------------
# Simpson integration for Y
# ---------------------------------------------------------

def integrate_Y(
    Ein: float,
    Eout: float,
    sigma_E,
    sigma_V,
    stop_E,
    stop_V,
    NA_over_M: float,
    Nsteps: int = 2000,
) -> float:
    """
    Compute the thick-target yield

        Y = (N_A / M) ∫ [sigma(E) / S(E)] dE,

    where:
      - sigma(E) is in mb (converted here to cm^2),
      - S(E) is the mass stopping power in MeV * cm^2 / g,
      - E is in MeV.

    The stopping tables provided by SRIM are assumed to be in
    MeV / (mg/cm^2) and are converted internally to MeV * cm^2 / g.
    """
    if Nsteps % 2 != 0:
        raise ValueError("Nsteps must be even for Simpson integration.")

    lo = min(Ein, Eout)
    hi = max(Ein, Eout)
    h = (hi - lo) / Nsteps

    def f(E):
        # Cross-section: mb -> cm^2
        sigma_mb = interp(sigma_E, sigma_V, E)
        sigma_cm2 = sigma_mb * 1.0e-27

        # Stopping power from SRIM: MeV / (mg/cm^2)
        S_srim = interp(stop_E, stop_V, E)

        # Convert to mass stopping power: MeV * cm^2 / g
        S_mass = S_srim * 1.0e3

        if S_mass <= 0.0:
            raise ValueError("Non-positive stopping power encountered.")
        return NA_over_M * (sigma_cm2 / S_mass)

    total = f(lo) + f(hi)
    for i in range(1, Nsteps):
        x = lo + i * h
        if i % 2 == 0:
            total += 2.0 * f(x)
        else:
            total += 4.0 * f(x)

    return (h / 3.0) * total


# ---------------------------------------------------------
# Main
# ---------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Compute thick-target yield and EOB activity for selected "
            "projectile–target combinations."
        )
    )

    parser.add_argument(
        "--target",
        required=True,
        help="Target isotope (e.g. Sc45, Ca40, Ca42, Ca43, Ca44)",
    )
    parser.add_argument(
        "--material",
        help=(
            "Chemical form for calcium targets: Ca, CaO or CaCO3. "
            "Ignored for scandium targets."
        ),
    )
    parser.add_argument(
        "--projectile",
        required=True,
        help="Projectile (p, d, alpha, Li7)",
    )
    parser.add_argument(
        "--model",
        help=(
            "Optional cross-section model name. "
            "If provided, sigma_<projectile>_<target>_<model>.dat is used. "
            "If omitted, sigma_<projectile>_<target>.dat is used."
        ),
    )
    parser.add_argument(
        "--E_in",
        type=float,
        required=True,
        help="Incident energy E_in [MeV]",
    )
    parser.add_argument(
        "--E_out",
        type=float,
        required=True,
        help="Exit energy E_out [MeV]",
    )
    parser.add_argument(
        "--current",
        type=float,
        required=True,
        help="Beam current [uA]",
    )
    parser.add_argument(
        "--time",
        type=float,
        required=True,
        help="Irradiation time [hours]",
    )

    args = parser.parse_args()

    target = args.target
    material = args.material
    projectile = args.projectile
    E_in = args.E_in
    E_out = args.E_out
    I_uA = args.current
    t_h = args.time

    # Validate projectile–target combination
    if projectile not in ALLOWED or target not in ALLOWED[projectile]:
        print("Error: unsupported projectile–target combination.")
        if projectile in ALLOWED:
            print(f"Allowed targets for '{projectile}': {ALLOWED[projectile]}")
        else:
            print(f"Projectile '{projectile}' is not recognised.")
        sys.exit(1)

    # Validate energies
    if E_in <= E_out:
        print("Error: E_in must be greater than E_out.")
        sys.exit(1)

    # Validate beam current
    if I_uA <= 0.0:
        print("Error: beam current must be positive.")
        sys.exit(1)

    # Validate irradiation time
    if t_h <= 0.0:
        print("Error: irradiation time must be positive.")
        sys.exit(1)

    # Determine matrix / material label
    if target.startswith("Sc"):
        matrix_suffix = ""
        if material is not None:
            print(
                "Note: --material option is ignored for scandium targets."
            )

    elif target.startswith("Ca"):
        if material is None:
            # Default to elemental calcium if not specified
            print(
                "Note: no material specified for calcium target; "
                "assuming elemental Ca."
            )
            matrix_suffix = ""
        else:
            if material not in ("Ca", "CaO", "CaCO3"):
                print(
                    "Error: unsupported material for calcium target. "
                    "Use Ca, CaO or CaCO3."
                )
                sys.exit(1)
            # For elemental Ca we keep the old filename convention
            matrix_suffix = "" if material == "Ca" else f"_{material}"
    else:
        print(f"Error: unsupported target '{target}'.")
        sys.exit(1)

    # Validate molar mass
    if target not in MOLAR_MASS:
        print(f"Error: molar mass for target '{target}' is not defined.")
        sys.exit(1)

    M = MOLAR_MASS[target]
    NA_over_M = NA / M

    # File names:
    #  - cross-sections depend on isotope, projectile, and optionally model
    #  - stopping powers depend on isotope, projectile, and optionally material
    if args.model:
        model_lower = args.model.lower()
        sigma_file = (
            f"data/cross_sections/sigma_{projectile}_{target}_"
            f"{model_lower}.dat"
        )
    else:
        sigma_file = f"data/cross_sections/sigma_{projectile}_{target}.dat"

    stop_file = (
        f"data/stopping_powers/stopping_{projectile}_{target}"
        f"{matrix_suffix}.dat"
    )

    print(f"Cross-section file   : {sigma_file}")
    print(f"Stopping-power file  : {stop_file}")

    sigma_E, sigma_V = load_table(sigma_file)
    stop_E, stop_V = load_table(stop_file)

    if sigma_E is None or stop_E is None:
        sys.exit(1)

    # Check overlapping energy coverage
    minE = max(sigma_E[0], stop_E[0])
    maxE = min(sigma_E[-1], stop_E[-1])
    if E_in > maxE:
        print(
            "Error: requested energy range lies outside the available tables."
        )
        print(f"Tables cover [{minE} , {maxE}] MeV.")
        sys.exit(1)

    # Compute yield
    try:
        Y = integrate_Y(
            E_in,
            E_out,
            sigma_E,
            sigma_V,
            stop_E,
            stop_V,
            NA_over_M,
        )
    except ValueError as e:
        print(f"Error during integration: {e}")
        sys.exit(1)
    except ZeroDivisionError:
        print("Error: division by zero encountered during integration.")
        sys.exit(1)
    except FloatingPointError as e:
        print(f"Floating-point error during integration: {e}")
        sys.exit(1)

    # Compute activities
    I_amp = I_uA * 1.0e-6
    t_sec = t_h * 3600.0

    A_sat_Bq = (I_amp / e_charge) * Y
    A_EOB_Bq = A_sat_Bq * (1.0 - math.exp(-LAMBDA * t_sec))

    print("\n--- Results ---\n")
    print(f"Projectile       : {projectile}")
    print(f"Target           : {target}")
    if target.startswith("Ca"):
        if material is None:
            print("Material         : Ca (elemental)")
        else:
            print(f"Material         : {material}")
    if args.model:
        print(f"Cross-section model : {args.model.lower()}")
    else:
        print("Cross-section model : default")
    print(f"Energy range     : {E_in} -> {E_out} MeV")
    print(f"Beam current     : {I_uA} uA")
    print(f"Irradiation time : {t_h} h")
    print(f"Molar mass       : {M} g/mol\n")

    print(f"Yield Y                = {Y:.6e} atoms/projectile")
    print(f"Saturation activity    = {A_sat_Bq*1.0e-6:.6e} MBq")
    print(f"Activity at EOB        = {A_EOB_Bq*1.0e-6:.6e} MBq")


if __name__ == "__main__":
    main()
