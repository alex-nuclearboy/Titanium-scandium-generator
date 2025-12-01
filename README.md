# Thick-Target Yield and Activity Calculator

Console tool for computing thick-target yields and end-of-bombardment (EOB) activities for various projectile-target combinations relevant to the production of <sup>44</sup>Ti.

## 1. Purpose

This program computes:
- Thick-target yield
- Saturation activity
- Activity at the end of bombardment (EOB)

based on:

- Cross-section tables
- SRIM stopping-power tables
- Beam current and irradiation time

It supports several projectile–target combinations and optional model selection for cross-sections.

## 2. Physics Background

### 2.1 Thick-Target Yield

The thick-target (integrated) yield is defined as:

$$
Y = \frac{N_A}{M} \int_{E_{\text{out}}}^{E_{\text{in}}} 
    \frac{\sigma(E)}{S(E)}\, dE,
$$

where:
| Symbol             | Meaning                                               |
| ------------------ | ----------------------------------------------------- |
| $$N_A$$            | Avogadro constant                                     |
| $$M$$              | Molar mass of the target isotope (g/mol)              |
| $$\sigma(E)$$      | Cross-section (mb → converted to cm² inside the code) |
| $$S(E)$$           | Mass stopping power (MeV·cm²/g)                       |
| $$E_{\text{in}}$$  | Projectile energy at target entrance                  |
| $$E_{\text{out}}$$ | Projectile energy at target exit                      |

### 2.2 Saturation and EOB Activity

$$
A_{\text{sat}} ​= \frac{I}{e}​Y,
$$

$$
A_{\text{EOB}} ​= A_{\text{sat}}(1 - e^{-\lambda t}),
$$

where:
| Symbol             | Meaning                                               |
| ------------------ | ----------------------------------------------------- |
| $$I$$              | Beam current                                          |
| $$e$$              | Elementary charge                                     |
| $$\lambda$$        | Decay constant (for <sup>44</sup>Ti)                  |
| $$t$$              | Irradiation time                                      |

## 3. Input Data

All files are stored inside:

    data/
        cross_sections/
            sigma_<projectile>_<target>.dat
            sigma_<projectile>_<target>_<model>.dat
        stopping_power/
            stopping_<projectile>_<target>.dat
            stopping_<projectile>_<target>_<material>.dat

Multiple theoretical/empirical models for cross-sections may exist, e.g.:

    sigma_p_Sc45.dat        # TENDL-2023 data
    sigma_p_Sc45_iaea.dat   # IAEA recomended values

For calcium targets, the chemical matrix changes the stopping power, e.g.:

    stopping_alpha_Ca42.dat         # Ca (elemental)
    stopping_alpha_Ca42_CaO.dat     # CaO
    stopping_alpha_Ca42_CaCO3.dat   # CaCO3

## 4. Projectile–Target Combinations

Allowed combinations:


| Projectile         | Allowed Targets                                       |
| ------------------ | ----------------------------------------------------- |
| p                  | <sup>45</sup>Sc                                       |
| d                  | <sup>45</sup>Sc                                       |
| α                  | <sup>42</sup>Ca, <sup>43</sup>Ca, <sup>44</sup>Ca     |

## 5. Command-Line Arguments

### 5.1 Required arguments

| Argument           | Meaning                                               |
| ------------------ | ----------------------------------------------------- |
| ``--projectile``   | p, d, alpha                                           |
| ``--target``       | Isotope, e.g. Sc45, Ca44                              |
| ``--E_in``         | Entrance energy [MeV]                                 |
| ``--E_out``        | Exit energy [MeV]                                     |
| ``--current``      | Beam current [µA]                                     |
| ``--time``         | Irradiation time [hours]                              |

### 5.2 Optional arguments

| Argument           | Meaning                                               |
| ------------------ | ----------------------------------------------------- |
| ``--material``     | Ca, CaO, CaCO3 (only for Ca targets)                  |
| ``--model``        | Cross-section model                                   |

## 6. Usage Examples

### 6.1 Proton-induced <sup>44</sup>Ti production

    python3 yield_activity.py \
        --projectile p \
        --target Sc45 \
        --E_in 30 \
        --E_out 12 \
        --current 20 \
        --time 60

### 6.2 Deuteron-induced <sup>44</sup>Ti production with IAEA recomended cross-section values

    python3 yield_activity.py \
        --projectile d \
        --target Sc45 \
        --model iaea \
        --E_in 50 \
        --E_out 19 \
        --current 20 \
        --time 60

### 6.3 Alpha particles on Ca-42 carbonate

    python3 yield_activity.py \
        --projectile alpha \
        --target Ca43 \
        --material CaCO3 \
        --E_in 50 \
        --E_out 27.5 \
        --current 50 \
        --time 60

## 7. Output Example

    Cross-section file   : data/cross_sections/sigma_p_Sc45.dat
    Stopping-power file  : data/stopping_powers/stopping_p_Sc45.dat

    --- Results ---

    Projectile       : p
    Target           : Sc45
    Cross-section model : default
    Energy range     : 30.0 -> 12.0 MeV
    Beam current     : 20.0 uA
    Irradiation time : 60.0 h
    Molar mass       : 44.955908 g/mol

    Yield Y                = 4.010663e-04 atoms/projectile
    Saturation activity    = 5.006517e+04 MBq
    Activity at EOB        = 4.018889e+00 MBq
