from pathlib import Path

import csv
import math
import os
import random
import subprocess

import matplotlib.pyplot as plt
import numpy as np
from pymbar.timeseries import detect_equilibration
from config_utils import set_config_value


project_root = Path(__file__).resolve().parents[1]
config_file = project_root / "config" / "simulation.txt"
data_folder = project_root / "data" / "raw" / "harmonic"
parameters_file = data_folder / "parameters.txt"
results_folder = project_root / "results" / "double_well" / "parameter_sweep"
tables_folder = results_folder / "tables"
figures_folder = results_folder / "figures"

tables_folder.mkdir(parents=True, exist_ok=True)
figures_folder.mkdir(parents=True, exist_ok=True)

a_values = [0.1, 0.5, 1.0, 2.0]
eta_values = [0.001, 0.1, 1.0, 5.0]
replicate_count = 3
min_required_neff = 50.0  # Umbral mínimo de muestras efectivas no correlacionadas

algorithms = {
    "EULER_MARUYAMA": "euler",
    "RUNGE_KUTTA": "rk",
    "GJF": "gjf",
}

if os.name == "nt":
    simulation_program = project_root / "bin" / "simulation.exe"
else:
    simulation_program = project_root / "bin" / "simulation"

if not simulation_program.exists():
    raise RuntimeError("No se encuentra el ejecutable; compila primero la simulacion.")


def parse_key_values(text):
    values = {}
    for line in text.splitlines():
        content = line.split("#", maxsplit=1)[0].strip()
        if "=" in content:
            name, value = content.split("=", maxsplit=1)
            values[name.strip()] = value.strip()
    return values


def theoretical_potential_mean(A, kBT):
    if A <= 0.0 or kBT <= 0.0:
        raise ValueError("A y kBT deben ser positivos para double_well")

    x_limit = math.sqrt(1.0 + math.sqrt(40.0 * kBT / A))
    x_grid = np.linspace(-x_limit, x_limit, 20001)
    potential = A * (x_grid ** 2 - 1.0) ** 2
    weights = np.exp(-potential / kBT)
    partition_function = np.trapezoid(weights, x_grid)
    return np.trapezoid(potential * weights, x_grid) / partition_function


def relative_deviation(value, reference):
    return abs(value - reference) / abs(reference) * 100.0


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


original_config = config_file.read_text()
base_config = parse_key_values(original_config)
algorithm = base_config.get("algorithm", "GJF")
if algorithm not in algorithms:
    raise ValueError(f"Algoritmo desconocido en simulation.txt: {algorithm}")

dt = float(base_config.get("h", "0.001"))
total_time = float(base_config.get("totalTime", "1000.0"))
seed_setting = base_config.get("seed", "12345")
random_seeds = seed_setting.lower() == "random"
base_seed = None if random_seeds else int(seed_setting)
if dt <= 0.0 or total_time <= 0.0:
    raise ValueError("h y totalTime deben ser positivos")

simulation_results = []

try:
    for A in a_values:
        for eta in eta_values:
            for replicate in range(replicate_count):
                if random_seeds:
                    seed = random.randint(1, 2**31 - 1)
                else:
                    seed = base_seed + replicate * 11111
                run_config = set_config_value(original_config, "model", "DOUBLE_WELL")
                run_config = set_config_value(run_config, "algorithm", algorithm)
                run_config = set_config_value(run_config, "eta", f"{eta:.12g}")
                run_config = set_config_value(run_config, "A", f"{A:.12g}")
                run_config = set_config_value(run_config, "h", f"{dt:.12g}")
                run_config = set_config_value(run_config, "totalTime", f"{total_time:.12g}")
                run_config = set_config_value(run_config, "seed", str(seed))
                config_file.write_text(run_config)
                print(f"Simulando A={A:g}, eta={eta:g}, seed={seed}")

                result = subprocess.run(
                    [str(simulation_program)],
                    cwd=project_root,
                    capture_output=True,
                    text=True,
                )
                if result.returncode != 0:
                    raise RuntimeError(
                        f"Fallo para A={A:g}, eta={eta:g}, seed={seed}:\n"
                        f"{result.stdout}\n{result.stderr}"
                    )

                parameters = parse_key_values(parameters_file.read_text())
                model = int(float(parameters["model"]))
                if model != 2:
                    raise RuntimeError(
                        f"Se esperaba DOUBLE_WELL, pero el ejecutable uso model={model}."
                    )

                actual_A = float(parameters["A"])
                actual_eta = float(parameters["gamma"])
                kBT = float(parameters["kBT"])
                actual_dt = float(parameters["dt"])
                actual_total_time = float(parameters["totalTime"])
                data_file = data_folder / f"harmonic_{algorithms[algorithm]}.csv"
                data = np.atleast_2d(
                    np.loadtxt(data_file, delimiter=",", skiprows=1)
                )
                if len(data) < 2:
                    raise RuntimeError(f"Datos insuficientes para A={A:g}, eta={eta:g}.")
                if not np.all(np.isfinite(data)):
                    raise RuntimeError(
                        f"Hay valores no finitos para A={A:g}, eta={eta:g}."
                    )

                kinetic_start, kinetic_g, kinetic_neff = detect_equilibration(
                    data[:, 3]
                )
                potential_start, potential_g, potential_neff = detect_equilibration(
                    data[:, 4]
                )
                equilibration_start = max(kinetic_start, potential_start)
                if equilibration_start >= len(data) - 1:
                    raise RuntimeError(
                        f"No quedan suficientes muestras en equilibrio para "
                        f"A={A:g}, eta={eta:g}."
                    )

                # Control de muestras efectivas mínimas
                if kinetic_neff < min_required_neff or potential_neff < min_required_neff:
                    print(
                        f"  [AVISO] Muestras efectivas bajas para A={A:g}, eta={eta:g}, seed={seed}: "
                        f"N_eff(cin)={kinetic_neff:.1f}, N_eff(pot)={potential_neff:.1f}"
                    )

                equilibrium_data = data[equilibration_start:]
                mean_kinetic = float(np.mean(equilibrium_data[:, 3]))
                mean_potential = float(np.mean(equilibrium_data[:, 4]))
                kinetic_theory = 0.5 * kBT
                potential_theory = theoretical_potential_mean(actual_A, kBT)
                simulation_results.append({
                    "A": actual_A,
                    "eta": actual_eta,
                    "seed": seed,
                    "algorithm": algorithm,
                    "dt": actual_dt,
                    "totalTime": actual_total_time,
                    "kBT": kBT,
                    "kinetic_equilibration_start_index": kinetic_start,
                    "potential_equilibration_start_index": potential_start,
                    "equilibration_start_index": equilibration_start,
                    "equilibration_start_time": float(data[equilibration_start, 0]),
                    "kinetic_statistical_inefficiency": kinetic_g,
                    "potential_statistical_inefficiency": potential_g,
                    "kinetic_effective_samples": kinetic_neff,
                    "potential_effective_samples": potential_neff,
                    "equilibrium_samples": len(equilibrium_data),
                    "mean_kinetic": mean_kinetic,
                    "kinetic_theory": kinetic_theory,
                    "kinetic_deviation_percent": relative_deviation(
                        mean_kinetic, kinetic_theory
                    ),
                    "mean_potential": mean_potential,
                    "potential_canonical_theory": potential_theory,
                    "potential_deviation_from_canonical_percent": relative_deviation(
                        mean_potential, potential_theory
                    ),
                    "potential_kBT_over_2_reference": kinetic_theory,
                    "potential_deviation_from_kBT_over_2_percent": relative_deviation(
                        mean_potential, kinetic_theory
                    ),
                })
finally:
    config_file.write_text(original_config)


summary = []
for A in a_values:
    for eta in eta_values:
        runs = [
            row for row in simulation_results
            if math.isclose(row["A"], A) and math.isclose(row["eta"], eta)
        ]
        kinetic_values = [row["mean_kinetic"] for row in runs]
        potential_values = [row["mean_potential"] for row in runs]
        kinetic_mean = float(np.mean(kinetic_values))
        potential_mean = float(np.mean(potential_values))
        std_pot = float(np.std(potential_values, ddof=1)) if len(runs) > 1 else 0.0
        kinetic_theory = runs[0]["kinetic_theory"]
        potential_theory = runs[0]["potential_canonical_theory"]

        # Advertencia de posible falta de ergodicidad
        if potential_mean > 0 and (std_pot / potential_mean) > 0.10:
            print(
                f"[AVISO ERGODICIDAD] Alta dispersión entre réplicas para A={A:g}, eta={eta:g}: "
                f"std_potential={std_pot:.4f} (posible atrapamiento en pozo)."
            )

        summary.append({
            "A": A,
            "eta": eta,
            "replicates": len(runs),
            "mean_kinetic": kinetic_mean,
            "std_kinetic": float(np.std(kinetic_values, ddof=1)) if len(runs) > 1 else 0.0,
            "kinetic_theory": kinetic_theory,
            "kinetic_deviation_percent": relative_deviation(
                kinetic_mean, kinetic_theory
            ),
            "mean_potential": potential_mean,
            "std_potential": std_pot,
            "potential_canonical_theory": potential_theory,
            "potential_deviation_from_canonical_percent": relative_deviation(
                potential_mean, potential_theory
            ),
            "potential_kBT_over_2_reference": kinetic_theory,
            "potential_deviation_from_kBT_over_2_percent": relative_deviation(
                potential_mean, kinetic_theory
            ),
        })

write_csv(tables_folder / "double_well_energy_sweep.csv", simulation_results)
write_csv(tables_folder / "double_well_energy_summary.csv", summary)

fig, axes = plt.subplots(1, 2, figsize=(13, 5))
for eta in eta_values:
    rows = [row for row in summary if row["eta"] == eta]
    axes[0].errorbar(
        [row["A"] for row in rows],
        [row["mean_kinetic"] for row in rows],
        yerr=[row["std_kinetic"] for row in rows],
        marker="o",
        capsize=3,
        label=fr"Simulación, $\eta={eta:g}$",
    )
    axes[1].errorbar(
        [row["A"] for row in rows],
        [row["mean_potential"] for row in rows],
        yerr=[row["std_potential"] for row in rows],
        marker="o",
        capsize=3,
        label=fr"Simulación, $\eta={eta:g}$",
    )

theory_rows = [row for row in summary if row["eta"] == eta_values[0]]
kinetic_theory_value = theory_rows[0]["kinetic_theory"]
potential_theory_values = ", ".join(
    f"{row['A']:g}: {row['potential_canonical_theory']:.4g}"
    for row in theory_rows
)
axes[0].axhline(
    kinetic_theory_value,
    color="black",
    linestyle="--",
    label=fr"Teoría: $\langle E_{{cin}}\rangle=k_BT/2={kinetic_theory_value:.4g}$",
)
axes[1].plot(
    [row["A"] for row in theory_rows],
    [row["potential_canonical_theory"] for row in theory_rows],
    color="black",
    linestyle="--",
    marker="s",
    label=(
        r"Canónica: $\langle E_{pot}\rangle="
        r"\frac{\int U(x)e^{-U(x)/(k_BT)}\,dx}"
        r"{\int e^{-U(x)/(k_BT)}\,dx}$"
        "\n"
        rf"$U(x)=A(x^2-1)^2$; valores $(A:\langle E_{{pot}}\rangle)$: "
        f"{potential_theory_values}"
    ),
)
axes[1].axhline(
    theory_rows[0]["potential_kBT_over_2_reference"],
    color="gray",
    linestyle=":",
    label=(
        fr"Referencia armónica: $k_BT/2="
        f"{theory_rows[0]['potential_kBT_over_2_reference']:.4g}$"
    ),
)
axes[0].set_title("Energía cinética media")
axes[1].set_title("Energía potencial media")
for axis in axes:
    axis.set_xlabel("Parámetro $A$")
    axis.set_ylabel("Energía")
    axis.grid(True, alpha=0.3)
axes[0].legend()
axes[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(figures_folder / "double_well_mean_energies.png", dpi=300)
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(13, 5))
for eta in eta_values:
    rows = [row for row in summary if row["eta"] == eta]
    axes[0].plot(
        [row["A"] for row in rows],
        [row["kinetic_deviation_percent"] for row in rows],
        marker="o",
        label=fr"$\eta={eta:g}$",
    )
    axes[1].plot(
        [row["A"] for row in rows],
        [row["potential_deviation_from_canonical_percent"] for row in rows],
        marker="o",
        label=fr"$\eta={eta:g}$",
    )
# CORREGIDO: Se cerró el símbolo $ al final de la cadena
axes[0].set_title(r"Desviación de $\langle E_{cin}\rangle$ respecto a $k_BT/2$")
axes[1].set_title(
    r"Desviación de $\langle E_{pot}\rangle$ respecto a la integral canónica"
)
for axis in axes:
    axis.set_xlabel("Parámetro $A$")
    axis.set_ylabel("Desviación relativa (%)")
    axis.grid(True, alpha=0.3)
    axis.legend(title=r"Amortiguamiento $\eta$")
fig.tight_layout()
fig.savefig(figures_folder / "double_well_energy_deviations.png", dpi=300)
plt.close(fig)

print("Barrido completado.")
print(f"Tablas: {tables_folder}")
print(f"Figuras: {figures_folder}")