import csv
import os
import numpy as np
import matplotlib.pyplot as plt


def simulate_double_slit(eta_values: list[float], x_points: int = 500) -> dict:
    """
    Simuleaza distributia de intensitate pe ecran in experimentul cu dubla fanta
    in functie de parametrul de masurare which-path eta in [0, 1].
    eta = 0 -> fara masuratoare (interferenta pura)
    eta = 1 -> masuratoare completa (comportament clasic)
    """
    x = np.linspace(-10.0, 10.0, x_points)
    slit_sep = 2.0      
    slit_width = 0.6   
    wavelength = 1.0    
    screen_dist = 10.0  

    beta = (np.pi * slit_width * x) / (wavelength * screen_dist)
    envelope = np.sinc(beta / np.pi) ** 2

    delta_phi = (2 * np.pi * slit_sep * x) / (wavelength * screen_dist)

    results = {"x": x, "profiles": {}, "metrics": []}

    for eta in eta_values:
        coherence = 1.0 - eta
        intensity = envelope * (1.0 + coherence * np.cos(delta_phi))
        intensity = intensity / np.trapezoid(intensity, x)
        results["profiles"][eta] = intensity

        center_mask = (x >= -1.5) & (x <= 1.5)
        i_max = np.max(intensity[center_mask])
        i_min = np.min(intensity[center_mask])
        visibility = (i_max - i_min) / (i_max + i_min)
        distinguishability = np.sqrt(1.0 - coherence**2)
        englert_sum = visibility**2 + distinguishability**2

        results["metrics"].append({
            "eta": eta,
            "coherence": round(coherence, 4),
            "visibility_V": round(float(visibility), 4),
            "distinguishability_D": round(float(distinguishability), 4),
            "V2_plus_D2": round(float(englert_sum), 4)
        })

    return results


def export_experiment_1(results: dict, output_dir: str = "results"):
    os.makedirs(output_dir, exist_ok=True)

    csv_metrics_path = os.path.join(output_dir, "exp1_which_path_metrics.csv")
    with open(csv_metrics_path, mode="w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=["eta", "coherence", "visibility_V", "distinguishability_D", "V2_plus_D2"])
        writer.writeheader()
        writer.writerows(results["metrics"])

    csv_dist_path = os.path.join(output_dir, "exp1_screen_distributions.csv")
    etas = list(results["profiles"].keys())
    with open(csv_dist_path, mode="w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["x"] + [f"P_eta_{eta}" for eta in etas])
        for i, x_val in enumerate(results["x"]):
            row = [round(float(x_val), 4)] + [round(float(results["profiles"][eta][i]), 6) for eta in etas]
            writer.writerow(row)

    plt.figure(figsize=(10, 5))
    for eta, profile in results["profiles"].items():
        plt.plot(results["x"], profile, label=f"η = {eta} (coerență = {1-eta:.2f})")
    plt.title("Tranzitia Unda-Corpuscul in Experimentul cu Dubla Fanta (Decoerenta Which-Path)")
    plt.xlabel("Pozitia pe ecran (x)")
    plt.ylabel("Densitatea de probabilitate P(x)")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "exp1_interference_decoherence.png"), dpi=150)
    plt.close()


if __name__ == "__main__":
    etas = [0.0, 0.25, 0.5, 0.75, 1.0]
    res = simulate_double_slit(etas)
    export_experiment_1(res)
    print("Experimentul 1 finalizat. Rezultate salvate in folderul 'results/'.")
    for m in res["metrics"]:
        print(m)