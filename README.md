# Size Ratio ($g_c$) Analytical Predictor for Polydisperse Branched Polymers

A Python desktop application for computing the universal conformational size ratio $g_c$ of polydisperse branched polymers (with a primary implementation for $f$-arm star polymers) within the **continuous chain model** using the **Douglas-Freed (DF) approximation**.

This tool accompanies the theoretical and numerical study:
> **Polydispersity manifestation on conformational properties of star polymers**  
> O. Kalyuzhnyi and K. Haydukivska  
> *Yukhnovskii Institute for Condensed Matter Physics of the National Academy of Sciences of Ukraine, Lviv, Ukraine*

---

## Overview & Physical Model

The universal size ratio $g_c$ compares the mean-square radius of gyration $\langle R_g^2 \rangle$ of a branched polymer to that of a linear polymer chain with the same number-averaged molecular mass:

$$g_c = \frac{\overline{\langle R_{g,\mathrm{topology}}^2 \rangle}}{\langle R_{g,\mathrm{linear}}^2 \rangle}$$

### Theoretical Framework
1. **Schulz-Zimm Arm-Length Distribution:**  
   Arm-length polydispersity is modeled by sampling relative arm lengths $x_i = L_i / L_n$ independently from the Schulz-Zimm distribution:
   $$P(x) = \frac{k^k x^{k-1} e^{-kx}}{\Gamma(k)}$$
   where $k$ is the dispersity shape parameter related to the polydispersity index by $\mathrm{PDI} = 1 + \frac{1}{k}$ ($k \to \infty$ recovers the monodisperse limit, $\mathrm{PDI} = 1$).

2. **Continuous Chain Model & Douglas-Freed (DF) Approximation:**  
   Within first-order perturbation theory in excluded-volume interactions ($d = 3$), the size ratio is evaluated using the Douglas-Freed approximation:
   
   $$g_c = \frac{\overline{\langle R_{g,\mathrm{star},0}^2 \rangle}}{\langle R_{g,\mathrm{chain},0}^2 \rangle}$$, \, $$\frac{1 + \overline{\alpha(\{L_i\})_{\mathrm{star}}}}{1 + \overline{\alpha(\{L_i\})_{\mathrm{chain}}}}, \qquad \overline{\alpha(\{L_i\})} = \frac{3}{32}\overline{B(\{L_i\}, d=3)} - \frac{1}{4}$$
   
   accounting for one-, two-, and three-chain excluded-volume contributions across star arms.

4. **Numerical Monte Carlo Averaging Over Polydispersity:**  
   Because analytical integration over $\{L_i\}$ introduces divergences as $L_i \to 0$, the application performs batch Monte Carlo sampling over the Schulz-Zimm distribution until the running relative standard error of the mean ($\mathrm{RSEM} = \mathrm{SEM} / \mathrm{Mean}$) reaches the user-defined threshold (`target_rsem`).

---

## Features

- **Interactive Tkinter GUI** with background worker threading so the interface stays responsive during large sample runs.
- **Live Convergence Tracking** displaying total samples ($N$), running mean, standard error of the mean ($\mathrm{SEM}$), and relative standard error ($\mathrm{RSEM}$).
- **Graceful Interruption** via a **Stop** button that halts batch sampling cleanly and reports current statistics.
- **Extensible Architecture Selector** (`Star`, `Ring`, `Comb`, `Pom-Pom`) structured to support additional polymer topologies.

---

## Requirements

- Python 3.10+
- `numpy`
- `matplotlib` (optional, if rendering LaTeX formulas in the GUI)
- `tkinter` (included with standard Python installations on Windows and macOS; on Linux install via `python3-tk`)

Install dependencies:

```bash
pip install numpy matplotlib
```

---

## Project Structure

```text
.
├── main.py          # Tkinter GUI application (AveragingApp)
├── Functions.py     # Analytical DF expressions (e.g., g_c_DF_star) & batch averaging routine
└── README.md        # Project documentation
```

---

## Usage

Run the application from the terminal:

```bash
python main.py
```

### Input Parameters

| Parameter | Description | Default |
| :--- | :--- | :--- |
| **Number of arms $f$** | Functionality (integer number of arms, $f \ge 1$) of the star polymer. | `3` |
| **Schulz-Zimm parameter $k$** | Shape parameter controlling arm polydispersity ($\mathrm{PDI} = 1 + 1/k$). | `1.0` |
| **Target RSEM** | Stopping criterion for relative standard error of the mean ($\mathrm{SEM} / \mathrm{Mean}$). | `1e-3` |
| **Batch size** | Number of random polymer realizations evaluated per batch. | `1000` |
| **Architecture** | Polymer topology (`Star`, `Ring`, `Comb`, `Pom-Pom`). | `Star` |

Click **Run Averaging** to begin sampling, and **Stop** at any time to terminate early.

---

## Citation

If you use this software or the analytical results in your research, please cite:

```bibtex
@article{Kalyuzhnyi2026Polydispersity,
  title   = {Polydispersity manifestation on conformational properties of star polymers},
  author  = {Kalyuzhnyi, O. and Haydukivska, K.},
  institution = {Yukhnovskii Institute for Condensed Matter Physics of the National Academy of Sciences of Ukraine},
  year    = {2026}
}
```
