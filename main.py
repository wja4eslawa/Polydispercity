import threading
import tkinter as tk
from tkinter import messagebox, ttk
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from Functions import *


class AveragingApp:
    def __init__(self, root: tk.Tk):
        self.root = root
        self.root.title("Size ratio g_c analytical prediction")
        self.root.geometry("460x490")
        self.root.resizable(False, False)

        self.stop_event = threading.Event()
        self.worker_thread = None

        self._build_ui()
    

    def _build_ui(self):
        main = ttk.Frame(self.root, padding=16)
        main.pack(fill=tk.BOTH, expand=True)


        model_info = (
            "Calculation of the ratio between squared gyration radius of "
            "polydisperse branched polymer and a squared gyration radius of "
            "a linear polymer with the same number averaged molecular mass "
            "calculated within continuous chain model using Douglas-Freed "
            "(DF) approximation (details in article)"
        )
        ttk.Label(
            main,
            text=model_info,
            wraplength=420,
            justify=tk.LEFT,
            foreground="#333333",
        ).grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 12))

        ttk.Label(main, text="Calculation Parameters", font=("TkDefaultFont", 10, "bold")).grid(
            row=1, column=0, columnspan=2, sticky="w", pady=(0, 10)
        )

        fields = [
            ("Number of arms f:", "f_var", "3"),
            ("Schulz-Zimm parameter k:", "k_var", "1.0"),
            ("Target_rsem:", "rsem_var", "1e-3"),
            ("batch_size:", "batch_var", "1000"),
        ]

        for idx, (label_text, attr_name, default_val) in enumerate(fields, start=2):
            ttk.Label(main, text=label_text).grid(row=idx, column=0, sticky="w", pady=4)
            var = tk.StringVar(value=default_val)
            setattr(self, attr_name, var)
            ttk.Entry(main, textvariable=var, width=24).grid(row=idx, column=1, sticky="ew", pady=4)
            
        architectures = ["Star", "Comb", "Pom-Pom"]
        ttk.Label(main, text="architecture:").grid(row=6, column=0, sticky="w", pady=4)
        self.architecture_var = tk.StringVar(value="Star")
        architecture_combo = ttk.Combobox(
            main,
            textvariable=self.architecture_var,
            values=architectures,
            state="readonly",
            width=22,
        )
        architecture_combo.grid(row=6, column=1, sticky="ew", pady=4)
            

        # Shift remaining row indices down by 1 (rows 7..10 instead of 6..9)
        btn_frame = ttk.Frame(main)
        btn_frame.grid(row=7, column=0, columnspan=2, pady=(12, 10), sticky="ew")

        self.run_btn = ttk.Button(btn_frame, text="Run Averaging", command=self.start_run)
        self.run_btn.pack(side=tk.LEFT, padx=(0, 8))

        self.stop_btn = ttk.Button(btn_frame, text="Stop", command=self.stop_run, state=tk.DISABLED)
        self.stop_btn.pack(side=tk.LEFT)

        ttk.Separator(main, orient=tk.HORIZONTAL).grid(row=8, column=0, columnspan=2, sticky="ew", pady=6)

        self.status_var = tk.StringVar(value="Status: Ready")
        ttk.Label(main, textvariable=self.status_var, font=("TkDefaultFont", 10, "bold")).grid(
            row=9, column=0, columnspan=2, sticky="w", pady=(2, 6)
        )

        self.results_text = tk.Text(main, height=7, width=50, state=tk.DISABLED, relief=tk.SOLID, borderwidth=1)
        self.results_text.grid(row=10, column=0, columnspan=2, sticky="nsew")

    def _set_output(self, lines: list[str]):
        self.results_text.config(state=tk.NORMAL)
        self.results_text.delete("1.0", tk.END)
        self.results_text.insert(tk.END, "\n".join(lines))
        self.results_text.config(state=tk.DISABLED)

    def _parse_inputs(self):
        raw_f = self.f_var.get().strip()
        try:
            f = int(raw_f)
        except ValueError:
            raise ValueError(f"Number of arms (f) must be a whole integer, got {raw_f!r}.")

        if f < 1:
            raise ValueError("Number of arms (f) must be at least 1.")
        k = float(self.k_var.get().strip())
        target_rsem = float(self.rsem_var.get().strip())
        batch_size = int(self.batch_var.get().strip())
        architecture = self.architecture_var.get().strip()

        if batch_size <= 0:
            raise ValueError("batch_size must be a positive integer.")
        if target_rsem <= 0:
            raise ValueError("target_rsem must be greater than 0.")
        
        g_c_DF={"Star":g_c_DF_Star, "Comb":g_c_DF_Comb, "Pom-Pom":g_c_DF_Pom_Pom}

        return f, k, target_rsem, batch_size, g_c_DF[architecture]

    def start_run(self):
        try:
            f, k, target_rsem, batch_size, g_c_DF_architecture = self._parse_inputs()
        except ValueError as exc:
            messagebox.showerror("Invalid Input", str(exc))
            return

        self.stop_event.clear()
        self.run_btn.config(state=tk.DISABLED)
        self.stop_btn.config(state=tk.NORMAL)
        self.status_var.set("Status: Running...")
        self._set_output(["Starting calculation..."])

        def on_progress(total_N, mean, sem, rsem):
            self.root.after(
                0,
                lambda: self._set_output([
                    f"Samples (N):  {total_N:,}",
                    f"Running Mean: {mean:.8g}",
                    f"Running SEM:  {sem:.8g}",
                    f"Running RSEM: {rsem:.8g}",
                ]),
            )

        def worker():
            try:
                mean, sem, total_N, reason = averaging(
                    f=f,
                    k=k,
                    analytical_prediction=g_c_DF_architecture,
                    target_rsem=target_rsem,
                    batch_size=batch_size,
                    stop_event=self.stop_event,
                    progress_callback=on_progress,
                )
                self.root.after(0, lambda: self._on_finished(mean, sem, total_N, reason))
            except Exception as exc:
                error_msg = str(exc)
                self.root.after(0, lambda msg=error_msg: self._on_error(msg))

        self.worker_thread = threading.Thread(target=worker, daemon=True)
        self.worker_thread.start()

    def stop_run(self):
        self.stop_event.set()
        self.status_var.set("Status: Stopping...")

    def _on_finished(self, mean, sem, total_N, reason):
        self.run_btn.config(state=tk.NORMAL)
        self.stop_btn.config(state=tk.DISABLED)
        self.status_var.set(f"Status: {reason}")

        if mean is not None and sem is not None:
            self._set_output([
                f"Final Mean:   {mean:.10g}",
                f"Final SEM:    {sem:.10g}",
                f"Total N:      {total_N:,}",
                f"Outcome:      {reason}",
            ])
        else:
            self._set_output([
                f"Total N:      {total_N:,}",
                f"Outcome:      {reason}",
            ])

    def _on_error(self, message: str):
        self.run_btn.config(state=tk.NORMAL)
        self.stop_btn.config(state=tk.DISABLED)
        self.status_var.set("Status: Error")
        self._set_output([f"Error: {message}"])
        messagebox.showerror("Execution Error", message)


if __name__ == "__main__":
    root = tk.Tk()
    app = AveragingApp(root)
    root.mainloop()
