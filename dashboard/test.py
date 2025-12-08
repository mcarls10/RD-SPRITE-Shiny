import pandas as pd
import tempfile
import subprocess
import os
import base64
from pathlib import Path

# --- Function to test ---
def run_rna_dna_pipeline(batch_name: str, rna_list: list[str], bin_size: int = 1000, tmpdir: Path | None = None):
    """Run RNA-DNA analysis using local BindCompare explore.py."""

    # --- Config paths ---
    bindcompare_repo = Path(__file__).parent / "bindcompare"
    bindexplore_exe = bindcompare_repo / "bindcompare" / "explore.py"
    if not bindexplore_exe.exists():
        raise FileNotFoundError(f"Cannot find explore.py at {bindexplore_exe}")

    rna_dir = "./clusters"
    batch_to_cluster = {
        "Batch 1 Male (2.5)": os.path.join(rna_dir, "EXP1_S2_2_5_DPM_RPM.bedgraph"),
        "Batch 1 Male (5)": os.path.join(rna_dir, "EXP1_S2_5_DPM_RPM.bedgraph"),
        "Batch 1 Female (2.5)": os.path.join(rna_dir, "EXP1_KC_2_5_DPM_RPM.bedgraph"),
        "Batch 1 Female (5)": os.path.join(rna_dir, "EXP1_KC_5_DPM_RPM.bedgraph"),
        "Batch 2 Male (5)": os.path.join(rna_dir, "EXP2_S2_5_DPM_RPM.bedgraph"),
        "Batch 2 Male (10)": os.path.join(rna_dir, "EXP2_S2_10_DPM_RPM.bedgraph"),
        "Batch 2 Female (5)": os.path.join(rna_dir, "EXP2_KC_5_DPM_RPM.bedgraph"),
        "Batch 2 Female (10)": os.path.join(rna_dir, "EXP2_KC_10_DPM_RPM.bedgraph")
    }

    if batch_name not in batch_to_cluster:
        raise ValueError(f"Unrecognized batch name: {batch_name}")
    bedgraph_path = batch_to_cluster[batch_name]
    if not os.path.exists(bedgraph_path):
        raise FileNotFoundError(f"Dataset file not found: {bedgraph_path}")

    print(f"[INFO] Using dataset: {bedgraph_path}")

    # --- Use persistent tmpdir if provided ---
    if tmpdir is None:
        tmpdir_context = tempfile.TemporaryDirectory()
        tmpdir = Path(tmpdir_context.__enter__())
    else:
        tmpdir = Path(tmpdir)
        tmpdir.mkdir(exist_ok=True)

    print(f"[INFO] Using temporary directory: {tmpdir}")

    # --- Load and filter bedgraph ---
    df = pd.read_csv(
        bedgraph_path,
        sep="\t",
        names=["Chromosome", "Start", "End", "Gene_Name", "Contact_Frequency"]
    )

    bed_files = []
    for label in rna_list:
        filtered = df[df["Gene_Name"].str.contains(label, na=False)]
        if not filtered.empty:
            out_path = tmpdir / f"{label.replace(':', '_')}.bed"
            filtered[["Chromosome", "Start", "End", "Contact_Frequency"]].to_csv(
                out_path, sep="\t", header=False, index=False
            )
            bed_files.append(out_path)
            print(f"[INFO] Wrote temporary BED for {label} ({len(filtered)} rows)")

    if not bed_files:
        raise ValueError("No RNAs matched any entries in the dataset.")

    # --- Run explore.py ---
    cmd = [
        "python", str(bindexplore_exe),
        "-s", str(bin_size),
        "-n", batch_name.replace(" ", "_"),
        "-b"
    ] + [str(b) for b in bed_files] + [
        "-o", str(tmpdir) 
    ]

    print("[INFO] Running:", " ".join(cmd))
    result = subprocess.run(cmd, capture_output=True, text=True)

    print("Subprocess stdout:", result.stdout)
    print("Subprocess stderr:", result.stderr)
    print("Return code:", result.returncode)
    print("Temp dir contents:", list(tmpdir.iterdir()))
    print("PNG files found:", list(tmpdir.glob("*_explore.png")))
    print("CSV files found:", list(tmpdir.glob("*_explore.csv")))

    if result.returncode != 0:
        print("❌ explore.py failed")
        return None

    # --- Capture output files ---
    png_files = list(tmpdir.glob("*_explore.png"))
    csv_files = list(tmpdir.glob("*_explore.csv"))

    if not png_files or not csv_files:
        raise RuntimeError("Expected BindCompare outputs not found.")

    png_path = png_files[0]
    csv_path = csv_files[0]

    with open(png_path, "rb") as f:
        heatmap_b64 = base64.b64encode(f.read()).decode("utf-8")
    csv_df = pd.read_csv(csv_path, index_col=0)

    return {"heatmap_b64": heatmap_b64, "csv_df": csv_df}

# --- Test the function ---
if __name__ == "__main__":
    batch = "Batch 2 Male (5)"
    selected_RNAs = ["ABCD", "ACC", "Acn"]
    persistent_tmpdir = "/tmp/test_bindcompare"
    
    result = run_rna_dna_pipeline(batch, selected_RNAs, tmpdir=persistent_tmpdir)

    print("\n--- Pipeline result ---")
    if result:
        print("CSV preview:")
        print(result["csv_df"].head())
        print("Heatmap base64 length:", len(result["heatmap_b64"]))
    else:
        print("Pipeline returned None")
