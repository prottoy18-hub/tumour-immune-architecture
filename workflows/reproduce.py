"""Reproduce the cohort analyses and export result tables and figures."""
import argparse, subprocess, sys, zipfile, hashlib, shutil
import pandas as pd
from pathlib import Path
def publish_tables(out):
    dest = out / "publication/results"
    dest.mkdir(parents=True, exist_ok=True)
    mapping = {
        "basel/survival_model_fit.csv": "basel_survival_fit.csv",
        "basel/survival_coefficients.csv": "basel_survival_coefficients.csv",
        "basel/survival_cv_folds.csv": "basel_survival_cv.csv",
        "basel/marker_audit.csv": "basel_marker_audit.csv",
        "audit/benchmark_metrics.csv": "keren_classification.csv",
        "keren/class_medians.csv": "keren_class_medians.csv",
        "audit/paired_bootstrap.csv": "keren_bootstrap.csv",
    }
    for source, name in mapping.items():
        shutil.copyfile(out / source, dest / name)
    excluded = pd.read_csv(out / "keren/excluded_samples.csv")
    excluded["reason"] = excluded["reason"].str.replace(
        r"Original publication excludes noisy patient \d+",
        "Original publication excludes noisy tissue", regex=True)
    excluded.groupby("reason", sort=True).agg(
        n_samples=("n_cells", "size"), n_cells=("n_cells", "sum")
    ).reset_index()[["n_samples", "n_cells", "reason"]].to_csv(
        dest / "keren_exclusions.csv", index=False)
    expected = set(mapping.values()) | {
        "keren_exclusions.csv", "cohort_summary.csv", "basel_spatial_metrics.csv"}
    actual = {p.name for p in dest.iterdir()}
    if actual != expected:
        raise ValueError(f"Unexpected publication inventory: {actual ^ expected}")


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--mibi",type=Path,required=True)
    p.add_argument("--basel",type=Path,required=True)
    p.add_argument("--out",type=Path,default=Path("local_results"))
    a=p.parse_args()
    root=Path(__file__).resolve().parents[1]; w=root/"workflows"
    out=a.out.resolve(); out.mkdir(parents=True,exist_ok=True)
    with a.mibi.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!="5ccb0a52ca8686490ce8c9a36900eefa77f2942a456bfe856f4e4aeb32bbe633":
            raise ValueError("Unexpected MIBI archive checksum")
    def run(name,*args):
        subprocess.run([sys.executable,str(w/name),*map(str,args)],check=True)
    run("keren_original.py",a.mibi.resolve(),"--out",out/"keren")
    # Package the MIBI intermediate results for the comparator workflow.
    with zipfile.ZipFile(out/"local_pilot.zip","w",compression=zipfile.ZIP_DEFLATED) as z:
        for f in (out/"keren").glob("*"):
            z.write(f,"mibi_reconstruction/results/"+f.name)
    run("keren_comparators.py",out/"local_pilot.zip","--out",out/"audit")
    run("extract_basel.py",a.basel.resolve(),"--out",out/"basel")
    run("validate_basel.py","--metadata",out/"basel/basel_metadata.csv.gz","--keren-metrics",out/"keren/patient_metrics.csv","--out",out/"basel")
    run("build_assets.py","--keren",out/"keren/patient_metrics.csv","--basel",out/"basel/basel_patient_metrics.csv",
        "--cells",out/"basel/basel_metadata.csv.gz","--audit",out/"audit","--cv",out/"basel/survival_cv_folds.csv","--out",out/"publication")
    publish_tables(out)
    run("verify_release.py","--local-results",out)
    print("Completed. Local results and regenerated assets:",out)
if __name__=="__main__": main()
