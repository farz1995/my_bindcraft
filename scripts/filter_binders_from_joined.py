#!/usr/bin/env python
import argparse, csv, re, shutil
from pathlib import Path

def clean_seq(s: str) -> str:
    return re.sub(r"[^A-Z]", "", s.upper())

def read_avg_plddt_from_pdb(pdb_path: Path) -> float:
    vals = []
    with pdb_path.open() as fh:
        for line in fh:
            if not line.startswith("ATOM"): continue
            if line[12:16].strip() != "CA": continue
            try:
                b = float(line[60:66])
            except:
                continue
            vals.append(b)
    if not vals:
        return 0.0
    avg = sum(vals) / len(vals)
    if avg > 1.5:  # convert 0-100 to 0-1 if needed
        avg /= 100.0
    return avg

def main(args):
    joined = Path(args.joined)
    pdb_dir = Path(args.pdb_dir)  # binder PDBs (protein_<binder_id>.pdb)
    out_ids = Path(args.out_ids)
    out_csv = Path(args.out_csv)
    out_ids.parent.mkdir(parents=True, exist_ok=True)
    out_csv.parent.mkdir(parents=True, exist_ok=True)

    survivors, rows_out = [], []

    with joined.open(newline="", encoding="utf-8") as fh:
        r = csv.DictReader(fh)
        for row in r:
            target_id = row["target_id"].strip()
            binder_id = row["predicted_binder_id"].strip()
            binder_seq = clean_seq(row["predicted_binder"])
            L = len(binder_seq)
            if args.min_length and L < args.min_length: 
                continue
            if args.max_length and L > args.max_length:
                continue

            # binder PDB (protein_<binder_id>.pdb)
            pdb = pdb_dir / f"{binder_id}.pdb"
            if not pdb.exists():
                # also try basename in case binder_id already includes 'protein_'
                candidate = pdb_dir / f"{binder_id}.pdb"
                if candidate.exists():
                    pdb = candidate
            if not pdb.exists():
                continue

            avg_plddt = read_avg_plddt_from_pdb(pdb)
            if avg_plddt >= args.min_avg_plddt:
                survivors.append(binder_id)
                rows_out.append({
                    "binder_Id": binder_id,
                    "target_id": target_id,
                    "Length": L,
                    "avg_pLDDT": round(avg_plddt, 3),
                })

    # write outputs
    with out_csv.open("w", newline="", encoding="utf-8") as fw:
        w = csv.DictWriter(fw, fieldnames=["binder_Id","target_id","Length","avg_pLDDT"])
        w.writeheader()
        for r in rows_out:
            w.writerow(r)
    out_ids.write_text("\n".join(survivors), encoding="utf-8")

    # optional: copy corresponding target and binder PDBs
    # Targets: prefer <target_id>_target.pdb; fallback to <binder_id>_target.pdb
    if args.targets_dir and args.targets_out_dir:
        src_t = Path(args.targets_dir)
        dst_t = Path(args.targets_out_dir)
        dst_t.mkdir(parents=True, exist_ok=True)
        copied_t, missing_t = 0, 0
        # Build a quick map from binder_Id to target_id for survivors
        b2t = {r["binder_Id"]: r["target_id"] for r in rows_out}
        for binder_id in survivors:
            target_id = b2t.get(binder_id, None)
            if target_id is None:
                missing_t += 1
                continue
            # try target-id based filename first
            src_pdb = src_t / f"{target_id}.pdb"
            if not src_pdb.exists():
                # fallback to binder-id based filename
                fallback = src_t / f"{binder_id}.pdb"
                if fallback.exists():
                    src_pdb = fallback
            if src_pdb.exists():
                shutil.copy2(src_pdb, dst_t / src_pdb.name)
                copied_t += 1
            else:
                missing_t += 1
        print(f"Copied {copied_t} target PDBs to {dst_t} (missing {missing_t})")

    if args.binders_out_dir:
        dst_b = Path(args.binders_out_dir)
        dst_b.mkdir(parents=True, exist_ok=True)
        copied_b, missing_b = 0, 0
        for binder_id in survivors:
            src_pdb = pdb_dir / f"{binder_id}.pdb"
            if src_pdb.exists():
                shutil.copy2(src_pdb, dst_b / src_pdb.name)
                copied_b += 1
            else:
                missing_b += 1
        print(f"Copied {copied_b} binder PDBs to {dst_b} (missing {missing_b})")

    print(f"Kept {len(survivors)} binders. Wrote:\n - {out_ids}\n - {out_csv}")

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--joined", required=True, help="samples/joined_results.csv")
    p.add_argument("--pdb-dir", required=True, help="folder with binder PDBs (protein_<binder_id>.pdb)")
    p.add_argument("--out-ids", required=True, help="survivor_ids.txt")
    p.add_argument("--out-csv", required=True, help="survivors_monomer_metrics.csv")
    p.add_argument("--min-avg-plddt", type=float, default=0.70)
    p.add_argument("--min-length", type=int, default=30)
    p.add_argument("--max-length", type=int, default=150)
    p.add_argument("--targets-dir", default=None, help="source dir of target pdbs (<target_id>_target.pdb; fallback <binder_id>_target.pdb)")
    p.add_argument("--targets-out-dir", default=None, help="dest dir for survivors' targets (e.g., samples/target_plddt)")
    p.add_argument("--binders-out-dir", default=None, help="dest dir for survivors' binders (e.g., samples/binder_plddt)")
    args = p.parse_args()
    main(args)




    # after manuscript done, run script below to copy pdbs "
    # mkdir -p samples/target_plddt

# while read -r id; do
#   src="samples/reduced_target/${id}_target.pdb"
#   if [ -f "$src" ]; then
    # cp -n "$src" samples/target_plddt/
#   else
    # echo "missing: $src"
#   fi
# done < samples/survivor_ids.txt"