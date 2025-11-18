#!/usr/bin/env python
import argparse, csv, re
from pathlib import Path
import torch
from tqdm import tqdm
from esm import pretrained

def clean_sequence(seq: str) -> str:
    return re.sub(r"[^A-Z:/\-]", "", seq.upper()).replace("U","C")

def load_id_set(path: str):
    if not path: return None
    s = set()
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line: s.add(line)
    return s

@torch.inference_mode()
def main(args):
    out_dir = Path(args.out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    keep_ids = load_id_set(args.id_list)

    model, alphabet = pretrained.esmfold_v1()
    model = model.eval().to(args.device)

    with open(args.csv, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for idx, row in enumerate(tqdm(reader, desc="Targets")):
            if args.start is not None and idx < args.start: continue
            if args.stop is not None and idx >= args.stop: break

            sid = row.get("Id") or f"row_{idx}"
            if keep_ids is not None and sid not in keep_ids: continue

            seq = clean_sequence(row["input"])
            if not seq: continue

            out_pdb = out_dir / f"{sid}_target.pdb"
            if out_pdb.exists() and not args.overwrite: continue

            out_pdb.write_text(model.infer_pdb(seq))
            if args.flush_gpu_cache: torch.cuda.empty_cache()

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--id-list", default=None, help="survivor_ids.txt")
    ap.add_argument("--device", default="cuda:0")
    ap.add_argument("--start", type=int, default=None)
    ap.add_argument("--stop", type=int, default=None)
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--flush-gpu-cache", action="store_true")
    args = ap.parse_args()
    main(args)