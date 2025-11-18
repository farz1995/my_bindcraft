#!/usr/bin/env python
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import argparse, csv, os, re, shutil
from functions import (
    perform_input_check, load_json_settings, perform_advanced_settings_check,
    load_af2_models, generate_directories, generate_dataframe_labels,
    create_dataframe, generate_filter_pass_csv, insert_data, validate_design_sequence,
    calculate_clash_score, calc_ss_percentage, score_interface, target_pdb_rmsd,
    unaligned_rmsd, calculate_averages, check_filters, ensure_pyrosetta_initialized,
)
from colabdesign import mk_afdesign_model, clear_mem
from functions.colabdesign_utils import predict_binder_complex


def clean_seq(s: str) -> str:
    return re.sub(r"[^A-Z]", "", s.upper())


def load_list(path: Path):
    return [l.strip() for l in path.read_text(encoding="utf-8").splitlines() if l.strip()]


def ensure_csvs(root: Path, labels_tuple, filters_json: str):
    trajectory_labels, design_labels, final_labels = labels_tuple
    create_dataframe(root / "trajectory_stats.csv", trajectory_labels)
    create_dataframe(root / "mpnn_design_stats.csv", design_labels)
    create_dataframe(root / "final_design_stats.csv", final_labels)
    generate_filter_pass_csv(root / "failure_csv.csv", filters_json)


def main(args):
    # settings
    settings_path, filters_path, advanced_path = perform_input_check(args)
    _, advanced_settings, filters = load_json_settings(settings_path, filters_path, advanced_path)
    bindcraft_folder = Path(__file__).resolve().parent.parent
    advanced_settings = perform_advanced_settings_check(advanced_settings, bindcraft_folder)
    ensure_pyrosetta_initialized(advanced_settings)
    if args.recycles is not None:
        advanced_settings["num_recycles_validation"] = int(args.recycles)
    design_models, prediction_models, multimer_validation = load_af2_models(
        advanced_settings["use_multimer_design"]
    )
    trajectory_labels, design_labels, final_labels = generate_dataframe_labels()

    # IO
    survivors = load_list(Path(args.id_list))  # binder IDs
    binder_dir = Path(args.binders)            # binder_plddt
    target_dir = Path(args.targets)            # target_plddt
    out_root   = Path(args.design_root); out_root.mkdir(parents=True, exist_ok=True)

    # map binder_id -> (target_id, binder_seq)
    binder_to_meta = {}
    with open(args.csv, newline="", encoding="utf-8") as fh:
        r = csv.DictReader(fh)
        for row in r:
            binder_id = row[args.binder_id_col].strip()
            target_id = row[args.target_id_col].strip()
            binder_seq = clean_seq(row[args.binder_seq_col])
            target_chain = row.get(args.target_chain_col, "").strip() or "A"
            if binder_id:
                binder_to_meta[binder_id] = (target_id, binder_seq, target_chain)

    # eval survivors
    done = 0
    accepted = 0
    for binder_id in survivors:
        if args.limit and done >= args.limit:
            break
        if binder_id not in binder_to_meta:
            continue

        target_id, binder_seq, target_chain = binder_to_meta[binder_id]
        length = len(binder_seq)
        binder_pdb = binder_dir / f"{binder_id}.pdb"
        target_pdb = target_dir / f"{target_id}.pdb"
        if not binder_pdb.exists():
            print(f"[skip] binder pdb missing: {binder_pdb}")
            continue
        if not target_pdb.exists():
            print(f"[skip] target pdb missing: {target_pdb}")
            continue

        print(f"[{done+1}] Evaluating binder {binder_id} vs target {target_id} (chain {target_chain})")
        print(f"     binder pdb: {binder_pdb}")
        print(f"     target pdb: {target_pdb}")
        print(f"     binder sequence ({length} aa): {binder_seq}")

        sid = binder_id  # sample key
        design_dir = out_root / sid
        design_paths = generate_directories(str(design_dir))
        ensure_csvs(design_dir, (trajectory_labels, design_labels, final_labels), args.filters)
        design_name = f"{sid}_complex"
        failure_csv = design_dir / "failure_csv.csv"

        clear_mem()
        complex_model = mk_afdesign_model(
            protocol="binder",
            num_recycles=advanced_settings["num_recycles_validation"],
            data_dir=advanced_settings["af_params_dir"],
            use_multimer=multimer_validation,
            use_initial_guess=advanced_settings["predict_initial_guess"],
            use_initial_atom_pos=advanced_settings["predict_bigbang"],
        )
        # targets from esmfold are single-chain, use A
        complex_model.prep_inputs(
            pdb_filename=str(target_pdb),
            chain=target_chain,
            binder_len=length,
            rm_target_seq=advanced_settings["rm_template_seq_predict"],
            rm_target_sc=advanced_settings["rm_template_sc_predict"],
        )

        print("  -> running AF2 complex prediction")
        print(f"     binder sequence: {binder_seq}")
        print(f"     target chain: {target_chain}")
        print(f"     length: {length}")
        # print(f"     binder pdb: {binder_pdb}")
        # print(f"     target pdb: {target_pdb}")
        print(f"     prediction models: {prediction_models}")
        # print(f"     advanced settings: {advanced_settings}")
        # print(f"     filters: {filters}")
        print(f"     design paths: {design_paths}")
        mpnn_complex_stats, pass_af2 = predict_binder_complex(
            complex_model, binder_seq, design_name,
            str(target_pdb), target_chain, length, str(binder_pdb),
            prediction_models, advanced_settings, filters, design_paths, failure_csv,
            save_failed_complex=True
        )
        if not pass_af2:
            print("     AF2 filters failed; skipping PyRosetta scoring")
            done += 1
            continue

        binder_chain = "B"
        for model_num in prediction_models:
            complex_pdb = Path(design_paths["MPNN"]) / f"{design_name}_model{model_num+1}.pdb"
            complex_relaxed = Path(design_paths["MPNN/Relaxed"]) / f"{design_name}_model{model_num+1}.pdb"
            if not complex_pdb.exists():
                continue

            num_clash_u = calculate_clash_score(str(complex_pdb))
            num_clash_r = calculate_clash_score(str(complex_relaxed))
            iface_scores, iface_AA, iface_res = score_interface(str(complex_relaxed), binder_chain)
            alpha, beta, loops, alpha_i, beta_i, loops_i, i_plddt, ss_plddt = \
                calc_ss_percentage(str(complex_pdb), advanced_settings, binder_chain)
            rmsd_site = unaligned_rmsd(str(binder_pdb), str(complex_pdb), "A", binder_chain)
            tgt_rmsd  = target_pdb_rmsd(str(complex_pdb), str(target_pdb), target_chain)

            mpnn_complex_stats[model_num+1].update({
                'i_pLDDT': i_plddt, 'ss_pLDDT': ss_plddt,
                'Unrelaxed_Clashes': num_clash_u, 'Relaxed_Clashes': num_clash_r,
                'Binder_Energy_Score': iface_scores['binder_score'],
                'Surface_Hydrophobicity': iface_scores['surface_hydrophobicity'],
                'ShapeComplementarity': iface_scores['interface_sc'],
                'PackStat': iface_scores['interface_packstat'],
                'dG': iface_scores['interface_dG'], 'dSASA': iface_scores['interface_dSASA'],
                'dG/dSASA': iface_scores['interface_dG_SASA_ratio'],
                'Interface_SASA_%': iface_scores['interface_fraction'],
                'Interface_Hydrophobicity': iface_scores['interface_hydrophobicity'],
                'n_InterfaceResidues': iface_scores['interface_nres'],
                'n_InterfaceHbonds': iface_scores['interface_interface_hbonds'],
                'InterfaceHbondsPercentage': iface_scores['interface_hbond_percentage'],
                'n_InterfaceUnsatHbonds': iface_scores['interface_delta_unsat_hbonds'],
                'InterfaceUnsatHbondsPercentage': iface_scores['interface_delta_unsat_hbonds_percentage'],
                'InterfaceAAs': iface_AA,
                'Interface_Helix%': alpha_i, 'Interface_BetaSheet%': beta_i, 'Interface_Loop%': loops_i,
                'Binder_Helix%': alpha, 'Binder_BetaSheet%': beta, 'Binder_Loop%': loops,
                'Hotspot_RMSD': rmsd_site, 'Target_RMSD': tgt_rmsd
            })

        # averages row in BindCraft format
        mpnn_avg = calculate_averages(mpnn_complex_stats, handle_aa=True)
        model_numbers = range(1, 6)
        stats_labels = ['pLDDT','pTM','i_pTM','pAE','i_pAE','i_pLDDT','ss_pLDDT',
                        'Unrelaxed_Clashes','Relaxed_Clashes','Binder_Energy_Score',
                        'Surface_Hydrophobicity','ShapeComplementarity','PackStat','dG','dSASA',
                        'dG/dSASA','Interface_SASA_%','Interface_Hydrophobicity',
                        'n_InterfaceResidues','n_InterfaceHbonds','InterfaceHbondsPercentage',
                        'n_InterfaceUnsatHbonds','InterfaceUnsatHbondsPercentage','Interface_Helix%',
                        'Interface_BetaSheet%','Interface_Loop%','Binder_Helix%','Binder_BetaSheet%',
                        'Binder_Loop%','InterfaceAAs','Hotspot_RMSD','Target_RMSD']
        seq_notes = validate_design_sequence(
            binder_seq,
            mpnn_avg.get('Relaxed_Clashes', None),
            advanced_settings
        )

        row = [design_name, advanced_settings["design_algorithm"], length, None, None, None,
               binder_seq, None, None, None]
        for lab in stats_labels:
            row.append(mpnn_avg.get(lab, None))
            for m in model_numbers:
                row.append(mpnn_complex_stats.get(m, {}).get(lab, None))
        row.extend([
            "0h 0m 0s", seq_notes,
            Path(args.settings).stem,
            Path(args.filters).stem,
            Path(args.advanced).stem
        ])

        print(
            f"     metrics: pLDDT={mpnn_avg.get('pLDDT', None)}, "
            f"i_pTM={mpnn_avg.get('i_pTM', None)}, dG={mpnn_avg.get('dG', None)}"
        )

        insert_data(design_dir / "mpnn_design_stats.csv", row)

        # choose best model by pLDDT and copy to Accepted if passes filters
        best_m, best_plddt = None, -1.0
        for m in model_numbers:
            val = mpnn_complex_stats.get(m, {}).get('pLDDT', None)
            if val is not None and val > best_plddt:
                best_plddt, best_m = val, m
        if check_filters(row, design_labels, filters) is True and best_m is not None:
            best_relaxed = Path(design_paths["MPNN/Relaxed"]) / f"{design_name}_model{best_m}.pdb"
            if best_relaxed.exists():
                shutil.copy(best_relaxed, design_paths["Accepted"])
            insert_data(design_dir / "final_design_stats.csv", [''] + row)
            accepted += 1
            print("     passed filters → Accepted")
        else:
            print("     failed filters")

        done += 1

    print(f"Finished {done} evaluations, {accepted} accepted. Outputs in {out_root}")


def build_parser():
    parser = argparse.ArgumentParser(
        description="Evaluate pre-generated binders against targets using BindCraft scoring."
    )
    parser.add_argument("--csv", required=True, help="Path to joined_results.csv")
    parser.add_argument("--id-list", required=True, help="Path to survivor_ids.txt (binder IDs)")
    parser.add_argument("--binders", required=True, help="Directory containing binder PDBs (binder_plddt)")
    parser.add_argument("--targets", required=True, help="Directory containing target PDBs (target_plddt)")
    parser.add_argument("--design-root", required=True, help="Output directory for evaluation runs")
    parser.add_argument("--settings", required=True, help="Settings JSON (only metadata is used)")
    parser.add_argument("--filters", default="./settings_filters/default_filters.json")
    parser.add_argument("--advanced", default="./settings_advanced/default_4stage_multimer.json")
    parser.add_argument("--recycles", type=int, default=2, help="Number of AF2 recycles during evaluation")
    parser.add_argument("--limit", type=int, default=None, help="Max number of binders to evaluate")
    parser.add_argument("--binder-id-col", default="predicted_binder_id",
                        help="Column name for binder IDs in CSV")
    parser.add_argument("--target-id-col", default="target_id",
                        help="Column name for target IDs in CSV")
    parser.add_argument("--binder-seq-col", default="predicted_binder",
                        help="Column name for binder sequences in CSV")
    parser.add_argument("--target-chain-col", default="target_chain",
                        help="Column name for target chain specification in CSV (e.g., 'A' or 'L,R')")
    return parser


if __name__ == "__main__":
    # If no CLI args are given, use the provided command as the built-in defaults.
    if len(sys.argv) == 1:
        class Args:
            pass

        args = Args()
        args.csv = "samples/joined_results.csv"
        args.id_list = "samples/survivor_ids.txt"
        args.binders = "samples/binder_plddt"
        args.targets = "samples/target_plddt"
        args.design_root = "eval_plddt"
        args.settings = "settings_target/custom_eval_template.json"
        args.filters = "settings_filters/default_filters.json"
        args.advanced = "settings_advanced/default_4stage_multimer.json"
        args.recycles = 2
        args.limit = 200
        args.binder_id_col = "predicted_binder_id"
        args.target_id_col = "target_id"
        args.binder_seq_col = "predicted_binder"
        args.target_chain_col = "target_chain"
        main(args)
    else:
        parser = build_parser()
        main(parser.parse_args())
