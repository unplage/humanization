#!/usr/bin/env python3
"""Conditional amino-acid probabilities from ProteinMPNN.

Given a structure and a list of chain positions, print
``P(amino acid | backbone, all other wild-type residues)`` for each requested
position. Positions are **1-based indices inside the requested chain**, which is
the same space ``tools/ptm_exposure`` reports as ``res_num``.

This script must run under an interpreter that has ``torch`` and a ProteinMPNN
checkout on ``sys.path`` (see ``--proteinmpnn-dir``). The forward pass has to
score every position with the full wild-type context visible; the ProteinMPNN
copy bundled with ThermoMPNN does exactly that, and upstream ProteinMPNN's
``--save_probs`` CLI produces the same quantity.

Usage:
    python mpnn_conditional.py --pdb s.pdb --chains H,L --positions 104,105 \
        --proteinmpnn-dir ~/ThermoMPNN \
        --weights ~/ThermoMPNN/vanilla_model_weights/v_48_020.pt

Output (stdout, JSON):
    {"positions": {"104": {"E": 0.143, "S": 0.117, ...}, "105": {...}}}
"""

from __future__ import annotations

import argparse
import json
import os
import sys

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"


def main() -> int:
    parser = argparse.ArgumentParser(description="ProteinMPNN conditional probabilities at chosen positions")
    parser.add_argument("--pdb", required=True)
    parser.add_argument("--chains", required=True,
                        help="comma separated context chains, e.g. H,L (order defines the concatenation)")
    parser.add_argument("--target-chain", required=True, help="chain the positions refer to")
    parser.add_argument("--positions", required=True, help="comma separated 1-based positions in --target-chain")
    parser.add_argument("--proteinmpnn-dir", required=True, help="checkout containing protein_mpnn_utils.py")
    parser.add_argument("--weights", required=True, help="e.g. v_48_020.pt")
    parser.add_argument("--k-neighbors", type=int, default=48)
    args = parser.parse_args()

    import torch

    sys.path.insert(0, os.path.abspath(os.path.expanduser(args.proteinmpnn_dir)))
    from protein_mpnn_utils import ProteinMPNN, parse_PDB, tied_featurize  # noqa: E402

    chains = [c.strip() for c in args.chains.split(",") if c.strip()]
    if args.target_chain not in chains:
        raise SystemExit(f"--target-chain {args.target_chain} not in --chains {chains}")
    positions = [int(p) for p in args.positions.split(",") if p.strip()]

    torch.set_grad_enabled(False)
    batch = parse_PDB(args.pdb, input_chain_list=chains)
    chain_dict = {batch[0]["name"]: ([], chains)}   # nothing to design: keep the wild type fixed
    out = tied_featurize(batch, torch.device("cpu"), chain_dict, ca_only=False)
    X, S, mask, chain_M, chain_encoding_all, residue_idx = out[0], out[1], out[2], out[4], out[5], out[12]

    # tied_featurize concatenates the chains in the given order; translate the
    # target-chain position into an index of that concatenation.
    offset = 0
    for chain in chains:
        if chain == args.target_chain:
            break
        offset += len(batch[0]["seq_chain_" + chain])

    model = ProteinMPNN(num_letters=21, node_features=128, edge_features=128, hidden_dim=128,
                        num_encoder_layers=3, num_decoder_layers=3, k_neighbors=args.k_neighbors,
                        augment_eps=0.0, dropout=0.0, ca_only=False)
    checkpoint = torch.load(os.path.expanduser(args.weights), map_location="cpu")
    model.load_state_dict(checkpoint.get("model_state_dict", checkpoint))
    model.eval()

    _, _, log_probs = model(X, S, mask, chain_M, residue_idx, chain_encoding_all, torch.randn(S.shape))
    probs = log_probs.exp()[0].numpy()
    seq = batch[0]["seq"]

    result = {}
    for pos in positions:
        idx = offset + pos - 1
        if not 0 <= idx < len(seq):
            raise SystemExit(f"position {pos} outside chain {args.target_chain}")
        row = probs[idx]
        if abs(float(row[:20].sum()) - 1.0) > 0.05:
            raise SystemExit("forward pass did not return a normalised conditional distribution")
        result[str(pos)] = {aa: round(float(row[i]), 4) for i, aa in enumerate(ALPHABET)}

    json.dump({"positions": result, "context_chains": chains, "target_chain": args.target_chain}, sys.stdout)
    return 0


if __name__ == "__main__":
    sys.exit(main())
