"""Export the antibody/TCR language models to ONNX, for per-residue likelihoods in the page.

AbLang2 and TCRLang (Olsen, Moal & Deane; https://github.com/oxpig/AbLang2, BSD-3) are
paired masked language models: given a heavy and a light chain (β and α for TCRs) they give
a score for every amino acid at every position. The page uses the score of the residue that
is actually there, to colour the alignment and flag unlikely ones.

The exported graph maps tokens [1, L] (int64) to log-probabilities [1, L, vocab] (float32),
so the page only tokenizes and reads values off. Weights are quantized to int8, which takes
each model from about 160 MB to 45 MB; the scores change by far less than the colouring steps.

Usage: python scripts/export_plm.py [--out web/models] [--int8/--no-int8]

Writes <out>/{ablang2,tcrlang}.onnx and adds a "plm" section to <out>/models.json.
Run it with `pixi run models`, which exports the structure models too.
"""
import argparse
import json
import os
import sys

import torch

MODELS = {
    # name: (ablang2 model id, what it is for)
    "ablang2": ("ablang2-paired", "antibody"),
    "tcrlang": ("tcrlang-paired", "tcr"),
}
MAX_LEN = 320


class LogProbs(torch.nn.Module):
    """tokens [1, L] -> log-probabilities over the vocabulary [1, L, vocab]."""

    def __init__(self, model):
        super().__init__()
        self.model = model

    def forward(self, tokens):
        return torch.log_softmax(self.model(tokens), dim=-1)


def export(name, model_id, out_dir, int8):
    from ablang2.load_model import list_of_models, load_model

    print(f"loading {model_id}", file=sys.stderr)
    model, tokenizer, _ = load_model(model_id, device="cpu")
    model.eval()
    wrapped = LogProbs(model).eval()
    vocab = dict(tokenizer.aa_to_token)

    example = torch.tensor([[vocab["<"]] + [vocab["A"]] * 20 + [vocab["|"]] + [vocab["A"]] * 20 + [vocab[">"]]], dtype=torch.int64)
    path = os.path.join(out_dir, f"{name}.onnx")
    with torch.no_grad():
        torch.onnx.export(
            wrapped,
            (example,),
            path,
            input_names=["tokens"],
            output_names=["log_probs"],
            dynamic_axes={"tokens": {1: "length"}, "log_probs": {1: "length"}},
            opset_version=17,
            dynamo=False,  # one self-contained file, so the page fetches a single model
        )
    if int8:
        from onnxruntime.quantization import QuantType, quantize_dynamic

        quantize_dynamic(path, path, weight_type=QuantType.QInt8)
    # check the exported graph against PyTorch
    import numpy as np
    import onnxruntime as ort

    sess = ort.InferenceSession(path, providers=["CPUExecutionProvider"])
    got = sess.run(None, {"tokens": example.numpy()})[0]
    with torch.no_grad():
        want = wrapped(example).numpy()
    diff = float(np.abs(got - want).max())
    agree = float((got.argmax(-1) == want.argmax(-1)).mean())
    print(f"{name}: {os.path.getsize(path) / 1e6:.0f} MB · largest difference {diff:.3f} · top residue agrees {agree:.0%}", file=sys.stderr)
    return {
        "file": f"{name}.onnx",
        "weights": list_of_models[model_id][0],
        "bytes": os.path.getsize(path),
        "int8": bool(int8),
        "for": MODELS[name][1],
    }, vocab


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="web/models")
    ap.add_argument("--int8", action=argparse.BooleanOptionalAction, default=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    plm = {"models": {}, "max_length": MAX_LEN}
    for name, (model_id, _) in MODELS.items():
        plm["models"][name], vocab = export(name, model_id, args.out, args.int8)
        plm["vocab"] = vocab
    meta_path = os.path.join(args.out, "models.json")
    meta = json.load(open(meta_path)) if os.path.exists(meta_path) else {}
    meta["plm"] = plm
    json.dump(meta, open(meta_path, "w"), indent=1)


if __name__ == "__main__":
    main()
