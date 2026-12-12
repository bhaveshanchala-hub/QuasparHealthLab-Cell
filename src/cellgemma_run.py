"""Generate CellGemma's outputs for the locked prompts of blind-comparison-1. Needs a GPU; stands alone.

    python cellgemma_run.py --prompts cellgemma-prompts.jsonl --pins cellgemma-inputs.json --out generations.jsonl --limit 8
    python cellgemma_run.py --prompts cellgemma-prompts.jsonl --pins cellgemma-inputs.json --out generations.jsonl --usd-per-hour PRICE

It only generates text: the prompt file already holds everything the model is given, and no outcome is on this
machine. Decoding to expression and the conversion to a cycling-fraction change happen afterwards, from the
recorded text, with `python src/blind_compare.py cellgemma-import generations.jsonl`.

Settings are the model card's (do_sample, temperature 0.7, max_new_tokens 8192, bfloat16, the card's turn format),
three samples per case in one call after torch.manual_seed(seed of the case). The weights are checked against
the pinned sha256 before anything is generated. Running the same command again resumes after the last case
written. --limit N stops after N cases and prints the measured speed and a projection for the rest.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

SAMPLES = 3
MAX_NEW_TOKENS = 8192
TEMPERATURE = 0.7


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--prompts", required=True)
    parser.add_argument("--pins", required=True, help="cellgemma-inputs.json from the repository")
    parser.add_argument("--out", required=True)
    parser.add_argument("--limit", type=int, help="stop after this many cases (timing run)")
    parser.add_argument("--max-hours", type=float, help="stop cleanly when this much time has passed")
    parser.add_argument("--usd-per-hour", type=float, help="the machine's hourly price, for the cost lines")
    args = parser.parse_args(argv)

    record = json.loads(Path(args.pins).read_text(encoding="utf-8"))
    pins = record["pins"]
    prompts_sha = sha256_file(args.prompts)
    if prompts_sha != record["prompts"]["sha256"]:
        raise SystemExit("the prompt file is not the locked one (sha256 differs)")
    prompts = [json.loads(line) for line in Path(args.prompts).read_text(encoding="utf-8").splitlines()]

    import torch
    import transformers
    from huggingface_hub import hf_hub_download
    from transformers import AutoModelForCausalLM, AutoTokenizer

    if not torch.cuda.is_available():
        raise SystemExit("no GPU is visible to PyTorch")
    model_id, revision = pins["model_id"], pins["revision"]
    for name, digest in sorted(pins["weights_sha256"].items()):
        path = hf_hub_download(model_id, name, revision=revision)
        got = sha256_file(path)
        if got != digest:
            raise SystemExit(f"{name}: sha256 {got} is not the pinned {digest}")
        print(f"verified {name}", flush=True)
    tokenizer = AutoTokenizer.from_pretrained(model_id, revision=revision)
    model = AutoModelForCausalLM.from_pretrained(model_id, revision=revision, device_map="auto",
                                                 dtype=torch.bfloat16).eval()
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    stop = {tokenizer.eos_token_id, eot_id}
    header = {"kind": "run", "model_id": model_id, "revision": revision, "weights_sha256": pins["weights_sha256"],
              "prompts_sha256": prompts_sha, "samples_per_case": SAMPLES, "temperature": TEMPERATURE,
              "max_new_tokens": MAX_NEW_TOKENS, "dtype": "bfloat16", "torch": torch.__version__,
              "transformers": transformers.__version__, "gpu": torch.cuda.get_device_name(0),
              "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    out_path = Path(args.out)
    done = set()
    if out_path.exists():
        lines = out_path.read_text(encoding="utf-8").splitlines()
        first = json.loads(lines[0])
        for key in ("revision", "weights_sha256", "prompts_sha256", "samples_per_case", "temperature",
                    "max_new_tokens"):
            if first[key] != header[key]:
                raise SystemExit(f"{args.out} was started with a different {key}")
        done = {json.loads(line)["case_id"] for line in lines[1:]}
    else:
        out_path.write_text(json.dumps(header) + "\n", encoding="utf-8")

    todo = [p for p in prompts if p["case_id"] not in done]
    if args.limit is not None:
        todo = todo[:args.limit]
    print(f"{len(done)} cases already written; {len(todo)} to run now of {len(prompts)}", flush=True)
    t_start, new_tokens, seconds = time.time(), 0, 0.0
    with out_path.open("a", encoding="utf-8") as out:
        for n, p in enumerate(todo, 1):
            torch.manual_seed(p["seed"])
            inputs = tokenizer(f"<bos><|turn>user\n{p['prompt']}<turn|>\n<|turn>model\n", return_tensors="pt",
                               add_special_tokens=False).to(model.device)
            n_in = inputs["input_ids"].shape[1]
            t0 = time.time()
            with torch.no_grad():
                outputs = model.generate(**inputs, max_new_tokens=MAX_NEW_TOKENS, do_sample=True,
                                         temperature=TEMPERATURE, num_return_sequences=SAMPLES,
                                         pad_token_id=tokenizer.pad_token_id,
                                         eos_token_id=[tokenizer.eos_token_id, eot_id])
            torch.cuda.synchronize()
            dt = time.time() - t0
            samples = []
            for seq in outputs:
                ids = seq[n_in:].tolist()
                cut = next((i for i, t in enumerate(ids) if t in stop), None)
                finished = cut is not None
                kept = ids[:cut] if finished else ids
                samples.append({"finished": finished, "new_tokens": len(kept) + (1 if finished else 0),
                                "text": tokenizer.decode(kept, skip_special_tokens=True).strip()})
            out.write(json.dumps({"case_id": p["case_id"], "index": p["index"], "seed": p["seed"],
                                  "prompt_tokens": n_in, "seconds": round(dt, 2), "samples": samples}) + "\n")
            out.flush()
            new_tokens += sum(s["new_tokens"] for s in samples)
            seconds += dt
            left = len(prompts) - len(done) - n
            per_case = seconds / n
            line = (f"{n}/{len(todo)} {p['case_id']}: {dt:.0f} s, new tokens {[s['new_tokens'] for s in samples]}, "
                    f"finished {[s['finished'] for s in samples]}; {new_tokens / seconds:.0f} tokens/s; "
                    f"about {left * per_case / 3600:.2f} h for the {left} cases left")
            if args.usd_per_hour:
                line += f" (about ${left * per_case / 3600 * args.usd_per_hour:.2f})"
            print(line, flush=True)
            if args.max_hours and time.time() - t_start > args.max_hours * 3600:
                print("time limit reached; run the same command to resume", flush=True)
                break
    print(json.dumps({"cases_run_now": n if todo else 0, "generation_seconds": round(seconds, 1),
                      "new_tokens": new_tokens,
                      "tokens_per_second": round(new_tokens / seconds, 1) if seconds else None,
                      "peak_gpu_memory_gb": round(torch.cuda.max_memory_allocated() / 1e9, 2),
                      "usd_so_far": round((time.time() - t_start) / 3600 * args.usd_per_hour, 2)
                      if args.usd_per_hour else None}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
