# One-hour GPU benchmark of the profile-level trainer

The profile-level stage of `cycle-response-1` (`src/cycle_pretrain.py`) is the
unit QHL scales: a denoising autoencoder trained on single-cell RNA profiles
streamed from the public release in bounded chunks. It has run on CPU only
(numbers below). This page is the setup for one GPU measurement. **Nothing here
has been run on a GPU; every GPU time and cost on this page is a projection
until that run reports its own numbers.**

## What the benchmark measures

| Measurement | Where it appears in `report.json` |
| --- | --- |
| Unique profiles trained per hour, data loading included | `segments[-1].unique_profiles_per_hour` |
| Time waiting for data and time in the optimiser, separately | `loader_wait_seconds`, `optimiser_seconds` (and `loader_thread_seconds`, the decoding work summed over threads) |
| Peak GPU memory | `peak_gpu_memory_gb` |
| Peak host memory | `peak_host_memory_gb` |
| Bytes downloaded | `bytes_downloaded` |
| Cost per million unique profiles, data loading included | `usd_per_million_unique_profiles` (wall time × the hourly price you pass) |
| What was trained | `unique_profiles_trained`, `files_trained`, `checkpoint_sha256` |

A profile is counted once however often it is revisited. `optimiser_seconds`
includes assembling each batch and moving it to the device.

## The data slice

The trainer reads Tahoe-100M (CC0) expression files in one fixed order:
sorted by `sha256('cycle-response-1|shard|<path>')`. The benchmark slice is the
first 256 files of that order, listed with their sizes and sha256 in
`experiments/cycle-response-1/pretrain.json`: 7,225,444 rows, 25.4 GB to
download. Profiles of reserved scaffolds or reserved donors are skipped and
one profile in fifty is held out to measure the loss, so about half of the
rows read become training profiles. Nothing is stored on disk except the
checkpoint: files are decoded two row groups at a time and discarded.

## Setup

1. **Pod.** One GPU pod from a PyTorch image (Python 3.10 or later with CUDA
   PyTorch already installed). The model has 2.2 million parameters, so any
   current GPU with 8 GB or more is enough; the measurement is about whether
   data loading keeps a GPU busy. Choose at least 16 vCPUs and 32 GB RAM,
   because decoding runs on CPU threads. 20 GB of container disk; no network
   volume. Outbound HTTPS to `huggingface.co` is required.
2. **Files.** Upload `qhl-cycle-pretrain.tar.gz` (120 kB; made by
   `python src/cycle_pretrain.py bundle --out qhl-cycle-pretrain.tar.gz`). It
   holds the trainer, the frozen splits and the file order, and no data.
3. **Run.** Replace `PRICE` with the pod's hourly price in US dollars.

```bash
tar xzf qhl-cycle-pretrain.tar.gz
```

```bash
cd qhl-cycle-pretrain
```

```bash
pip install -r requirements-pretrain.txt
```

```bash
python src/cycle_pretrain.py train --device cuda --shards 256 --hours 1 --workers 16 --usd-per-hour PRICE --out runs/gpu-benchmark
```

The run stops when the 256 files are done or the hour is up, whichever comes
first, and writes `runs/gpu-benchmark/report.json` and `checkpoint.pt`. Running
the same command again resumes from the checkpoint. Bring back `report.json`;
the checkpoint is 26 MB if you want it too. Stop the pod afterwards.

## What the CPU pilot measured

The measured CPU segments (unique profiles, wall time, time waiting for data, optimiser time, peak
memory) are in the profile-level table of
[`experiments/cycle-response-1/summary.md`](../experiments/cycle-response-1/summary.md).

## Reading the result

- If `loader_wait_seconds` is most of the wall time, the GPU is waiting for
  data: more vCPUs, a local copy of the files, or pre-decoded shards raise
  throughput, and a bigger GPU does not.
- If `optimiser_seconds` is most of it, the GPU is the limit and a larger
  model or batch is affordable at the same data rate.
- A full-run estimate needs three numbers from the report: unique profiles per
  hour, the share of rows read that become training profiles, and dollars per
  million profiles. Multiply by the profiles of a target corpus
  (`experiments/cycle-response-1/sources.json`) for time and cost. There is no
  cap in the trainer: without `--shards` it walks the whole release in the
  same order, and a longer `--hours` simply takes a longer prefix.
- Sources other than Tahoe-100M are stored differently (per-dataset H5AD
  files rather than row-grouped Parquet), so their loading rate has to be
  measured on their own files before a cost is quoted for them.
