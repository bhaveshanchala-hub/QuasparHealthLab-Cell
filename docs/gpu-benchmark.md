# One-hour GPU benchmark of the profile-level trainer

The profile-level stage of `cycle-response-1` (`src/cycle_pretrain.py`) is the
unit Helios scales: a denoising autoencoder trained on single-cell RNA profiles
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
sorted by `sha256('cycle-response-1|shard|<path>')`. Because the order is a
hash, every prefix mixes all 14 plates in shares close to the whole release
(for the first 256 files each plate holds 2.7% to 11.7% of the rows; in the
release, 4.3% to 10.7%).

| Slice (prefix of the fixed order) | Files | Rows read | Download | Use |
| --- | ---: | ---: | ---: | --- |
| smallest useful benchmark | 256 | 7,225,444 | 25.4 GB | the slice the CPU pilot resumed through |
| **one-hour benchmark** | 1,024 | 28,901,796 | 102.2 GB | the command below; stops at the end of the slice or at one hour |
| whole release | 3,388 | 95,624,334 | 337.6 GB | no `--shards` |

The first 256 files are listed with their sizes and sha256 in
`experiments/cycle-response-1/pretrain.json`; beyond them the trainer derives
the same order from the file list of the pinned revision. Profiles of reserved
scaffolds or reserved donors are skipped and one profile in fifty is held out
to measure the loss, so about half of the rows read become training profiles
(3,623,442 of 7,225,444 in the first 256 files). Nothing is stored on disk
except the checkpoint: files are decoded two row groups at a time and
discarded.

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
python src/cycle_pretrain.py train --device cuda --shards 2 --workers 16 --out runs/smoke
```

```bash
python src/cycle_pretrain.py train --device cuda --shards 1024 --hours 1 --workers 16 --usd-per-hour PRICE --out runs/gpu-benchmark
```

The first command is a two-file smoke test (56,448 rows, 184 MB): the
trainer's GPU path could not be executed where it was written, so check that
it finishes and prints a report before starting the timed run.

The run stops when the 1,024 files are done or the hour is up, whichever comes
first, and writes `runs/gpu-benchmark/report.json` and `checkpoint.pt`. Running
the same command again resumes from the checkpoint. Bring back `report.json`;
the checkpoint is 26 MB if you want it too. Stop the pod afterwards. For the
smallest useful benchmark, use `--shards 256` in the same command.

## What the CPU pilot measured

Measured in a 4-vCPU, 15 GB container with no GPU (4 loader threads, 2
optimiser threads), first 64 files of the order, nothing else running:

| | |
| --- | ---: |
| Unique profiles trained | 926,600 |
| Wall time | 255.7 s |
| Waiting for data | 158.1 s |
| Optimiser | 96.8 s |
| Decoding work summed over loader threads | 669.0 s |
| Downloaded | 6.43 GB |
| Unique profiles per hour, data loading included | 13,043,688 |
| Peak host memory | 1.38 GB |

Derived from those: one loader thread decodes about 2,700 rows per second,
the optimiser handles about 9,570 profiles per second on two CPU threads, and
the download ran at 25 MB/s. Data loading, not the optimiser, set the pace.
The run then resumed four times and finished the whole release on the same
4 vCPUs: 3,388 files, 47,760,451 unique profiles trained, 3.96 hours of wall
time, 343.5 GB downloaded. The two segments that ran with nothing else on the
machine measured 13.1 million unique profiles per hour, the same as the first.
Every segment is in the profile-level table of
[`experiments/cycle-response-1/summary.md`](../experiments/cycle-response-1/summary.md).
The container has no metered price, so the CPU pilot has a measured time and
no measured dollar cost.

**Projection, not a measurement.** If decoding scales with threads as it did
here, 16 loader threads would read about 43,000 rows per second and need
about 150 MB/s of download; the 1,024-file slice would then take roughly 11
minutes and the whole release under 40. A pod with a slower link or slower
cores will take longer, which is why the command is capped at one hour and
why the report, not this paragraph, is the number to plan with.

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
