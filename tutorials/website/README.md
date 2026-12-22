# Tutorial website compatibility entry point

The website build is consolidated at the repository root. This directory keeps a
compatibility entry point for older commands.

From the `tutorials/` directory, run:

```sh
python website/build.py
```

The wrapper invokes `../../website/build.py` with this tutorial checkout as the
default source. The authoritative build instructions are in
[`website/README.md`](../../website/README.md).
