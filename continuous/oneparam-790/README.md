# Certified 79.0% welfare guarantee

The best reserve guarantees at least **79/100 of first-best expected welfare** in the independent buyer-offering model, for arbitrary nonnegative finite-mean seller and buyer laws. This is a **lower bound**, not the sharp guarantee. The proof uses actual optimal bids and does not assume an extremizer in a specified parametric family. It derives a one-parameter comparison and certifies it over the full parameter range, using analytic bounds outside the frozen interval cover.

Start with the [proof](PROOF.md) and the [canonical reserve theorem](../CANONICAL.md).

## Reproduce

From this directory, using Python 3 and its standard library:

```sh
python3 -c "import gzip,pathlib; pathlib.Path('proof.json').write_bytes(gzip.decompress(pathlib.Path('proof.json.gz').read_bytes()))"
python3 -IB verify.py proof.json
python3 -I verify_independent.py proof.json
```

Do not run the checkers with `-O`. No optimization solver, third-party Python libraries, or downloaded data are required. Both checkers verify 54 contiguous intervals covering [2, 1152], with 8,640 mesh cells. The integer replay's smallest outward strict margin is 0.013768529398. The independently written Decimal replay computes 0.014188668391241224904441407822209899405487990. These margins apply to the comparison inequality and are not additions to 79.0%.

## Integrity

- `proof.json.gz`: 199,856 bytes; SHA-256 `9303f90798a2519f6ba7dc5f5806ffb30f938bca9ce273db28c0122787f7e5ed`.
- Uncompressed `proof.json`: 473,213 bytes; SHA-256 `6991fc47f10d6438568bcc1ee251143e9b8a0a78c7d7a391788f3efafdfb8b44`.
- `verify.py`: SHA-256 `2a9bf48a73528685df04392aa5696e7d9044dc515b6a5ea22449cc54071d4c72`.
- `verify_independent.py`: SHA-256 `a93b36bb3248931a53283b52a3dd3d0adeedd150b819d7e320f63ae05ff575c1`.

The certificate records per-interval comparison data; see §4 of the proof for inputs, exact integer scaling and outward rounding. This is independently checked research, not external peer review.
