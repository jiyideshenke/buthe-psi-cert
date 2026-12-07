# zeros_0_1e7 - zeta zero table for T = 1e7 (21,136,125 zeros)

The file `zeros_0_1e7.npy` is 169,089,128 bytes (161.25 MiB), which exceeds the
GitHub 100 MiB per-file hard limit, so it is committed here as 8 byte-exact shards.

## Reassemble

The shards are a plain BYTE split (not line based); the 128-byte `.npy` header is at
the start of shard 01. Concatenate them in order:

```bash
cat zeros_0_1e7.npy.part01 zeros_0_1e7.npy.part02 zeros_0_1e7.npy.part03     zeros_0_1e7.npy.part04 zeros_0_1e7.npy.part05 zeros_0_1e7.npy.part06     zeros_0_1e7.npy.part07 zeros_0_1e7.npy.part08 > zeros_0_1e7.npy
```

Windows PowerShell:

```powershell
$out = [System.IO.File]::Create("zeros_0_1e7.npy")
foreach ($p in 1..8) {
    $name = "zeros_0_1e7.npy.part" + $p.ToString("00")
    $in = [System.IO.File]::OpenRead($name)
    $in.CopyTo($out); $in.Close()
}
$out.Close()
```

## Verify

After reassembly the sha256 must be:

```
a5ce4d3042c02ef77c6dc5f90366bc7f6eb74cbf170866356e4c4672caf4a1fc  zeros_0_1e7.npy
```

Per-shard offsets, lengths and sha256 values are listed in `parts.json`.

## Contents

- 21,136,125 zeta zero ordinates, float64, readable with `numpy.load`
- position error bound 3.23e-8 (measured, not a strict Turing bracket)
- input to the Prop 5 evaluation used in the Buthe (2018) Theorem 2 certificate

## Why 8 shards and not 2

A 2-way split would already be under the limit (84,544,564 bytes = 80.63 MiB per shard),
but the upload channel rejects large request bodies (a 113 MB base64 body was refused),
so 8 shards of 21,136,141 bytes (20.16 MiB) are used instead. The shard count does not
affect the reassembled result.
