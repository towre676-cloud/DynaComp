# SLICOT PEEC frequency reference: reproducible mismatch

**Status:** independently reproducible, read-only finding on the pinned binary MAT files. The original data and upstream SLICOT repository are unchanged. This note does not assert that the physical circuit itself is incorrectly modeled, nor does it endorse a particular rounding repair.

The [SLICOT model-reduction benchmark](https://github.com/SLICOT/Benchmark-ModelReduction) defines the descriptor response

\[
H(i\omega)=C(i\omega E-A)^{-1}B+D.
\]

The PEEC source has 480 states and its sibling random benchmark has 200. At source revision [98c1747](https://github.com/SLICOT/Benchmark-ModelReduction/tree/98c1747030c0b1bf48d9353b2dcc9c4583867ca1), the separate files carry **bitwise-identical 214-element** \`w\` and \`mag\` arrays. However, when the corresponding matrix equations are independently solved:

* **PEEC:** all 214 computed values differ from the stored \`mag\` by more than 1e-8 relative.
* **random:** all 214 computed values match \`mag\` within 1e-8 relative; worst measured relative difference 4.82e-12.

These are direct double-precision sparse solves at the archived frequencies. Prior research supplied an independently certified exact PEEC transfer model; its reference arrays distinguish **the original archived PEEC matrix** from optional balanced-stamp variants. The direct-source finding here requires neither the revised matrix nor those deeper certificates.

## Source identity

| File | SHA-256 |
|---|---|
| \`peec.mat\` | \`89daffedf5e21abe15d9731fbd7741cd5504cebc84d806237d460bfb1ab7db6b\` |
| \`random.mat\` | \`1c607f8933eb5f269f7c67a4922fc75f8fa8672f0400089bba11d8f7ba3e5d9c\` |

Download both files from the pinned SLICOT checkout, install \`numpy\` and \`scipy\`, and from the DynaComp checkout run:

\`\`\`sh
python tools/audit_slicot_peec_reference.py /path/to/Benchmark-ModelReduction --all --output peec-audit.json
\`\`\`

Omit \`--all\` for five representative frequencies (indices 0, 53, 107, 160, 213). The tool exits with an error rather than silently applying a pinned baseline to different file hashes.

## Interpretation and protection against overclaim

A reference curve must be checked against the **specific matrices in the same file** before it is used as ground truth for a reduced-order solver. The evidence here is about the mismatch between matrix and stored reference, not a claim that every model-reduction result using the collection is invalid.

The earlier PEEC study also identified a separate tiny negative shunt in a conductance component when the *archived binary64 entries are treated as exact*. Choosing an exactly balanced stamp or an alternative binary64 circuit changes the system under test, and must be labeled as such. The present validator reports the **unmodified archived source**, to prevent inadvertent conflation of reference correction with matrix repair.

DynaComp's native descriptor-system support and the selection of an industrially representative model are separate engineering tasks. This audit is a source-provenance and numerical-evidence gate, not a performance claim.
