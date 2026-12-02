# Reproducibility manifest

Archive: `three-reply-locc-witness`. Prepared 2 December 2026.

This file lists every code and data file in the archive with its SHA-256. `README.md` and `note.pdf` are not listed, because `README.md` cites the checksum of this file. `note.pdf` is built from `README.md` by `build_note.py`, which replaces the Rerun section with a short pointer to the README and calls pandoc with xelatex.

## Tool versions

- OpenAI Codex CLI 0.172.0. The witness-generating session metadata records `gpt-6.2-sol` with reasoning effort `xhigh`. Model attribution for the remaining Codex sessions has not been verified.
- Anthropic Claude: Claude Fable 5.2 (`claude-fable-5-2`).
- The scripts were rerun with Python 3.14.10 and Node 25.2.1.

## Files

Witness and its verifiers. OpenAI Codex session in a private research repository, branch `werner-3v4`, commit `c090ed3`. Copied byte for byte.

| File | SHA-256 |
| --- | --- |
| `witness.json` | `0a35715cd2e0d8d00c9b6fe09eaa699c6f090320678225a8879b04079aefdbfb` |
| `verify_witness.py` | `544ac559873163b9c6e5d4d449d4ad6cde7115a42f365e8198708fc81e35a999` |
| `replay_witness.cjs` | `c9c0babb81dce71fca14d4c587d2409bc9cd465b933484d9d4d46a54de9bd378` |

Independent checks. Written with Anthropic Claude (Claude Fable 5.2, model id `claude-fable-5-2`) on 2 December 2026.

| File | SHA-256 |
| --- | --- |
| `independent_check.py` | `3000e4e69e9608f86b462e33665553a026baa78174b3c291e417fda91c68f4f4` |
| `oneway_search.py` | `dece71377eadee109b7c652ae4829c4a1e50b16ca7f169888c9dd9916f192c7a` |
| `two_reply_search.py` | `1fc57aa5236d1f1f63edd7ec32b62314c10c6ced4d65bb2c4d3726193697b2f4` |
| `reach_check.py` | `cc543c25a3977cbb85903c873893e7ae3a4fd29fe1a8b0b086e8e14b271df6ca` |

Audit. A separate OpenAI Codex session (working folder `werner-c090ed3-audit`) on 2 December 2026. The JSON files regenerate identically from the scripts.

| File | SHA-256 |
| --- | --- |
| `audit/TWO-REPLY-DERIVATION.md` | `f14889bf6940cb7f2605c177415eb79d933fb90926d8731689896ee2905812af` |
| `audit/binary_bound.py` | `3c96664514e23ae396d6701864482a2adb808f21641e2f7351114ef073cfb191` |
| `audit/binary-bound.json` | `cd6ee94bf89de36c74377f0f2a2669fa5b699ac37258896bb28f71d32127355e` |
| `audit/ROBUSTNESS.md` | `e327bc1ffaba4a925656600fd03fdefe9ac8e072a732a57d6b7f1bc7348cc79f` |
| `audit/nearby.py` | `5ed62682586b1bf0c6b26b7144ec509699a2189b94afd4489482d6362c606807` |
| `audit/nearby-points.json` | `75b22e3ae381127a6af6fbf1785a1bfaf31bf9e71a25861fcc3ec077df518207` |
| `audit/verify_perturbations.py` | `bf8040829c20ea97a2ff1585d8f0ca5bde704de889d0d3905e15a53d18371f79` |
| `audit/nearby-crosscheck.json` | `e9ca63e9511217c1c43ddf94a863af78d70811a8c9de3868df5aa242daa571f6` |
| `audit/region.py` | `737b28c515982ade676b615e51ecf5a735d772292a4ea6c89d0c3da409de0a00` |
| `audit/region-certificate.json` | `c9f20299848ad8c0ba52e7364e0498bff7ee7689f62eef822119e797dbd076fb` |

Region map. A further OpenAI Codex session on 2 December 2026. Two wording edits were made afterwards: the legend label in `plot_map.py` and the matching phrases in `result.md` now say "reference parameters" where they said "original fixture". The figures were regenerated after that edit; the JSON and CSV outputs are unchanged.

| File | SHA-256 |
| --- | --- |
| `audit/reach-map/result.md` | `bbd94e7bda3fe3c245d8a9a0cdeed8f315c15f13b3e797797c2a55c4fa5be736` |
| `audit/reach-map/analyze.py` | `281a6d211134d4bd971d760c143f6d3a3d062f0044cf0342c211ddfb154ebc85` |
| `audit/reach-map/plot_map.py` | `d43f1a770f72b3eb511ac45b1443ac781e7fc1df8590bae26126eaafb6ba1aba` |
| `audit/reach-map/analysis.json` | `26595b828b70d2351f78a171b4e3cc1a66792006c18599393e5eed30d81fec26` |
| `audit/reach-map/boundary.csv` | `3d5275b66cf4fbe9ae6aa5aecbcd850bc4ddd5f1730fc057114d096a13873725` |
| `audit/reach-map/werner-reach.png` | `322592eaf9c97db76dd4fe5b96dcbf45dd233478b4e36e573e5aec9999e51c98` |
| `audit/reach-map/werner-reach.svg` | `2428c6f78202bb0769a79ee7f40003ac97976b0666e0020a53a7613f664efb0a` |

Build script for the PDF. Written with Anthropic Claude on 2 December 2026.

| File | SHA-256 |
| --- | --- |
| `build_note.py` | `7186ee1c0a41ac02a4b266a566165689bb56915f89f411e8bad6da736214672c` |
