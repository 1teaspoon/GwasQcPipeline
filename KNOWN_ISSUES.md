# Known Issues

## 1. `population_level_unrelated_convert_to_eigensoft` fails on datasets with indel sites coded as `+`/`-`

**Status:** Open — manual workaround required per run
**Affected version:** v1.8.0
**Affected rule chain:** `population_level_unrelated_maf_filter` → `population_level_unrelated_ld_pruned` → `population_level_unrelated_bed_to_ped` → `trim_ids` → `population_level_unrelated_convert_to_eigensoft`

### Summary

The PCA/ancestry sub-workflow fails at `population_level_unrelated_convert_to_eigensoft` (via `convertf`) when input data contains indel variants coded with `+`/`-` allele symbols in the `.bim` file. Two independent, compounding bugs are responsible.

### Bug A: Missing SNP-only filter in the PCA/ancestry branch

The controls/HWE branch (`*_controls_filter` group jobs) includes a `keep_only_snps` rule (`plink --snps-only`) before HWE calculation. The population-level unrelated/PCA branch has **no equivalent filter** before `population_level_unrelated_bed_to_ped`, so indel sites survive through to PED/EIGENSTRAT conversion.

**Important:** `plink --snps-only` does **not** exclude sites coded with literal `+`/`-` allele symbols. Confirmed by testing — filtering with `--snps-only` did not reduce variant count at all on affected data. Only `--exclude` with an explicit variant ID list reliably removes them.

Reproduction:
```bash
awk '$5=="+" || $5=="-" || $6=="+" || $6=="-"' subject_level/<population>/subjects_unrelated_maf0.2_ld0.1.bim
```
Returned 4-6 sites per population (real dbSNP rsIDs, e.g. `rs9333373`, `rs28381982`, `rs11567789`, `rs11564500`), varying by population due to population-specific MAF/LD filtering.

### Bug B: Regex defect in `trim_ped_map_ids.py`

File: `cgr_gwas_qc/workflow/scripts/trim_ped_map_ids.py`

```python
columns = re.split(r"[\t\s+]", row.strip())
```

The `+` inside the character class `[...]` is a **literal character**, not the "one-or-more" quantifier (which only applies outside character classes). Since PLINK writes `+`/`-` indel alleles as literal genotype tokens in PED output, every `+` genotype in a row is incorrectly treated as an extra field delimiter, corrupting row length.

Confirmed: field counts varied 97173-97179 across rows in one test population, against an expected constant of 97180 (`6 + 2 × n_snps`).

**Fix:**
```python
columns = re.split(r"\s+", row.strip())
```
Apply to both `_trim_ped_row` and `_trim_map_row`.

### Combined effect

Even after fixing Bug B alone, `convertf` still cannot accept `+`/`-` as genotype codes (EIGENSTRAT only supports `0`/A/C/G/T), so Bug A must also be fixed for the pipeline to complete end-to-end.

Resulting `convertf` error (with only Bug B unfixed):
```
all individuals set ignore.  Likely input problem (col 6)
resetting all individual...
fatalx:
(getpedgenos) <path>.ped bad geno -
```

### Suggested permanent fix

1. Patch the regex in `trim_ped_map_ids.py` (`[\t\s+]` → `\s+`) — low risk, apply regardless.
2. Add a variant-exclusion step to the `population_level_unrelated_*` branch, mirroring the existing controls/HWE branch's `keep_only_snps` + `keep_only_autosomal_variants` rules. Since `--snps-only` is insufficient, use `--exclude` against a computed list of non-ACGT-coded sites instead.

### Manual workaround (per affected run)

Run before `population_level_unrelated_convert_to_eigensoft` for each population:

```bash
for pop in African African_American Latin_American_1; do
  # 1. Identify offending sites
  awk '$5=="+" || $5=="-" || $6=="+" || $6=="-" {print $2}' \
    subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1.bim > /tmp/${pop}_badsnps.txt

  # 2. Exclude them
  plink --bed subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1.bed \
        --bim subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1.bim \
        --fam subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1.fam \
        --exclude /tmp/${pop}_badsnps.txt \
        --make-bed --keep-allele-order \
        --out subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_snpsonly

  # 3. Recode to PED
  plink --bed subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_snpsonly.bed \
        --bim subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_snpsonly.bim \
        --fam subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_snpsonly.fam \
        --recode --keep-allele-order \
        --out subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_ped_to_bed

  # 4. Trim IDs (fast awk version, avoids O(n^2) slowness of the buggy Python script)
  awk -v idlen=39 -v OFS=' ' '
  {
    n=split($0, a, /[ \t]+/)
    if (length(a[1]) > idlen) a[1] = substr(a[1], 1, idlen)
    if (length(a[2]) > idlen) a[2] = substr(a[2], 1, idlen)
    for(i=1;i<=n;i++) $i = a[i]
    NF = n
    print
  }' subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_ped_to_bed.ped \
    > subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_ped_to_bed_trimmed.ped

  awk -v idlen=39 -v OFS='\t' '
  {
    n=split($0, a, /[ \t]+/)
    if (length(a[2]) > idlen) a[2] = substr(a[2], 1, idlen)
    for(i=1;i<=n;i++) $i = a[i]
    NF = n
    print
  }' subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_ped_to_bed.map \
    > subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_ped_to_bed_trimmed.map

  # 5. Verify clean
  echo "=== $pop ==="
  awk '{for(i=7;i<=NF;i++) if($i=="+" || $i=="-") c++} END{print c+0}' \
    subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_ped_to_bed_trimmed.ped
  awk '{print NF}' subject_level/${pop}/subjects_unrelated_maf0.2_ld0.1_ped_to_bed_trimmed.ped | sort -u
done
```

Then run `convertf` for each population (mirrors the Snakemake rule exactly, so outputs land where Snakemake expects and the pipeline can resume normally):

```bash
for pop in African African_American Latin_American_1; do
  (
    cd subject_level/${pop}
    echo "genotypename: subjects_unrelated_maf0.2_ld0.1_ped_to_bed_trimmed.ped" > subjects_unrelated_maf0.2_ld0.1.convert.par
    echo "snpname: subjects_unrelated_maf0.2_ld0.1_ped_to_bed_trimmed.map" >> subjects_unrelated_maf0.2_ld0.1.convert.par
    echo "indivname: subjects_unrelated_maf0.2_ld0.1_ped_to_bed_trimmed.ped" >> subjects_unrelated_maf0.2_ld0.1.convert.par
    echo "outputformat: EIGENSTRAT" >> subjects_unrelated_maf0.2_ld0.1.convert.par
    echo "genooutfilename: subjects_unrelated_maf0.2_ld0.1.gen" >> subjects_unrelated_maf0.2_ld0.1.convert.par
    echo "snpoutfilename: subjects_unrelated_maf0.2_ld0.1.snp" >> subjects_unrelated_maf0.2_ld0.1.convert.par
    echo "indoutfilename: subjects_unrelated_maf0.2_ld0.1.ind" >> subjects_unrelated_maf0.2_ld0.1.convert.par
    echo "familynames: NO" >> subjects_unrelated_maf0.2_ld0.1.convert.par
    convertf -p subjects_unrelated_maf0.2_ld0.1.convert.par
  )
done
```

Then re-run the original `cgr submit` / snakemake command — it will detect these outputs already exist and resume from there.

### History
- 2026-08-06, job 338492: first occurrence, `combined_qc_5339subjects`
- 2026-08-06, job 338666: recurred on fresh run, `combined_qc_5339subjects_v2` (confirms bug is data-dependent, not run-specific)

---

## TODO

- [ ] Patch `trim_ped_map_ids.py` regex (`[\t\s+]` → `\s+`)
- [ ] Add indel-exclusion step to `population_level_unrelated_*` branch (mirror `keep_only_snps` from controls/HWE branch, but use `--exclude` with computed non-ACGT site list since `--snps-only` doesn't catch `+`/`-` codes)
- [ ] Consider filing upstream if this fork tracks a non-forked canonical repo
