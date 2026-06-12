#!/usr/bin/env bash
# Regression gate: assert a dafseq-smk run reproduces the frozen nf-dafseq oracle numbers.
#
# This is the cluster/real-data acceptance gate (it cannot run on GitHub-hosted CI, which
# has neither the data nor the multi-GB containers). Run it after a real MOLM13 and/or HOXA
# run and point it at the run logs (and, for the HOXA dedup check, the results dir).
#
# Usage:
#   scripts/check_regression.sh --molm13-log reg_molm13.log \
#                               --hoxa-log   reg_hoxa.log \
#                               --hoxa-bam   results/HOXA_POOL/dedup/HOXA_POOL.mkdup.bam
# Any subset of the three may be given; only the provided checks run.
set -euo pipefail

molm13_log=""; hoxa_log=""; hoxa_bam=""
while [ $# -gt 0 ]; do
    case "$1" in
        --molm13-log) molm13_log="$2"; shift 2;;
        --hoxa-log)   hoxa_log="$2";   shift 2;;
        --hoxa-bam)   hoxa_bam="$2";   shift 2;;
        *) echo "unknown arg: $1" >&2; exit 2;;
    esac
done

fail=0
ok()   { printf '  \033[32mPASS\033[0m %s\n' "$1"; }
bad()  { printf '  \033[31mFAIL\033[0m %s\n' "$1"; fail=1; }

# assert that a 'key=value' line is present in a log
assert_line() { # <logfile> <exact key=value>
    if grep -Fxq "$2" "$1" 2>/dev/null || grep -Fq "$2" "$1" 2>/dev/null; then
        ok "$2"
    else
        bad "missing: $2  (in $1)"
    fi
}

if [ -n "$molm13_log" ]; then
    echo "== MOLM13 phasing (oracle) =="
    assert_line "$molm13_log" "hap1_reads_without_deletion=213"
    assert_line "$molm13_log" "hap2_reads_with_deletion=331"
    assert_line "$molm13_log" "hap1_reads_with_snp=301"
    assert_line "$molm13_log" "hap2_reads_with_snp=151"
fi

if [ -n "$hoxa_log" ]; then
    echo "== HOXA phasing (oracle) =="
    # per-amplicon hap1/hap2 (snp mode): label -> expected "h1 h2"
    declare -A exp=(
        [HOXA_1_1]="43 29" [HOXA_8_24]="5 4" [HOXA_3_72]="224 64"
        [HOXA_4_86]="239 50" [HOXA_9_9]="241 57"
    )
    for amp in "${!exp[@]}"; do
        read -r h1 h2 <<<"${exp[$amp]}"
        # find the block for this prefix, then its hap1/hap2 lines
        block=$(awk -v p="sample_prefix=HOXA_POOL.$amp" '
            $0 ~ p {grab=1}
            grab {print}
            /^reads_written_to_filtered_bam=/ && grab {exit}
        ' "$hoxa_log" 2>/dev/null || true)
        got1=$(printf '%s\n' "$block" | grep -oE 'hap1_reads_with_snp=[0-9]+' | head -1 | sed 's/.*=//' || true)
        got2=$(printf '%s\n' "$block" | grep -oE 'hap2_reads_with_snp=[0-9]+' | head -1 | sed 's/.*=//' || true)
        if [ "$got1" = "$h1" ] && [ "$got2" = "$h2" ]; then
            ok "$amp $got1/$got2"
        else
            bad "$amp expected $h1/$h2 got ${got1:-?}/${got2:-?}"
        fi
    done
fi

if [ -n "$hoxa_bam" ]; then
    echo "== HOXA pooled dedup primary reads per amplicon (oracle 95/95/304/302/302/611) =="
    regs=(chr7:27148144-27154036 chr7:27153337-27157360 chr7:27156616-27161401 \
          chr7:27160532-27166119 chr7:27163350-27168933 chr7:27172849-27177311)
    dedup_exp=(95 95 304 302 302 611)
    for i in "${!regs[@]}"; do
        got=$(samtools view -c -F 0x900 "$hoxa_bam" "${regs[$i]}" 2>/dev/null || echo "?")
        if [ "$got" = "${dedup_exp[$i]}" ]; then ok "${regs[$i]} = $got"
        else bad "${regs[$i]} expected ${dedup_exp[$i]} got $got"; fi
    done
fi

echo
if [ "$fail" = 0 ]; then
    echo -e "\033[32mREGRESSION OK\033[0m — all provided checks reproduce the oracle."
else
    echo -e "\033[31mREGRESSION FAILED\033[0m — see FAILs above."
fi
exit "$fail"
