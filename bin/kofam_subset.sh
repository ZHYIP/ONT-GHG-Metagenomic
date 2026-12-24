#!/usr/bin/env bash
# Copy the KOfam profiles of the KOs in ghg_kos.tsv into <out>/ and list them in <out>/ghg.hal (KofamScan -p).
#
# usage: kofam_subset.sh <ghg_kos.tsv> <ko_list> <profiles dir> <out dir>
#
# A KO whose 'optional' column says yes is skipped when ko_list does not have it: KEGG splits KOs, so an older
# KOfam release can lack one (K28504 amoA, which K10944 covered before). Any other missing profile stops the run,
# and so does an optional KO that ko_list has but profiles/ does not (an incomplete download).
set -euo pipefail
kos="${1:?ghg_kos.tsv}"; ko_list="${2:?ko_list}"; prof="${3:?profiles dir}"; out="${4:?out dir}"
mkdir "$out"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="optional") c=i; next} $1!=""{print $1, (c && $c=="yes") ? "yes" : "no"}' "$kos" |
sort -u | while read -r ko optional; do
    if [[ "$optional" == yes ]] && ! grep -q "^${ko}[[:space:]]" "$ko_list"; then
        echo "$ko is not in this KOfam release: skipped" >&2
        continue
    fi
    hmm="$prof/$ko.hmm"
    if [[ ! -s "$hmm" ]]; then echo "Missing KOfam profile: $hmm" >&2; exit 1; fi
    cp "$hmm" "$out/"          # not a link: a link would point outside the next container
    echo "$ko.hmm" >> "$out/ghg.hal"
done
