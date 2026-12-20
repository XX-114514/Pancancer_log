set -euo pipefail
umask 077
W=<PANCANCER_DATA4>/atlas31_l3_mainstream_20261220
P=<PANCANCER_DATA1>/preannotation_v31_1217
cd "$P"
mkdir -p "$W/logs"
submit(){
 local tag=$1 dep=$2 cpu=$3 mem=$4 env=$5; shift 5
 local opts=(--nodes=1) id
 [[ ! -e $W/logs/$tag.id ]] || { echo "exists $tag"; return 1; }
 if [[ $dep != none ]]; then opts+=(--dependency="afterok:$dep" --kill-on-invalid-dep=yes); fi
 if [[ $env == deep_gpu ]]; then opts+=(--gres=gpu:1); fi
 id=$(sbatch --parsable -J "$tag" -c "$cpu" --mem="$mem" -t 1-00:00:00 "${opts[@]}" -o "$W/logs/$tag-%j.log" "$W/launch.sh" "$env" "$@")
 echo "$id" > "$W/logs/$tag.id"
 printf '%s\t%s\t%s\n' "$tag" "$id" "$(date -Iseconds)" | tee -a "$W/jobs.tsv"
}
