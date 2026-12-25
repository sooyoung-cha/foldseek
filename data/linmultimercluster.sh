#!/bin/sh -e
fail() {
    echo "Error: $1"
    exit 1
}

notExists() {
	[ ! -f "$1" ]
}

exists() {
	[ -f "$1" ]
}

abspath() {
    if [ -d "$1" ]; then
        (cd "$1"; pwd)
    elif [ -f "$1" ]; then
        if [ -z "${1##*/*}" ]; then
            echo "$(cd "${1%/*}"; pwd)/${1##*/}"
        else
            echo "$(pwd)/$1"
        fi
    elif [ -d "$(dirname "$1")" ]; then
        echo "$(cd "$(dirname "$1")"; pwd)/$(basename "$1")"
    fi
}

fake_pref() {
    QDB="$1"
    TDB="$2"
    RES="$3"
    ln -s "$(abspath "${TDB}.index")" "${RES}"
    INDEX_SIZE="$(wc -c < "${TDB}.index")"
    awk -v size="$INDEX_SIZE" '{ print $1"\t0\t"size; }' "${QDB}.index" > "${RES}.index"
    # create dbtype (7)
    awk 'BEGIN { printf("%c%c%c%c",7,0,0,0); exit; }' > "${RES}.dbtype"
}

binned_pass () {
    PASS="$1"
    PASS_KEYS="$2"
    PASS_PAR="$(echo "$3" | sed "s/-k 0 /-k ${BIN_K} /")"
    BOTH="$4"
    if notExists "${BINS}/${PASS}.dbtype"; then
        MERGE=""
        while read -r B FROM TO MINLEN MAXLEN; do
            if notExists "${BINS}/${PASS}_${B}.dbtype"; then
                if [ "${BOTH}" != "1" ]; then
                    MINLEN="${FROM}"
                fi
                awk -v from="$FROM" -v to="$TO" '$3 - 2 > to { exit } $3 - 2 >= from { print $1 }' \
                    "${PASS_KEYS}" | sort -n > "${BINS}/q.keys"
                if [ ! -s "${BINS}/q.keys" ]; then
                    continue
                fi
                awk -v from="$MINLEN" -v to="$MAXLEN" '$3 - 2 > to { exit } $3 - 2 >= from { print $1 }' \
                    "${BINS}/by_len" | sort -n > "${BINS}/t.keys"
                # shellcheck disable=SC2086
                "$MMSEQS" createsubdb "${BINS}/q.keys" "${BIN_DB}" "${BINS}/q" ${CREATESUBDB_PAR} \
                    < /dev/null || fail "createsubdb of a length bin died"
                # shellcheck disable=SC2086
                "$MMSEQS" createsubdb "${BINS}/t.keys" "${BIN_DB}" "${BINS}/t" ${CREATESUBDB_PAR} \
                    < /dev/null || fail "createsubdb of a length bin died"
                # shellcheck disable=SC2086
                $RUNNER "$MMSEQS" prefilter "${BINS}/q" "${BINS}/t" "${BINS}/${PASS}_${B}" ${PASS_PAR} \
                    < /dev/null || fail "Prefilter of a length bin died"
            fi
            MERGE="${MERGE} ${BINS}/${PASS}_${B}"
        done < "${BINS}/bins.tsv"
        if [ -z "${MERGE}" ]; then
            return
        fi
        # shellcheck disable=SC2086
        "$MMSEQS" mergedbs "${BIN_DB}" "${BINS}/${PASS}" ${MERGE} ${VERBOSITY_PAR} || fail "mergedbs died"
        if [ -n "${REMOVE_TMP}" ]; then
            for DB in ${MERGE}; do
                # shellcheck disable=SC2086
                "$MMSEQS" rmdb "${DB}" ${VERBOSITY_PAR}
            done
        fi
    fi
    if notExists "${BINS}/${PASS}_rev.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" swapdb "${BINS}/${PASS}" "${BINS}/${PASS}_rev" ${THREADS_PAR} || fail "swapdb died"
    fi
    PASSES="${PASSES} ${BINS}/${PASS} ${BINS}/${PASS}_rev"
}

binned_prefilter () {
    BIN_DB="$1"
    BIN_OUT="$2"
    BINS="${BIN_OUT}_bins"
    PASSES=""
    mkdir -p "${BINS}"
    if notExists "${BINS}/bins.tsv"; then
        sort -k3,3n -k1,1n "${BIN_DB}.index" > "${BINS}/by_len"
        awk -v n=20 -v ratio="${MIN_LEN_RATIO}" '
            NR == FNR { total += $3 - 2; next }
            {
                len = $3 - 2
                bin = int(acc * n / total)
                if (FNR == 1) { from = len; last = bin }
                else if (bin != last && len != prev) { out(); from = len; last = bin }
                acc += len
                prev = len
            }
            END { out() }
            function out() { printf("%d\t%d\t%d\t%d\t%d\n", id++, from, prev, from * ratio, (ratio > 0 ? prev / ratio : 1000000000)) }
        ' "${BINS}/by_len" "${BINS}/by_len" > "${BINS}/bins.tsv.tmp"
        mv -f -- "${BINS}/bins.tsv.tmp" "${BINS}/bins.tsv"
    fi
    BIN_K="$(awk '{ s += $3 - 2 } END { print ((s >= 3350000000) ? 7 : 6) }' "${BIN_DB}.index")"
    binned_pass fast "${BINS}/by_len" "${PREFILTER_FAST_PAR}" 0
    if notExists "${BINS}/few_by_len"; then
        FIRST="${BINS}/fast"
        if [ ! -f "${FIRST}" ]; then
            FIRST="${BINS}/fast.0"
        fi
        LINE_BYTES="$(head -n 1000000 "${FIRST}" | awk '{ b += length($0) + 1 } END { print b / NR }')"
        awk -v min=200 -v bytes="${LINE_BYTES}" '
            FILENAME != ARGV[3] { size[$1] += $3 - 1; next }
            size[$1] < min * bytes { print }
        ' "${BINS}/fast.index" "${BINS}/fast_rev.index" "${BINS}/by_len" > "${BINS}/few_by_len.tmp"
        mv -f -- "${BINS}/few_by_len.tmp" "${BINS}/few_by_len"
    fi
    echo "$(wc -l < "${BINS}/few_by_len") of $(wc -l < "${BINS}/by_len") chains are searched again at the full sensitivity"
    binned_pass few "${BINS}/few_by_len" "${PREFILTER_PAR}" 1
    # shellcheck disable=SC2086
    "$MMSEQS" mergedbs "${BIN_DB}" "${BIN_OUT}" ${PASSES} ${VERBOSITY_PAR} \
        || fail "mergedbs died"
    if [ -n "${REMOVE_TMP}" ]; then
        rm -rf -- "${BIN_OUT}_bins"
    fi
}

# Near identical chains have near identical hit lists
PREF_IN="${INPUT}_ss"
PREF_TARGET="${INPUT}_ss${INDEXEXT}"
if [ -n "${GROUP_PREFILTER}" ] && [ "$PREFMODE" != "EXHAUSTIVE" ]; then
    if notExists "${TMP_PATH}/cgroups.dbtype"; then
        mkdir -p "${TMP_PATH}/cgroups_tmp"
        # shellcheck disable=SC2086
        "$MMSEQS" linclust "${INPUT}_ss" "${TMP_PATH}/cgroups" "${TMP_PATH}/cgroups_tmp" \
            ${LINCLUST_PAR} || fail "linclust of the chains died"
    fi
    if notExists "${TMP_PATH}/grp_ss.dbtype"; then
        awk '{ print $1 }' "${TMP_PATH}/cgroups.index" | sort -n > "${TMP_PATH}/cgroup_rep.keys"
        # shellcheck disable=SC2086
        "$MMSEQS" createsubdb "${TMP_PATH}/cgroup_rep.keys" "${INPUT}_ss" "${TMP_PATH}/grp_ss" \
            ${CREATESUBDB_PAR} || fail "createsubdb of the group representatives died"
    fi
    PREF_IN="${TMP_PATH}/grp_ss"
    PREF_TARGET="${TMP_PATH}/grp_ss"
fi

if notExists "${TMP_PATH}/pref.dbtype"; then
    if [ "$PREFMODE" = "EXHAUSTIVE" ]; then
        fake_pref "${INPUT}_ss" "${INPUT}_ss" "${TMP_PATH}/pref"
    elif [ "$PREFMODE" = "UNGAPPED" ]; then
        # shellcheck disable=SC2086
        $RUNNER "$MMSEQS" ungappedprefilter "${PREF_IN}" "${PREF_TARGET}" "${TMP_PATH}/pref" ${UNGAPPEDPREFILTER_PAR} \
            || fail "Ungapped prefilter matching step died"
    else
        binned_prefilter "${PREF_IN}" "${TMP_PATH}/pref"
    fi
fi

# Candidate multimer pairs, a constant number per multimer.--multimer-prefilter-topk
if notExists "${TMP_PATH}/multimer_pref_0.dbtype"; then
    # shellcheck disable=SC2086
    "$MMSEQS" multimerprefilter "${INPUT}" "${INPUT}" "${TMP_PATH}/pref" "${TMP_PATH}/multimer_pref_0" \
        "${TMP_PATH}/nbr_0" ${MULTIMERPREFILTER_PAR} \
        || fail "multimerprefilter died"
fi

round () {
    R="$1"
    if notExists "${TMP_PATH}/multimer_aln_${R}.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" structurealign "${INPUT}" "${INPUT}" "${TMP_PATH}/multimer_pref_${R}" \
            "${TMP_PATH}/multimer_aln_${R}" ${MULTIMERALIGN_PAR} || fail "structurealign died"
    fi
    if notExists "${TMP_PATH}/multimer_res_${R}.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" scoremultimer "${INPUT}" "${INPUT}" "${TMP_PATH}/multimer_aln_${R}" \
            "${TMP_PATH}/multimer_res_${R}" ${SCOREMULTIMER_PAR} || fail "scoremultimer died"
    fi
    if [ "${R}" = "0" ]; then
        if notExists "${TMP_PATH}/multimer_result.dbtype"; then
            # shellcheck disable=SC2086
            "$MMSEQS" mvdb "${TMP_PATH}/multimer_res_0" "${TMP_PATH}/multimer_result" ${VERBOSITY_PAR}
        fi
    else
        if notExists "${TMP_PATH}/multimer_merged_${R}.dbtype"; then
            # shellcheck disable=SC2086
            "$MMSEQS" mergedbs "${INPUT}" "${TMP_PATH}/multimer_merged_${R}" \
                "${TMP_PATH}/multimer_result" "${TMP_PATH}/multimer_res_${R}" ${VERBOSITY_PAR} \
                || fail "mergedbs died"
            # shellcheck disable=SC2086
            "$MMSEQS" rmdb "${TMP_PATH}/multimer_result" ${VERBOSITY_PAR}
            # shellcheck disable=SC2086
            "$MMSEQS" mvdb "${TMP_PATH}/multimer_merged_${R}" "${TMP_PATH}/multimer_result" ${VERBOSITY_PAR}
        fi
    fi
    if notExists "${TMP_PATH}/clu_${R}.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" clust "${INPUT}" "${TMP_PATH}/multimer_result" "${TMP_PATH}/clu_${R}" ${CLUSTER_PAR} \
            || fail "Clustering died"
    fi
    # everything handed to the alignment so far, so a pair is never aligned twice
    if [ "${R}" != "0" ] && notExists "${TMP_PATH}/done_${R}.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" mergedbs "${INPUT}" "${TMP_PATH}/done_${R}" "${TMP_PATH}/done_$((R-1))" \
            "${TMP_PATH}/multimer_pref_${R}" ${VERBOSITY_PAR} || fail "mergedbs died"
        if [ -n "${REMOVE_TMP}" ]; then
            # shellcheck disable=SC2086
            "$MMSEQS" rmdb "${TMP_PATH}/done_$((R-1))" ${VERBOSITY_PAR}
        fi
    fi
}

round 0
if notExists "${TMP_PATH}/done_0.dbtype"; then
    # shellcheck disable=SC2086
    "$MMSEQS" lndb "${TMP_PATH}/multimer_pref_0" "${TMP_PATH}/done_0" ${VERBOSITY_PAR}
fi

R=0

# Second ungapped prefilter, over the representatives of round 0 only.
if [ "$PREFMODE" = "UNGAPPED" ]; then
    if notExists "${TMP_PATH}/rep_ss.dbtype"; then
        awk '{ print $1 }' "${TMP_PATH}/clu_0.index" | sort -n > "${TMP_PATH}/rep_mult.keys"
        awk 'NR == FNR { r[$1]; next } ($3 in r) { print $1 }' \
            "${TMP_PATH}/rep_mult.keys" "${INPUT}.lookup" > "${TMP_PATH}/rep_chain.keys"
        # shellcheck disable=SC2086
        "$MMSEQS" createsubdb "${TMP_PATH}/rep_chain.keys" "${INPUT}_ss" "${TMP_PATH}/rep_ss" \
            ${CREATESUBDB_PAR} || fail "createsubdb of the representative chains died"
    fi
    if notExists "${TMP_PATH}/pref2.dbtype"; then
        # shellcheck disable=SC2086
        $RUNNER "$MMSEQS" ungappedprefilter "${TMP_PATH}/rep_ss" "${TMP_PATH}/rep_ss" \
            "${TMP_PATH}/pref2" ${UNGAPPEDPREFILTER_PAR} \
            || fail "Ungapped prefilter over the representatives died"
    fi
    if notExists "${TMP_PATH}/multimer_pref_1.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" multimerprefilter "${INPUT}" "${INPUT}" "${TMP_PATH}/pref2" \
            "${TMP_PATH}/multimer_pref_1" "${TMP_PATH}/nbr_1" ${MULTIMERPREFILTER_PAR2} \
            || fail "multimerprefilter died"
    fi
    round 1
    R=1
fi

if notExists "${TMP_PATH}/nbr.dbtype"; then
    if exists "${TMP_PATH}/nbr_1.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" mergedbs "${INPUT}_ss" "${TMP_PATH}/nbr" "${TMP_PATH}/nbr_0" \
            "${TMP_PATH}/nbr_1" ${VERBOSITY_PAR} || fail "mergedbs died"
    else
        # shellcheck disable=SC2086
        "$MMSEQS" mvdb "${TMP_PATH}/nbr_0" "${TMP_PATH}/nbr" ${VERBOSITY_PAR}
    fi
fi

I=0
while [ "${I}" -lt "${EXPAND_ROUNDS}" ]; do
    I="$((I+1))"
    PREV="${R}"
    R="$((R+1))"
    if notExists "${TMP_PATH}/multimer_pref_${R}.dbtype"; then
        PREV_RES="${TMP_PATH}/multimer_res_${PREV}"
        EXPAND_PAR="${MULTIMEREXPAND_PAR}"
        if [ "${I}" -eq 1 ]; then
            PREV_RES="${TMP_PATH}/multimer_result"
            EXPAND_PAR="$(echo "${MULTIMEREXPAND_PAR}" | sed 's/--multimer-expand-idle-topk [0-9]*/--multimer-expand-idle-topk 0/')"
        fi
        # shellcheck disable=SC2086
        "$MMSEQS" multimerexpand "${INPUT}" "${PREV_RES}" "${TMP_PATH}/nbr" "${TMP_PATH}/clu_${PREV}" \
            "${TMP_PATH}/done_${PREV}" "${TMP_PATH}/multimer_pref_${R}" \
            ${EXPAND_PAR} || fail "multimerexpand died"
    fi
    round "${R}"
    BEFORE="$(awk 'END { print NR }' "${TMP_PATH}/clu_${PREV}.index")"
    AFTER="$(awk 'END { print NR }' "${TMP_PATH}/clu_${R}.index")"
    if [ "$(((BEFORE - AFTER) * 10000))" -lt "$((BEFORE * 75))" ]; then
        break
    fi
done

if notExists "${RESULT}.dbtype"; then
    # shellcheck disable=SC2086
    "$MMSEQS" mvdb "${TMP_PATH}/clu_${R}" "${RESULT}" ${VERBOSITY_PAR}
fi

if [ -n "${REMOVE_TMP}" ]; then
    I=0
    while [ "${I}" -le "${R}" ]; do
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/multimer_pref_${I}" ${VERBOSITY_PAR}
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/multimer_aln_${I}" ${VERBOSITY_PAR}
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/multimer_res_${I}" ${VERBOSITY_PAR}
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/done_${I}" ${VERBOSITY_PAR}
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/clu_${I}" ${VERBOSITY_PAR}
        I="$((I+1))"
    done
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/multimer_result" ${VERBOSITY_PAR}
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/nbr" ${VERBOSITY_PAR}
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/nbr_0" ${VERBOSITY_PAR}
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/nbr_1" ${VERBOSITY_PAR}
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/pref" ${VERBOSITY_PAR}
    if exists "${TMP_PATH}/cgroups.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/cgroups" ${VERBOSITY_PAR}
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/grp_ss" ${VERBOSITY_PAR}
        rm -f -- "${TMP_PATH}/cgroup_rep.keys"
        rm -rf -- "${TMP_PATH}/cgroups_tmp"
    fi
    if exists "${TMP_PATH}/pref2.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/pref2" ${VERBOSITY_PAR}
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/rep_ss" ${VERBOSITY_PAR}
        rm -f -- "${TMP_PATH}/rep_mult.keys" "${TMP_PATH}/rep_chain.keys"
    fi
    rm -f -- "${TMP_PATH}/linmultimercluster.sh"
fi
