#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "LocalParameters.h"
#include "MultimerUtil.h"
#include <map>
#include <vector>
#include <algorithm>
#include <climits>
#ifdef OPENMP
#include <omp.h>
#endif

// The expansion round of the linear clustering workflow.

int multimerexpand(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();
    par.parseParameters(argc, argv, command, true, 0, MMseqsParameter::COMMAND_ALIGN);

    DBReader<unsigned int> alnDbr(par.db3.c_str(), par.db3Index.c_str(), par.threads,
                                  DBReader<unsigned int>::USE_INDEX|DBReader<unsigned int>::USE_DATA);
    alnDbr.open(DBReader<unsigned int>::LINEAR_ACCCESS);
    DBReader<unsigned int> cluDbr(par.db4.c_str(), par.db4Index.c_str(), par.threads,
                                  DBReader<unsigned int>::USE_INDEX|DBReader<unsigned int>::USE_DATA);
    cluDbr.open(DBReader<unsigned int>::LINEAR_ACCCESS);

    const size_t idleTopK = (size_t) par.multimerExpandIdleTopk;
    DBReader<unsigned int> prevResDbr(par.db2.c_str(), par.db2Index.c_str(), par.threads,
                                      DBReader<unsigned int>::USE_INDEX);
    if (idleTopK > 0) {
        prevResDbr.open(DBReader<unsigned int>::LINEAR_ACCCESS);
    }

    DBReader<unsigned int> doneDbr(par.db5.c_str(), par.db5Index.c_str(), par.threads,
                                   DBReader<unsigned int>::USE_INDEX|DBReader<unsigned int>::USE_DATA);
    doneDbr.open(DBReader<unsigned int>::LINEAR_ACCCESS);

    DBWriter resultWriter(par.db6.c_str(), par.db6Index.c_str(),
                          static_cast<unsigned int>(par.threads), par.compressed,
                          Parameters::DBTYPE_PREFILTER_RES);
    resultWriter.open();

    const bool touch = par.preloadMode != Parameters::PRELOAD_MODE_MMAP;
    IndexReader qDbr(par.db1, par.threads, IndexReader::SEQUENCES,
                     touch ? IndexReader::PRELOAD_INDEX : 0, DBReader<unsigned int>::USE_INDEX);

    std::vector<unsigned int> qComplexIndices;
    chainKeyToComplexId_t chainKeyToComplexIdMap;
    complexIdToChainKeys_t complexIdToChainKeysMap;
    getKeyToIdMapIdToKeysMapIdVec(qDbr, par.db1 + ".lookup", chainKeyToComplexIdMap,
                                  complexIdToChainKeysMap, qComplexIndices);

    // complex -> the centre of the cluster it was put in, by the previous round
    std::vector<unsigned int> complexIds;
    complexIds.reserve(complexIdToChainKeysMap.size());
    for (complexIdToChainKeys_t::const_iterator it = complexIdToChainKeysMap.begin(); it != complexIdToChainKeysMap.end(); ++it) {
        complexIds.push_back(it->first);
    }
    const size_t NO_INDEX = SIZE_MAX;
    auto indexOf = [&complexIds, NO_INDEX](unsigned int complexId) {
        std::vector<unsigned int>::const_iterator it = std::lower_bound(complexIds.begin(), complexIds.end(), complexId);
        return (it != complexIds.end() && *it == complexId) ? (size_t) (it - complexIds.begin()) : NO_INDEX;
    };
    const unsigned int NO_CENTRE = UINT_MAX;
    std::vector<unsigned int> centreOf(complexIds.size(), NO_CENTRE);
    size_t centreCount = 0;
    for (size_t id = 0; id < cluDbr.getSize(); id++) {
        const unsigned int centre = cluDbr.getDbKey(id);
        char *data = cluDbr.getData(id, 0);
        while (*data != '\0') {
            char keyBuffer[255 + 1];
            Util::parseKey(data, keyBuffer);
            const size_t idx = indexOf((unsigned int) strtoul(keyBuffer, NULL, 10));
            if (idx != NO_INDEX) {
                if (centreOf[idx] == NO_CENTRE) {
                    centreCount++;
                }
                centreOf[idx] = centre;
            }
            data = Util::skipLine(data);
        }
    }
    const size_t topK = (size_t) par.multimerExpandTopk;
    const bool bidirectional = par.covMode == Parameters::COV_MODE_BIDIRECTIONAL;
    const float minLenRatio = par.filtChainTmThr;
    Debug(Debug::INFO) << "Expanding every multimer to its neighbours' cluster centres, "
                       << centreCount << " multimers clustered\n";

    std::vector<std::vector<unsigned int> > doneCx(complexIds.size());
    std::vector<std::vector<unsigned int> > chainLengths(complexIds.size());
#pragma omp parallel
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        std::vector<unsigned int> cx;
#pragma omp for schedule(dynamic, 1)
        for (size_t qCompIdx = 0; qCompIdx < qComplexIndices.size(); qCompIdx++) {
            const unsigned int qComplexId = qComplexIndices[qCompIdx];
            const std::vector<unsigned int> &qChainKeys = complexIdToChainKeysMap.at(qComplexId);
            cx.clear();
            for (size_t i = 0; i < qChainKeys.size(); i++) {
                const size_t dId = doneDbr.getId(qChainKeys[i]);
                if (dId == DB_ENTRY_NOT_FOUND) {
                    continue;
                }
                char *data = doneDbr.getData(dId, thread_idx);
                while (*data != '\0') {
                    char keyBuffer[255 + 1];
                    Util::parseKey(data, keyBuffer);
                    chainKeyToComplexId_t::const_iterator c =
                        chainKeyToComplexIdMap.find((unsigned int) strtoul(keyBuffer, NULL, 10));
                    if (c != chainKeyToComplexIdMap.end()) {
                        cx.push_back(c->second);
                    }
                    data = Util::skipLine(data);
                }
            }
            SORT_SERIAL(cx.begin(), cx.end());
            const size_t qIdx = indexOf(qComplexId);
            doneCx[qIdx].assign(cx.begin(), std::unique(cx.begin(), cx.end()));
            if (bidirectional) {
                std::vector<unsigned int> &lengths = chainLengths[qIdx];
                lengths.reserve(qChainKeys.size());
                for (size_t i = 0; i < qChainKeys.size(); i++) {
                    const size_t sId = qDbr.sequenceReader->getId(qChainKeys[i]);
                    lengths.push_back(sId == DB_ENTRY_NOT_FOUND ? 0 : qDbr.sequenceReader->getSeqLen(sId));
                }
                SORT_SERIAL(lengths.begin(), lengths.end());
            }
        }
    }
    doneDbr.close();

    auto lengthRatio = [&chainLengths](size_t a, size_t b) {
        const std::vector<unsigned int> &x = chainLengths[a];
        const std::vector<unsigned int> &y = chainLengths[b];
        if (x.size() != y.size()) {
            return -1.0f;
        }
        float ratio = 1.0f;
        for (size_t i = 0; i < x.size(); i++) {
            const float longer = (float) std::max(x[i], y[i]);
            ratio = std::min(ratio, longer > 0.0f ? (float) std::min(x[i], y[i]) / longer : 0.0f);
        }
        return ratio;
    };

    size_t idleCount = 0;
    Debug::Progress progress(qComplexIndices.size());
#pragma omp parallel reduction(+:idleCount)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        std::vector<std::pair<unsigned int, int> > candidates;
        std::vector<std::pair<float, unsigned int> > ranked;
        resultToWrite_t result;
#pragma omp for schedule(dynamic, 1)
        for (size_t qCompIdx = 0; qCompIdx < qComplexIndices.size(); qCompIdx++) {
            const unsigned int qComplexId = qComplexIndices[qCompIdx];
            const std::vector<unsigned int> &qChainKeys = complexIdToChainKeysMap.at(qComplexId);
            const size_t qIdx = indexOf(qComplexId);
            const unsigned int qCentreOf = centreOf[qIdx];
            const unsigned int qCentre = (qCentreOf == NO_CENTRE) ? qComplexId : qCentreOf;

            candidates.clear();
            for (size_t i = 0; i < qChainKeys.size(); i++) {
                const size_t qId = alnDbr.getId(qChainKeys[i]);
                if (qId == DB_ENTRY_NOT_FOUND) {
                    continue;
                }
                char *data = alnDbr.getData(qId, thread_idx);
                while (*data != '\0') {
                    char keyBuffer[255 + 1];
                    Util::parseKey(data, keyBuffer);
                    const unsigned int tChainKey = (unsigned int) strtoul(keyBuffer, NULL, 10);
                    chainKeyToComplexId_t::const_iterator cIt = chainKeyToComplexIdMap.find(tChainKey);
                    if (cIt == chainKeyToComplexIdMap.end()) {
                        data = Util::skipLine(data);
                        continue;
                    }
                    const unsigned int tCentre = centreOf[indexOf(cIt->second)];
                    if (tCentre == NO_CENTRE) {
                        data = Util::skipLine(data);
                        continue;
                    }
                    if (tCentre == qCentre || tCentre == qComplexId) {
                        data = Util::skipLine(data);
                        continue;
                    }
                    const char *p = data;
                    while (*p != '\t' && *p != '\n' && *p != '\0') {
                        p++;
                    }
                    const int score = (*p == '\t') ? (int) strtol(p + 1, NULL, 10) : 0;
                    candidates.emplace_back(tCentre, score);
                    data = Util::skipLine(data);
                }
            }

            std::sort(candidates.begin(), candidates.end(),
                      [](const std::pair<unsigned int, int> &a, const std::pair<unsigned int, int> &b) {
                          return a.first < b.first || (a.first == b.first && a.second > b.second);
                      });
            ranked.clear();
            for (size_t c = 0; c < candidates.size(); c++) {
                if (c > 0 && candidates[c].first == candidates[c - 1].first) {
                    continue;
                }
                float score = (float) candidates[c].second;
                if (bidirectional) {
                    const float ratio = lengthRatio(qIdx, indexOf(candidates[c].first));
                    if (ratio < minLenRatio) {
                        continue;
                    }
                    score *= ratio;
                }
                ranked.emplace_back(-score, candidates[c].first);
            }
            if (topK > 0) {
                SORT_SERIAL(ranked.begin(), ranked.end());
            }
            const std::vector<unsigned int> &alreadyDoneCx = doneCx[qIdx];

            size_t limit = topK;
            if (idleTopK > 0) {
                const bool member = qCentre != qComplexId;
                bool accepted = false;
                for (size_t i = 0; member == false && i < qChainKeys.size() && accepted == false; i++) {
                    const size_t rId = prevResDbr.getId(qChainKeys[i]);
                    accepted = rId != DB_ENTRY_NOT_FOUND && prevResDbr.getEntryLen(rId) > 1;
                }
                if (accepted == false) {
                    limit = (topK == 0) ? idleTopK : std::min(topK, idleTopK);
                    idleCount++;
                }
            }
            std::vector<unsigned int> targets;
            size_t kept = 0;
            for (size_t r = 0; r < ranked.size() && (limit == 0 || kept < limit); r++) {
                const unsigned int tCx = ranked[r].second;
                if (std::binary_search(alreadyDoneCx.begin(), alreadyDoneCx.end(), tCx)) {
                    continue;
                }
                const std::vector<unsigned int> &tDoneCx = doneCx[indexOf(tCx)];
                if (bidirectional && std::binary_search(tDoneCx.begin(), tDoneCx.end(), qComplexId)) {
                    continue;
                }
                const std::vector<unsigned int> &tChainKeys = complexIdToChainKeysMap.at(tCx);
                kept++;
                targets.insert(targets.end(), tChainKeys.begin(), tChainKeys.end());
            }
            SORT_SERIAL(targets.begin(), targets.end());
            targets.erase(std::unique(targets.begin(), targets.end()), targets.end());
            result.clear();
            for (size_t t = 0; t < targets.size(); t++) {
                result.append(SSTR(targets[t]));
                result.append("\t0\t0\n");
            }
            for (size_t i = 0; i < qChainKeys.size(); i++) {
                resultWriter.writeData(result.c_str(), result.length(), qChainKeys[i], thread_idx);
            }
            progress.updateProgress();
        }
    }
    if (idleTopK > 0) {
        Debug(Debug::INFO) << idleCount << " multimers are cluster members or had nothing accepted in the previous round, kept to "
                           << idleTopK << " candidates\n";
        prevResDbr.close();
    }
    resultWriter.close(false);
    cluDbr.close();
    alnDbr.close();
    return EXIT_SUCCESS;
}
