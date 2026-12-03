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
    const unsigned int NO_CENTRE = UINT_MAX;
    std::vector<unsigned int> centreOf;
    size_t centreCount = 0;
    for (size_t id = 0; id < cluDbr.getSize(); id++) {
        const unsigned int centre = cluDbr.getDbKey(id);
        char *data = cluDbr.getData(id, 0);
        while (*data != '\0') {
            char keyBuffer[255 + 1];
            Util::parseKey(data, keyBuffer);
            const unsigned int complexId = (unsigned int) strtoul(keyBuffer, NULL, 10);
            if (complexId >= centreOf.size()) {
                centreOf.resize(complexId + 1, NO_CENTRE);
            }
            if (centreOf[complexId] == NO_CENTRE) {
                centreCount++;
            }
            centreOf[complexId] = centre;
            data = Util::skipLine(data);
        }
    }
    const size_t topK = (size_t) par.multimerExpandTopk;
    Debug(Debug::INFO) << "Expanding every multimer to its neighbours' cluster centres, "
                       << centreCount << " multimers clustered\n";

    size_t idleCount = 0;
    Debug::Progress progress(qComplexIndices.size());
#pragma omp parallel reduction(+:idleCount)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        std::vector<std::pair<unsigned int, int> > candidates;
        std::vector<unsigned int> alreadyDoneCx;
        std::vector<std::pair<int, unsigned int> > ranked;
        resultToWrite_t result;
#pragma omp for schedule(dynamic, 1)
        for (size_t qCompIdx = 0; qCompIdx < qComplexIndices.size(); qCompIdx++) {
            const unsigned int qComplexId = qComplexIndices[qCompIdx];
            const std::vector<unsigned int> &qChainKeys = complexIdToChainKeysMap.at(qComplexId);
            const unsigned int qCentreOf = (qComplexId < centreOf.size()) ? centreOf[qComplexId] : NO_CENTRE;
            const unsigned int qCentre = (qCentreOf == NO_CENTRE) ? qComplexId : qCentreOf;

            candidates.clear();
            for (size_t i = 0; i < qChainKeys.size(); i++) {
                const unsigned int qId = alnDbr.getId(qChainKeys[i]);
                if (qId == NOT_AVAILABLE_CHAIN_KEY) {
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
                    const unsigned int tCentre = (cIt->second < centreOf.size()) ? centreOf[cIt->second] : NO_CENTRE;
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
                ranked.emplace_back(-candidates[c].second, candidates[c].first);
            }
            if (topK > 0) {
                SORT_SERIAL(ranked.begin(), ranked.end());
            }
            // a multimer pair counts as done when either side already listed the other,
            // because the earlier round emitted it in one direction only
            alreadyDoneCx.clear();
            for (size_t i = 0; i < qChainKeys.size(); i++) {
                const unsigned int dId = doneDbr.getId(qChainKeys[i]);
                if (dId == NOT_AVAILABLE_CHAIN_KEY) {
                    continue;
                }
                char *data = doneDbr.getData(dId, thread_idx);
                while (*data != '\0') {
                    char keyBuffer[255 + 1];
                    Util::parseKey(data, keyBuffer);
                    chainKeyToComplexId_t::const_iterator c =
                        chainKeyToComplexIdMap.find((unsigned int) strtoul(keyBuffer, NULL, 10));
                    if (c != chainKeyToComplexIdMap.end()) {
                        alreadyDoneCx.push_back(c->second);
                    }
                    data = Util::skipLine(data);
                }
            }
            SORT_SERIAL(alreadyDoneCx.begin(), alreadyDoneCx.end());
            alreadyDoneCx.erase(std::unique(alreadyDoneCx.begin(), alreadyDoneCx.end()), alreadyDoneCx.end());

            size_t limit = topK;
            if (idleTopK > 0) {
                bool accepted = false;
                for (size_t i = 0; i < qChainKeys.size() && accepted == false; i++) {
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
                const std::vector<unsigned int> &tChainKeys = complexIdToChainKeysMap.at(tCx);
                // the other direction: did that multimer already list ours?
                bool done = false;
                for (size_t j = 0; j < tChainKeys.size() && done == false; j++) {
                    const unsigned int dId = doneDbr.getId(tChainKeys[j]);
                    if (dId == NOT_AVAILABLE_CHAIN_KEY) {
                        continue;
                    }
                    char *data = doneDbr.getData(dId, thread_idx);
                    while (*data != '\0') {
                        char keyBuffer[255 + 1];
                        Util::parseKey(data, keyBuffer);
                        chainKeyToComplexId_t::const_iterator c =
                            chainKeyToComplexIdMap.find((unsigned int) strtoul(keyBuffer, NULL, 10));
                        if (c != chainKeyToComplexIdMap.end() && c->second == qComplexId) {
                            done = true;
                            break;
                        }
                        data = Util::skipLine(data);
                    }
                }
                if (done) {
                    continue;
                }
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
        Debug(Debug::INFO) << idleCount << " multimers had nothing accepted in the previous round, kept to "
                           << idleTopK << " candidates\n";
        prevResDbr.close();
    }
    resultWriter.close(false);
    doneDbr.close();
    cluDbr.close();
    alnDbr.close();
    return EXIT_SUCCESS;
}
