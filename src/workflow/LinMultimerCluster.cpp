#include <cassert>

#include "FileUtil.h"
#include "CommandCaller.h"
#include "Util.h"
#include "LocalParameters.h"
#include "Debug.h"
#include "PrefilteringIndexReader.h"
#include <limits>
#include "linmultimercluster.sh.h"

void setLinMultimerClusterDefaults(LocalParameters *p) {
    p->kmerSize = 0;
    p->sensitivity = 6.0;
    p->round0Sensitivity = 4.0;
    p->groupPrefilter = 1;
    p->maxResListLen = 1000;
    p->filtChainTmThr = 0.7;
    p->filtInterfaceLddtThr = 0.3;
    p->removeTmpFiles = true;
    p->multimerPrefilterTopk = 50;
    p->multimerExpandTopk = 200;
    p->multimerExpandRounds = 3;
}

void mustsetLinMultimerCluster(LocalParameters *p) {
    p->clusteringSetMode = 1;
    if (p->filtMultTmThr + p->filtChainTmThr + p->filtInterfaceLddtThr == 0) {
        p->filtMultTmThr = 0.0001;
    }
    p->PARAM_K.wasSet = true;
    p->PARAM_S.wasSet = true;
    p->PARAM_MAX_SEQS.wasSet = true;
    p->PARAM_CLUSTER_SET_MODE.wasSet = true;
    p->PARAM_REMOVE_TMP_FILES.wasSet = true;
    p->PARAM_CHAIN_TM_THRESHOLD.wasSet = true;
    p->PARAM_INTERFACE_LDDT_THRESHOLD.wasSet = true;
}

int linmultimercluster(int argc, const char **argv, const Command &command) {
    LocalParameters &par = LocalParameters::getLocalInstance();
    par.PARAM_ADD_BACKTRACE.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_MAX_SEQS.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_MAX_REJECTED.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_MAX_ACCEPT.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_ZDROP.addCategory(MMseqsParameter::COMMAND_EXPERT);
    for (size_t i = 0; i < par.createdb.size(); i++) {
        par.createdb[i]->addCategory(MMseqsParameter::COMMAND_EXPERT);
    }
    par.PARAM_COMPRESSED.removeCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_THREADS.removeCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_V.removeCategory(MMseqsParameter::COMMAND_EXPERT);

    setLinMultimerClusterDefaults(&par);
    par.parseParameters(argc, argv, command, true, Parameters::PARSE_VARIADIC, 0);
    mustsetLinMultimerCluster(&par);

    std::string tmpDir = par.filenames.back();
    std::string hash = SSTR(par.hashParameter(command.databases, par.filenames, *command.params));
    if (par.reuseLatest) {
        hash = FileUtil::getHashFromSymLink(tmpDir + "/latest");
    }
    tmpDir = FileUtil::createTemporaryDirectory(tmpDir, hash);
    par.filenames.pop_back();

    CommandCaller cmd;
    cmd.addVariable("TMP_PATH", tmpDir.c_str());
    cmd.addVariable("RESULT", par.filenames.back().c_str());
    par.filenames.pop_back();
    cmd.addVariable("INPUT", par.filenames.back().c_str());
    par.filenames.pop_back();

    float origCovThr = par.covThr;
    par.covThr = 0.0;
    par.compBiasCorrectionScale = 0.15;
    float origSens = par.sensitivity;
    if (par.round0Sensitivity > 0.0f) {
        par.sensitivity = par.round0Sensitivity;
    }
    cmd.addVariable("PREFILTER0_PAR", par.createParameterString(par.prefilter).c_str());
    par.sensitivity = origSens;
    cmd.addVariable("PREFILTER_PAR", par.createParameterString(par.prefilter).c_str());
    double origPrefEvalThr = par.evalThr;
    par.evalThr = std::numeric_limits<double>::max();
    cmd.addVariable("UNGAPPEDPREFILTER_PAR", par.createParameterString(par.ungappedprefilter).c_str());
    par.evalThr = origPrefEvalThr;
    par.compBiasCorrectionScale = 1.0;
    par.covThr = origCovThr;

    const bool isIndex = PrefilteringIndexReader::searchForIndex(par.db1).empty() == false;
    cmd.addVariable("INDEXEXT", isIndex ? ".idx" : NULL);

    // GPU can only use the ungapped prefilter
    if (par.gpu == 1 && par.PARAM_PREF_MODE.wasSet == false) {
        par.prefMode = Parameters::PREF_MODE_UNGAPPED;
    }

    switch(par.prefMode){
        case LocalParameters::PREF_MODE_KMER:
            cmd.addVariable("PREFMODE", "KMER");
            break;
        case LocalParameters::PREF_MODE_UNGAPPED:
            cmd.addVariable("PREFMODE", "UNGAPPED");
            break;
        case LocalParameters::PREF_MODE_EXHAUSTIVE:
            cmd.addVariable("PREFMODE", "EXHAUSTIVE");
            break;
    }
    if(par.exhaustiveSearch){
        cmd.addVariable("PREFMODE", "EXHAUSTIVE");
    }
    int origSubDbMode = par.subDbMode;
    par.subDbMode = Parameters::SUBDB_MODE_SOFT;
    cmd.addVariable("CREATESUBDB_PAR", par.createParameterString(par.createsubdb).c_str());
    par.subDbMode = origSubDbMode;
    if (par.gpu == 1 && par.groupPrefilter == 1) {
        if (par.PARAM_GROUP_PREFILTER.wasSet) {
            Debug(Debug::WARNING) << "--group-prefilter does not work on a GPU database, switching it off\n";
        }
        par.groupPrefilter = 0;
    }
    cmd.addVariable("GROUP_PREFILTER", par.groupPrefilter == 1 ? "TRUE" : NULL);
    if (par.groupPrefilter == 1) {
        float origSeqId = par.seqIdThr, origCov = par.covThr;
        int origCovMode = par.covMode, origSetMode = par.clusteringSetMode;
        int origSpaced = par.spacedKmer;
        double origE = par.evalThr;
        par.clusteringSetMode = 0;
        par.evalThr = 0.001;
        par.spacedKmer = 0;
        par.seqIdThr = par.groupMinSeqId;
        par.covThr = 0.8;
        par.covMode = Parameters::COV_MODE_BIDIRECTIONAL;
        par.PARAM_MIN_SEQ_ID.wasSet = true;
        par.PARAM_C.wasSet = true;
        par.PARAM_COV_MODE.wasSet = true;
        par.PARAM_E.wasSet = true;
        cmd.addVariable("LINCLUST_PAR", par.createParameterString(par.linclustworkflow).c_str());
        par.seqIdThr = origSeqId; par.covThr = origCov; par.covMode = origCovMode;
        par.clusteringSetMode = origSetMode; par.evalThr = origE;
        par.spacedKmer = origSpaced;
    }
    cmd.addVariable("RUNNER", par.runner.c_str());

    std::string schedule;
    for (int i = 0; i < par.multimerExpandRounds; i++) {
        schedule += (i == 0 ? "0" : " 0");
    }
    schedule += " 1";
    cmd.addVariable("EXPAND_SCHEDULE", schedule.c_str());

    int origMode = par.multimerExpandMode;
    par.multimerExpandMode = 0;
    cmd.addVariable("MULTIMEREXPAND_PAR0", par.createParameterString(par.multimerexpand).c_str());
    par.multimerExpandMode = 1;
    cmd.addVariable("MULTIMEREXPAND_PAR1", par.createParameterString(par.multimerexpand).c_str());
    par.multimerExpandMode = origMode;

    par.multimerExpandMode = 0;
    cmd.addVariable("MULTIMERNEIGHBORS_PAR2", par.createParameterString(par.multimerneighbors).c_str());
    par.multimerExpandMode = origMode;
    cmd.addVariable("MULTIMERPREFILTER_PAR2", par.createParameterString(par.multimerprefilter).c_str());

    if (par.groupPrefilter == 1) {
        par.chainGroups = tmpDir + "/cgroups";
        par.PARAM_CHAIN_GROUPS.wasSet = true;
    }
    par.multimerExpandMode = 0;
    cmd.addVariable("MULTIMERNEIGHBORS_PAR", par.createParameterString(par.multimerneighbors).c_str());
    par.multimerExpandMode = origMode;
    cmd.addVariable("MULTIMERPREFILTER_PAR", par.createParameterString(par.multimerprefilter).c_str());

    double origEvalThr = par.evalThr;
    bool origAddBacktrace = par.addBacktrace;
    bool origAddBacktraceWasSet = par.PARAM_ADD_BACKTRACE.wasSet;
    float origAlnCovThr = par.covThr;
    par.evalThr = par.eValueThrExpandMultimer;
    par.addBacktrace = true;
    par.PARAM_ADD_BACKTRACE.wasSet = true;
    par.covThr = (par.covMode == Parameters::COV_MODE_BIDIRECTIONAL) ? par.filtChainTmThr : 0.0;
    cmd.addVariable("MULTIMERALIGN_PAR", par.createParameterString(par.structurealign).c_str());
    par.evalThr = origEvalThr;
    par.addBacktrace = origAddBacktrace;
    par.PARAM_ADD_BACKTRACE.wasSet = origAddBacktraceWasSet;
    par.covThr = origAlnCovThr;
    cmd.addVariable("SCOREMULTIMER_PAR", par.createParameterString(par.scoremultimer).c_str());
    cmd.addVariable("CLUSTER_PAR", par.createParameterString(par.clust).c_str());
    cmd.addVariable("REMOVE_TMP", par.removeTmpFiles ? "TRUE" : NULL);
    cmd.addVariable("VERBOSITY_PAR", par.createParameterString(par.onlyverbosity).c_str());

    std::string program = tmpDir + "/linmultimercluster.sh";
    FileUtil::writeFile(program, linmultimercluster_sh, linmultimercluster_sh_len);
    cmd.execProgram(program.c_str(), par.filenames);

    // Should never get here
    assert(false);
    return EXIT_FAILURE;
}
