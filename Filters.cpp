#include "Filters.h"
#include "OutputStreamer.h"
#include "OutputFileStream.h"
#include <numeric>



//*******************************************
//*        FILTERS OBJECT
//*******************************************

namespace {
	uint64_t parseOutputCount(const string& value, const char* option, bool allowScientific = false) {
		try {
			if (value.empty() || value[0] == '-' || value.find_first_of(" \t\r\n") != string::npos) {
				throw std::invalid_argument("invalid count");
			}
			size_t consumed = 0;
			if (allowScientific) {
				const long double count = std::stold(value, &consumed);
				if (consumed != value.size() || !std::isfinite(count) || count < 0 ||
					count > std::numeric_limits<uint>::max() || std::floor(count) != count) {
					throw std::invalid_argument("invalid count");
				}
				return static_cast<uint64_t>(count);
			}
			const uint64_t count = std::stoull(value, &consumed);
			if (consumed != value.size()) { throw std::invalid_argument("invalid count"); }
			return count;
		} catch (const std::exception&) {
			throw std::runtime_error(string(option) + " requires a nonnegative whole number within range: " + value);
		}
	}
	enum class FailureReasonBit : uint32_t {
		PrimerFwd = 1u << 0,
		PrimerRev = 1u << 1,
		MinLength = 1u << 2,
		MaxLength = 1u << 3,
		MinLengthAfterTrim = 1u << 4,
		AvgQuality = 1u << 5,
		QualityWindow = 1u << 6,
		MaxAmbiguousBases = 1u << 7,
		Homonucleotide = 1u << 8,
		BinomialError = 1u << 9,
		Tag = 1u << 10
	};

	inline void addFailureReason(uint32_t& mask, FailureReasonBit reason) {
		mask |= static_cast<uint32_t>(reason);
	}

	inline unsigned int failureReasonCount(uint32_t mask) {
		unsigned int count = 0;
		for (; mask != 0; mask &= (mask - 1)) {
			++count;
		}
		return count;
	}

	struct PrimaryAltThresholdResult {
		bool primaryFailed = false;
		bool rescuedByAlternate = false;
		bool alternateFailed = false;

		bool shouldFail() const {
			return primaryFailed && alternateFailed;
		}
	};

	inline PrimaryAltThresholdResult evaluatePrimaryAlt(bool primaryFailed, bool alternateConfigured, bool alternateFailed) {
		PrimaryAltThresholdResult result;
		result.primaryFailed = primaryFailed;
		if (!primaryFailed) {
			return result;
		}
		result.alternateFailed = !alternateConfigured || alternateFailed;
		result.rescuedByAlternate = alternateConfigured && !alternateFailed;
		return result;
	}
}

Filters::Filters(OptContainer* cmdArgs1) :
	PrimerL(0), PrimerR(0), PrimerL_RC(0), PrimerR_RC(0), PrimerIdx(0),
	Barcode(0), revBarcode(0), Barcode2(0), revBarcode2(0),
	HeadSmplID(0),
	hetPrimer(2, vector<string>(0)),
	collectStatistics(2), statAddition(2),
	FastaF(0), QualF(0), FastqF(0), MIDfqF(0),
	derepMinNum(0),
	SequencingRun(0),
	lMD(NULL),
	tAdapter(""), tAdapterLength(0),
	removeAdapter(false), bDoMultiplexing(true), bDoBarcode(true),
	bDoBarcode2(false), bDoBarcode2Rd1(false),
	bDoHeadSmplID(false), bBarcodeSameSize(false),
	bOneFileSample(false), curBCnumber(-1), BCoffset(0),
	bAdditionalOutput(false), b2ndRDBcPrimCk(false),
	bRevRdCk(false),
	min_l(0), min_l_merged(0), alt_min_l(0), min_l_p(-1.f), alt_min_l_p(-1.f),
	maxReadLength(0), norm2fiveNTs(false),
	max_l(10000), min_q(0.f), alt_min_q(0.f),
	BcutPrimer(true), bPrimerR(false),
	BextensivePrimerChecks(false),
	bRequireRevPrim(false), alt_bRequireRevPrim(false),
	bRequireFwdPrim(false), alt_bRequireFwdPrim(false), BcutTag(true),
	bCompletePairs(false), bShortAmplicons(false),
	minBCLength1_(0), minBCLength2_(0), maxBCLength1_(0), maxBCLength2_(0), minPrimerLength_(0), maxHomonucleotide_(0), trimHomonucleotide_(0),
	cut5PR1(0), cut5PR2(0),
	PrimerErrs(0), alt_PrimerErrs(0), barcodeErrors_(0),
	primerVariantMaxMismatches_(3), primerVariantMinCount_(0), primerVariantMinFraction_(0.f),
	primerVariantWarningFraction_(0.5f),
	MaxAmb(-1), alt_MaxAmb(-1),
	FQWwidth(0), EWwidth(0),
	RevPrimSeedL(5),
	b_BinFilBothPairs(false),
	BinFilErr(2.5), BinFilP(-1.f),
	alt_FQWthr(0), alt_EWthr(0),
	PEheaderVerWr(0), TrimStartNTs(0), TruncSeq(-1),
	userReqFastqVer(0), userReqFastqOutVer(33), maxAccumQP(-1),
	alt_maxAccumQP(-1),
	pairedSeq(-1),
	//revConstellationN(0),
	runState_(std::make_shared<SharedRunState>()),
	firstXreadsW(0), firstXreadsR(0),
	b_optiClusterSeq(false),
	b_subselectionReads(false), b_doQualFilter(true),
	b_doFilter(true),
	bDoDereplicate(false), bDoSeedExtension(false), bDoCombiSamples(false),
	maxReadsPerOFile(0), ReadsWritten(0), OFileIncre(0),
	demultiBPperSR(0),
	barcodeLengths1_(0), barcodeLengths2_(0),
	illuPEfwd(""), illuPErev(""), illuSEuni(""), illuSEidx(""),
	Bcheck4illuAdapts(false), doGoldAxe(false),
	GoldAxeMinAmpli(-1), GoldAxeMaxAmpli(-1),
	cmdArgs(cmdArgs1), passed_interval_reads(0)
{
	//csMTX[0].unlock(); 
	//csMTX[1].unlock();

	//set up objects to collect statistics on run
	collectStatistics[0] = make_shared<collectstats>();
	collectStatistics[1] = make_shared<collectstats>();

	statAddition[0] = make_shared<collectstats>();
	statAddition[1] = make_shared<collectstats>();

	GAstatistics = make_shared<GAstats>();

	mergeStats = make_shared<MEstats>();



    const string ontMode = cmdArgs->get("-ontMode", "0");
    if (ontMode != "0" && ontMode != "1") {
        throw std::runtime_error("-ontMode must be 0 or 1");
    }
    ontMode_ = ontMode == "1";
    if (cmdArgs->contains("-barcodeSearchWindow")) {
        const string value = cmdArgs->get("-barcodeSearchWindow");
        const uint64_t window = parseOutputCount(value, "-barcodeSearchWindow");
        if (value.find_first_not_of("0123456789") != string::npos || window < 1 || window > 10000) {
            throw std::runtime_error("-barcodeSearchWindow must be an integer from 1 to 10000");
        }
        barcodeSearchWindow_ = static_cast<int>(window);
    }
    const string ends = cmdArgs->get("-ontBarcodeEnds", "either");
    if (ends != "either" && ends != "both") {
        throw std::runtime_error("-ontBarcodeEnds must be either or both");
    }
    ontBarcodeBothEnds_ = ends == "both";
    if (!ontMode_ && (cmdArgs->contains("-barcodeSearchWindow") || cmdArgs->contains("-ontBarcodeEnds"))) {
        throw std::runtime_error("-barcodeSearchWindow and -ontBarcodeEnds require -ontMode 1");
    }
    if (ontMode_) {
        if (!cmdArgs->contains("-map")) {
            throw std::runtime_error("-ontMode 1 requires -map (BarcodeSequence or one FASTQ per sample)");
        }
        if ((cmdArgs->contains("-paired") && cmdArgs->get("-paired") != "1") ||
            !cmdArgs->get("-onlyPair").empty() || !cmdArgs->get("-i_MID_fastq").empty() ||
            cmdArgs->get("-GoldenAxe") == "1" || cmdArgs->get("-htsBarcode") == "BC") {
            throw std::runtime_error("-ontMode 1 supports single-end FASTQ only; paired/MID, -onlyPair, GoldenAxe and HTS barcode modes are incompatible");
        }
    }

	bool alt_bRequireRevPrimSet = false;

	string optF("");
	if (cmdArgs->find("-options") != cmdArgs->end()) {
		optF = (*cmdArgs)["-options"];
	}

	iniSpacer = (*cmdArgs)["-sample_sep"];
	//***************************************
	//default options
	int maxAmb(0), PrimerErrs(1), TagErrs(0);
	float minQual(25);
	float minL(250.f);
	int maxL(1000);
	int QualWinWidth = 50;
	float QualWinThr = 0;
	int EndWinWidth = 15;
	float EndWinThr = 20;
	int maxHomoNT(12); int trimHomoNT(12);
	bool keepTag(false), keepPrimer(false);
	bool addModConf = false;

	//set up some basic objects
	if ((*cmdArgs).find("-paired") != cmdArgs->end()) {
		pairedSeq = atoi((*cmdArgs)["-paired"].c_str()); //fakeEssentials();
		if (pairedSeq < 1 || pairedSeq>3) { cerr << "Argument \"-paired\" supplied with unknown parameter. Aborting.\n"; exit(28); }
		if ((*cmdArgs)["-onlyPair"] == "1" || (*cmdArgs)["-onlyPair"] == "2") {
			pairedSeq = 1;
		}
	}
	if (cmdArgs->find("-normRdsToFiveNTs") != cmdArgs->end()) {
		norm2fiveNTs = true;
		cerr << "Warning: normRdsToFiveNTs is not implemented!\n";
	}
	if (!(*cmdArgs)["-logLvsQ"].empty()) {
		collectStatistics[0]->setbLvsQlogsPreFilt(true);
	}
	if ((*cmdArgs)["-GoldenAxe"] == "1") { this->setGoldAxe(true, stoi((*cmdArgs)["-GoldenAxeMaxAmpli"]), stoi((*cmdArgs)["-GoldenAxeMinAmpli"])); }


	//delimit output file size to X reads
	if (cmdArgs->find("-maxReadsPerOutput") != cmdArgs->end()) {
		maxReadsPerOFile = parseOutputCount((*cmdArgs)["-maxReadsPerOutput"], "-maxReadsPerOutput");
	}
	if (cmdArgs->find("-DemultiBPperSR") != cmdArgs->end()) {
		demultiBPperSR = static_cast<uint>(parseOutputCount((*cmdArgs)["-DemultiBPperSR"], "-DemultiBPperSR", true));
	}
	//important for fastq format
	if (cmdArgs->find("-i_qual_offset") != cmdArgs->end()) {
		if ((*cmdArgs)["-i_qual_offset"] == "auto") {
			userReqFastqVer = 0;
		}
		else {
			userReqFastqVer = atoi((*cmdArgs)["-i_qual_offset"].c_str());
		}
	}

	// Unsigned members: a negative value would wrap to a huge cut.
	for (const char* option : {"-5PR1cut", "-5PR2cut"}) {
		if (atoi((*cmdArgs)[option].c_str()) < 0) {
			throw std::invalid_argument(string(option) + " must not be negative: " + (*cmdArgs)[option]);
		}
	}
	cut5PR1 = atoi((*cmdArgs)["-5PR1cut"].c_str());
	cut5PR2 = atoi((*cmdArgs)["-5PR2cut"].c_str());
	//cerr<<(*cmdArgs)["-o_qual_offset"]<<endl;
	userReqFastqOutVer = atoi((*cmdArgs)["-o_qual_offset"].c_str());
	//statistic tracker
		//do new SEED sequence selection?
	if (cmdArgs->find("-optimalRead2Cluster") != cmdArgs->end()) {
		b_optiClusterSeq = true;
	}
	//do selection of specific reads?
	if ((*cmdArgs)["-specificReads"] != "") {
		b_subselectionReads = true;
	}
	if (cmdArgs->find("-binomialFilterBothPairs") != cmdArgs->end() && (*cmdArgs)["-binomialFilterBothPairs"] == "1") {
		b_BinFilBothPairs = true;
	}

	if ((*cmdArgs)["-illuminaClip"] == "1") {
		Bcheck4illuAdapts = true;
	}
	if ((*cmdArgs)["-XfirstReadsWritten"] != "") {
		firstXreadsW = parseOutputCount((*cmdArgs)["-XfirstReadsWritten"], "-XfirstReadsWritten");
	}
	if ((*cmdArgs)["-XfirstReadsRead"] != "") {
		firstXreadsR = parseOutputCount((*cmdArgs)["-XfirstReadsRead"], "-XfirstReadsRead");
	}
	// -minReadMergeBP (command line) wins over MergeMinOverlap (options file).
	auto setMergeMinOverlap = [](const string& value, const string& name) {
		if (!is_digits(value) || atoi(value.c_str()) < 8) {
			throw std::invalid_argument(name + " must be an integer of at least 8 bases, not '" + value + "'");
		}
		ReadMerger::setMinOverlap(static_cast<unsigned>(atoi(value.c_str())));
	};
	const bool explicitMergeOverlap = cmdArgs->contains("-minReadMergeBP");
	if (explicitMergeOverlap) { setMergeMinOverlap((*cmdArgs)["-minReadMergeBP"], "-minReadMergeBP"); }






	//***************************************
	//read options
	const bool explicitDerepSearchLength = cmdArgs->contains("-derepSrchLen");
	explicitDerepSearchLength_ = explicitDerepSearchLength;
	const bool explicitDerepPrefix = cmdArgs->contains("-derepPrefix");
    const bool explicitDerepIdentity = cmdArgs->contains("-derepIdentity");
    const bool explicitDerepDiffs = cmdArgs->contains("-derepStoreDiffs");
    const bool explicitDerepQuals = cmdArgs->contains("-derepStoreQuals");
    const bool explicitDerepSubclusters = cmdArgs->contains("-derepSubclusterFasta");
    const bool explicitDerepHomopolymer = cmdArgs->contains("-derepSeedHomopolymer");
    const bool explicitDerepReassign = cmdArgs->contains("-derepReassign");
    const bool explicitDerepClusters = cmdArgs->contains("-derepCoarseClusters");
    const bool explicitDerepGlobal = cmdArgs->contains("-derepGlobal");
	ifstream opt;
	opt.open(optF.c_str(), ios::in);
	if (!opt || optF == "") {
		cerr << "NO filtering will be done on your reads (just rewriting / log files created)." << endl;
		b_doFilter = false;
		return;
	}
	string line;
	while (getline(opt, line, '\n')) {
		// Options files written on Windows: "T\r" must still compare equal to "T".
		if (!line.empty() && line.back() == '\r') { line.pop_back(); }

		if (line.length() <= 1 || line.substr(0, 1) == "#") {
			continue;
		}

		bool addMod = false;
		if (line.substr(0, 1) == "*") {
			addMod = true;
			line = line.substr(1);
		}
		string segs;
		string segs2;
		stringstream ss;
		ss << line;
		getline(ss, segs, '\t');
		getline(ss, segs2, '\t');

		if (strcmp(segs.c_str(), "minSeqLength") == 0) {
			if (addMod) {
				float tmp = (float)atof(segs2.c_str());
				alt_min_l_set = true;
				if (tmp > 1.f) {
					alt_min_l = (int)tmp;
				}
				else {
					alt_min_l = -1;
					alt_min_l_p = tmp;
				}
				if (alt_min_l != minL) { addModConf = true; }
			}
			else {
				minL = (float)atof(segs2.c_str());
			}
		} else if (strcmp(segs.c_str(), "maxSeqLength") == 0) {
			maxL = atoi(segs2.c_str());
		} else if (strcmp(segs.c_str(), "derepSrchLen") == 0) {
			if (!explicitDerepSearchLength) { (*cmdArgs)["-derepSrchLen"] = segs2; }
			explicitDerepSearchLength_ = true;
        } else if (strcmp(segs.c_str(), "derepPrefix") == 0) {
            if (!explicitDerepPrefix) { (*cmdArgs)["-derepPrefix"] = segs2; }
        } else if (segs == "derepCoarseClusters") {
            if (!explicitDerepClusters) { trim(segs2); (*cmdArgs)["-derepCoarseClusters"] = segs2; }
        } else if (segs == "derepGlobal") {
            if (!explicitDerepGlobal) { trim(segs2); (*cmdArgs)["-derepGlobal"] = segs2; }
        } else if (segs == "derepIdentity" || segs == "derepStoreQuals" || segs == "derepStoreDiffs" || segs == "derepSeedHomopolymer" || segs == "derepSubclusterFasta" || segs == "derepReassign") {
            const bool explicitOption = segs == "derepStoreQuals" ? explicitDerepQuals : segs == "derepIdentity" ? explicitDerepIdentity :
                (segs == "derepStoreDiffs" ? explicitDerepDiffs :
                (segs == "derepSubclusterFasta" ? explicitDerepSubclusters :
                (segs == "derepReassign" ? explicitDerepReassign : explicitDerepHomopolymer)));
            if (!explicitOption) { trim(segs2); (*cmdArgs)["-" + segs] = segs2; }
		} else if (strcmp(segs.c_str(), "minAvgQuality") == 0) {
			if (addMod) {
				alt_min_q = (float)atof(segs2.c_str());
				if (alt_min_q != minQual) { addModConf = true; }
			}
			else {
				minQual = (float)atof(segs2.c_str());
			}
		}
		else if (strcmp(segs.c_str(), "maxAmbiguousNT") == 0) {
			if (addMod) {
				alt_MaxAmb = atoi(segs2.c_str());
				if (maxAmb != alt_MaxAmb) { addModConf = true; }
			}
			else {
				maxAmb = atoi(segs2.c_str());

			}
		}
		else if (strcmp(segs.c_str(), "QualWindowThreshhold") == 0) {
			if (addMod) {
				alt_FQWthr = (float)atof(segs2.c_str());
				if (alt_FQWthr != QualWinThr) { addModConf = true; }
			}
			else {
				QualWinThr = (float)atof(segs2.c_str());
			}
		}
		else if (strcmp(segs.c_str(), "QualWindowWidth") == 0) {
			QualWinWidth = atoi(segs2.c_str());
		}
		else if (strcmp(segs.c_str(), "BinErrorModelMaxExpError") == 0) {
			BinFilErr = (float)atof(segs2.c_str());
			if (BinFilErr < 0) {
				cerr << "BinErrorModelMaxExpError was set to <0. Set to 0 instead.\n";
				BinFilErr = 0;
			}
		}
		else if (strcmp(segs.c_str(), "BinErrorModelAlpha") == 0) {
			BinFilP = (float)atof(segs2.c_str());
			if (BinFilP != -1.f && (BinFilP < 0.f || BinFilP>1.f)) {
				cerr << "BinErrorModelAlpha has to be between 0 and 1 (or -1 to deactivate).\nAborting..\n";
				exit(542);
			}

		}
		else if (strcmp(segs.c_str(), "TrimWindowWidth") == 0) {
			EndWinWidth = atoi(segs2.c_str());
		}
		else if (strcmp(segs.c_str(), "TrimWindowThreshhold") == 0) {
			if (addMod) {
				alt_EWthr = (float)atof(segs2.c_str());
				if (alt_EWthr != EndWinThr) { addModConf = true; }
			}
			else {
				EndWinThr = (float)atof(segs2.c_str());
			}
		}
		else if (strcmp(segs.c_str(), "maxBarcodeErrs") == 0) {
            if (ontMode_ && (segs2.empty() || segs2.find_first_not_of("0123456789") != string::npos ||
                parseOutputCount(segs2, "maxBarcodeErrs") > 3)) {
                throw std::runtime_error("ONT maxBarcodeErrs must be an integer from 0 to 3 (edit distance)");
            }
			TagErrs = atoi(segs2.c_str());
		}
		else if (strcmp(segs.c_str(), "maxPrimerErrs") == 0) {
			if (addMod) {
				alt_PrimerErrs = atoi(segs2.c_str());
				if (alt_PrimerErrs != PrimerErrs) { addModConf = true; }
			}
			else {
				PrimerErrs = atoi(segs2.c_str());
			}
		}
		else if (segs == "PrimerVariantMaxMismatches") {
			primerVariantMaxMismatches_ = atoi(segs2.c_str());
			if (primerVariantMaxMismatches_ < 1 || primerVariantMaxMismatches_ > 3) {
				cerr << "PrimerVariantMaxMismatches must be between 1 and 3. Aborting.\n";
				exit(543);
			}
		}
		else if (segs == "PrimerVariantMinCount") {
			int minCount = atoi(segs2.c_str());
			if (minCount < 0) {
				cerr << "PrimerVariantMinCount must not be negative. Aborting.\n";
				exit(545);
			}
			primerVariantMinCount_ = static_cast<uint>(minCount);
		}
		else if (segs == "PrimerVariantMinPercent") {
			primerVariantMinFraction_ = static_cast<float>(atof(segs2.c_str())) / 100.f;
			if (primerVariantMinFraction_ < 0.f || primerVariantMinFraction_ > 1.f) {
				cerr << "PrimerVariantMinPercent must be between 0 and 100. Aborting.\n";
				exit(544);
			}
		}
		else if (segs == "PrimerVariantWarningPercent") {
			primerVariantWarningFraction_ = static_cast<float>(atof(segs2.c_str())) / 100.f;
			if (primerVariantWarningFraction_ < 0.f || primerVariantWarningFraction_ > 1.f) {
				cerr << "PrimerVariantWarningPercent must be between 0 and 100. Aborting.\n";
				exit(546);
			}
		}
		else if (strcmp(segs.c_str(), "keepBarcodeSeq") == 0) {
			atoi(segs2.c_str()) == 0 ? keepTag = false : keepTag = true;
		}
		else if (strcmp(segs.c_str(), "keepPrimerSeq") == 0) {
			if (addMod) {
				// Was parsed into a value nothing read; both tiers use keepPrimerSeq.
				cerr << "Warning: *keepPrimerSeq is not supported and is ignored; keepPrimerSeq applies to both filtering tiers.\n";
			}
			else {
				atoi(segs2.c_str()) == 0 ? keepPrimer = false : keepPrimer = true;
			}
		}
		else if (strcmp(segs.c_str(), "maxHomonucleotide") == 0) {
			maxHomoNT = atoi(segs2.c_str());
		}
		else if (strcmp(segs.c_str(), "trimHomonucleotide") == 0) {
			trimHomoNT = atoi(segs2.c_str());
		}
		else if (strcmp(segs.c_str(), "maxAccumulatedError") == 0) {
			if (addMod) {
				alt_maxAccumQP = double(atof(segs2.c_str()));
				if (alt_maxAccumQP != maxAccumQP) { addModConf = true; }
			}
			else {
				maxAccumQP = double(atof(segs2.c_str()));
			}
		}
		else if (strcmp(segs.c_str(), "TechnicalAdapter") == 0) {
			tAdapter = segs2.c_str();
			transform(tAdapter.begin(), tAdapter.end(), tAdapter.begin(), ::toupper);
			tAdapterLength = (int)tAdapter.length();
			removeAdapter = true;
		}
		else if (segs == "PEheaderPairFmt") {
			PEheaderVerWr = atoi(segs2.c_str());
		}
		else if (segs == "TrimStartNTs") {
			TrimStartNTs = atoi(segs2.c_str());
		}
		else if (segs == "fastqVersion") {
			if (segs2 == "auto") {
				userReqFastqVer = 0;
			}
			else {
				userReqFastqVer = FastqVerMod(atoi(segs2.c_str()));
			}
		}
		else if (segs == "MergeMinOverlap") {
			if (!explicitMergeOverlap) { setMergeMinOverlap(segs2, "MergeMinOverlap"); }
		}
		else if (segs == "ExtensivePrimerChecks") {
			if (segs2 == "T") {
				BextensivePrimerChecks = true;
			}
		}
		else if (segs == "RejectSeqWithoutRevPrim") {
			if (addMod) {
				alt_bRequireRevPrimSet = true;
				if (segs2 == "T") {
					alt_bRequireRevPrim = true;
				}
				else { alt_bRequireRevPrim = false; }
				if (alt_bRequireRevPrim != bRequireRevPrim) { addModConf = true; }
			}
			else {
				if (segs2 == "T") {
					bRequireRevPrim = true;
				}
				else { bRequireRevPrim = false; }
			}
		}
		else if (segs == "RejectSeqWithoutFwdPrim") {
			if (addMod) {
				if (segs2 == "T") {
					alt_bRequireFwdPrim = true;
				}
				else { alt_bRequireFwdPrim = false; }
				if (alt_bRequireFwdPrim != bRequireFwdPrim) { addModConf = true; }
			}
			else {
				if (segs2 == "T") {
					bRequireFwdPrim = true;
				}
				else { bRequireFwdPrim = false; }
			}
		}
		else if (segs == "TruncateSequenceLength") {
			TruncSeq = atoi(segs2.c_str());
		}
		else if (segs == "AmpliconShortPE") {
			if (segs2 == "T") {
				bShortAmplicons = true;
			}
			else { bShortAmplicons = false; }
		}
		else if (segs == "CheckForMixedPairs") {
			if (segs2 == "T") {
				b2ndRDBcPrimCk = true;
			}
			else { b2ndRDBcPrimCk = false; }
		}
		else if (segs == "CheckForReversedSeqs") {
			if (segs2 == "T") {
				bRevRdCk = true;
			}
			else { bRevRdCk = false; }
		}
		else if (segs == "illuminaFwd") {
			illuPEfwd = segs2;
		}
		else if (segs == "illuminaRev") {
			illuPErev = segs2;
		}
		else if (segs == "illuminaSngUni") {
			illuSEuni = segs2;
		}
		else if (segs == "illuminaSngIdx") {
			illuSEidx = segs2;
		}
	}

	//report some non-std options
	if (bShortAmplicons) {
		cerr << "Checking for reverse primers on 1st read.\n";
	}
	if (b2ndRDBcPrimCk) {
		cerr << "Checking for switched pairs.\n";
	}
	// Historically the ordinary-read minimum was reduced to the truncation cap.
	// Resolve this after parsing so option order cannot change the result; merged
	// sequences and seed extension still use the configured, uncapped minimum.
	const float filteredMinL = !b_optiClusterSeq && TruncSeq > 0 && minL > 1.f
		? std::min(minL, (float)TruncSeq) : minL;
	if (!explicitDerepSearchLength_ && filteredMinL > 1.f) {
		(*cmdArgs)["-derepSrchLen"] = to_string((int)filteredMinL);
	}

	opt.close();
	//set in filter object
	this->setSeqLength(filteredMinL, maxL);
	min_l_merged = minL > 1.f ? (int)minL : min_l;
	this->setPrimerErrs(PrimerErrs);
	this->setTagErrs(TagErrs);
	this->removePrimer(!keepPrimer);
	this->removeTag(!keepTag);
	this->setMaxAmb(maxAmb);
	this->setAvgMinQual(minQual);
	this->setFloatingQWin(QualWinWidth, QualWinThr);
	this->setFloatingEWin(EndWinWidth, EndWinThr);
	this->setMaxHomo(maxHomoNT);
	this->setTrimHomo3P(trimHomoNT);

	//alternative options (mid qual filtering)
	if (addModConf) {
		if (!alt_bRequireRevPrimSet) { alt_bRequireRevPrim = bRequireRevPrim; }
		// No inheritance for the forward primer (as up to 3.54 and since 3.67): without
		// *RejectSeqWithoutFwdPrim, a read missing it becomes mid-quality instead of failing.
		if (cmdArgs->find("-o_fna") != cmdArgs->end() && (*cmdArgs)["-o_fna"].length() > 1) {
			if (cmdArgs->find("-o_fna2") == cmdArgs->end()) {
				(*cmdArgs)["-o_fna2"] = additionalFileName((*cmdArgs)["-o_fna"]);
				//(*cmdArgs)["-o_fna2"] = (*cmdArgs)["-o_fna"].substr(0,(*cmdArgs)["-o_fna"].length()-4)+".add.fna";
			}
		}
		else if (cmdArgs->find("-o_fastq") != cmdArgs->end() && (*cmdArgs)["-o_fastq"].length() > 1) {
			if (cmdArgs->find("-o_fastq2") == cmdArgs->end()) {
				(*cmdArgs)["-o_fastq2"] = additionalFileName((*cmdArgs)["-o_fastq"]);
			}
		}
		bAdditionalOutput = true;
	}
}


int Filters::fixedDereplicationLength(bool useMergedSearch) const {
    // Only an absolute minimum and an equal upper bound guarantee fixed keys.
    if (!b_doFilter || min_l_p >= 0.f || min_l <= 0) { return 0; }
    const int cap = dereplicationLengthLimit();
    int upper = max_l > 0 ? max_l : std::numeric_limits<int>::max();
    if (cap > 0) { upper = std::min(upper, cap); }
    if (upper != min_l) { return 0; }
    if (useMergedSearch && pairedSeq != 1) {
        // Merged products retain their full length, but clustering keys share
        // the ordinary-read cap. A rejected merge falls back to the R1 key.
        const int mergedMinimum = cap > 0 ? std::min(min_l_merged, cap) : min_l_merged;
        if (mergedMinimum != upper) { return 0; }
    }
    return upper;
}

void Filters::addDNAtoCStats(const shared_ptr<DNA>& d, int Pair) {
	//here should be the only place to count Barcodes!
	int easyPair = Pair < 3 ? Pair - 1 : Pair - 3;

	//csMTX[easyPair]->lock();
	collectStatistics[easyPair]->total2++;


	if (d->isGreenQual() || d->isYellowQual()) {
		this->DNAstatLQ(d, easyPair, d->isYellowQual());
		collectStatistics[easyPair]->totalSuccess++;
		if (d->isYellowQual()) {
			collectStatistics[easyPair]->totalMid++;
		}
	}
	else {
		collectStatistics[easyPair]->totalRejected++;
	}

	//some general stats that always apply:
	if (d->QualCtrl.PrimerFwdFail) {
		collectStatistics[easyPair]->PrimerFail++;
	}
	if (d->QualCtrl.PrimerRevFail) {
		collectStatistics[easyPair]->PrimerRevFail++;
	}
	if (d->QualCtrl.minLqualTrim) {
		collectStatistics[easyPair]->minLqualTrim++;
	}
	if (d->QualCtrl.TagFail) {
		collectStatistics[easyPair]->TagFail++;
	}
	if (d->QualCtrl.fail_correct_BC) {
		collectStatistics[easyPair]->fail_correct_BC++;
	}
	if (d->QualCtrl.suc_correct_BC) {
		collectStatistics[easyPair]->suc_correct_BC++;
	}
	if (d->QualCtrl.RevPrimFound) {
		collectStatistics[easyPair]->RevPrimFound++;
	}
	if (d->QualCtrl.QWinTrimmed || d->QualCtrl.AccErrTrimmed) {
		collectStatistics[easyPair]->Trimmed++;
	}
	if (d->QualCtrl.QWinTrimmed) {
		collectStatistics[easyPair]->QWinTrimmed++;
	}
	if (d->QualCtrl.AccErrTrimmed) {
		collectStatistics[easyPair]->AccErrTrimmed++;
	}
	if (d->getTA_cut()) {
		collectStatistics[easyPair]->adapterRem++;
	}

	//exit(0);

    if (d->isGreenQual() || d->isYellowQual()) {
		countBCdetected(d->getBCnumber(), easyPair, d->isYellowQual());
		//and register as success
	}
	else {
		if (d->getBarcodeDetected()) {
			//DNA is no longer useful
			failedStats2(d, easyPair);
		}
		//delete d; 
		if (d->QualCtrl.AvgQual) {
			collectStatistics[easyPair]->AvgQual++;
		}
		if (d->QualCtrl.minL) {
			collectStatistics[easyPair]->minL++;
		}
		if (d->QualCtrl.maxL) {
			collectStatistics[easyPair]->maxL++;
		}
		if (d->QualCtrl.HomoNT) {
			collectStatistics[easyPair]->HomoNT++;
		}
		if (d->QualCtrl.HomoNTtrimmed) {
			collectStatistics[easyPair]->HomoNTtrimmed++;
		}
		if (d->QualCtrl.MaxAmb) {
			collectStatistics[easyPair]->MaxAmb++;
		}
		if (d->QualCtrl.BinomialErr) {
			collectStatistics[easyPair]->BinomialErr++;
		}
		if (d->QualCtrl.QualWin) {
			collectStatistics[easyPair]->QualWin++;
		}
	}
	if (d->isDereplicated()) {
		if (d->getBarcodeDetected() && !d->isGreenQual() && !d->isYellowQual()) {
			this->statAddDerepBadSeq(d->getBCnumber());
		}
	}
	//csMTX[easyPair]->unlock();
}



Filters::Filters(Filters* of, int BCnumber, bool takeAll, size_t threads)
	:
	PrimerL(0, ""), PrimerR(0, ""),
	PrimerL_RC(0, ""), PrimerR_RC(0, ""),
	PrimerIdx(of->PrimerIdx),
	Barcode(0), revBarcode(0), Barcode2(0), revBarcode2(0),
	HeadSmplID(0), hetPrimer(2, vector<string>(0)),
	collectStatistics(2, nullptr), statAddition(2, nullptr),
	FastaF(of->FastaF), QualF(of->QualF), FastqF(of->FastqF),
	MIDfqF(of->MIDfqF), derepMinNum(of->derepMinNum),
   lMD(of->lMD),
	tAdapter(of->tAdapter), tAdapterLength(of->tAdapterLength),
	removeAdapter(of->removeAdapter), bDoMultiplexing(of->bDoMultiplexing),
	bDoBarcode(of->bDoBarcode), bDoBarcode2(of->bDoBarcode2), bDoBarcode2Rd1(of->bDoBarcode2Rd1),
	bDoHeadSmplID(of->bDoHeadSmplID),
	bBarcodeSameSize(of->bBarcodeSameSize),
    ontMode_(of->ontMode_), barcodeSearchWindow_(of->barcodeSearchWindow_),
    ontBarcodeBothEnds_(of->ontBarcodeBothEnds_),
	bOneFileSample(of->bOneFileSample), curBCnumber(BCnumber), BCoffset(of->BCoffset),
	bAdditionalOutput(of->bAdditionalOutput), b2ndRDBcPrimCk(of->b2ndRDBcPrimCk),
	bRevRdCk(of->bRevRdCk),
	min_l(of->min_l), min_l_merged(of->min_l_merged), alt_min_l(of->alt_min_l), min_l_p(of->min_l_p), alt_min_l_p(of->alt_min_l_p),
	alt_min_l_set(of->alt_min_l_set),
	maxReadLength(0), norm2fiveNTs(of->norm2fiveNTs),
	max_l(of->max_l), min_q(of->min_q), alt_min_q(of->alt_min_q),


	BcutPrimer(of->BcutPrimer),
	bPrimerR(of->bPrimerR),

	bRequireRevPrim(of->bRequireRevPrim), alt_bRequireRevPrim(of->alt_bRequireRevPrim),
	BextensivePrimerChecks(of->BextensivePrimerChecks),
	bRequireFwdPrim(of->bRequireFwdPrim), alt_bRequireFwdPrim(of->alt_bRequireFwdPrim),
	BcutTag(of->BcutTag),

	bCompletePairs(of->bCompletePairs), bShortAmplicons(of->bShortAmplicons),
	minBCLength1_(of->minBCLength1_), minBCLength2_(of->minBCLength2_), maxBCLength1_(of->maxBCLength1_), maxBCLength2_(of->maxBCLength2_), minPrimerLength_(of->minPrimerLength_), maxHomonucleotide_(of->maxHomonucleotide_), trimHomonucleotide_(of->trimHomonucleotide_),
	cut5PR1(of->cut5PR1), cut5PR2(of->cut5PR2),
	PrimerErrs(of->PrimerErrs), alt_PrimerErrs(of->alt_PrimerErrs), barcodeErrors_(of->barcodeErrors_),
	primerVariantMaxMismatches_(of->primerVariantMaxMismatches_), primerVariantMinCount_(of->primerVariantMinCount_),
	primerVariantMinFraction_(of->primerVariantMinFraction_), primerVariantWarningFraction_(of->primerVariantWarningFraction_),
	MaxAmb(of->MaxAmb), alt_MaxAmb(of->alt_MaxAmb),
	FQWwidth(of->FQWwidth), EWwidth(of->EWwidth),
	RevPrimSeedL(of->RevPrimSeedL),
	b_BinFilBothPairs(of->b_BinFilBothPairs),
	BinFilErr(of->BinFilErr), BinFilP(of->BinFilP),
	FQWthr(of->FQWthr), EWthr(of->EWthr),
	alt_FQWthr(of->alt_FQWthr), alt_EWthr(of->alt_EWthr),
	PEheaderVerWr(of->PEheaderVerWr), TrimStartNTs(of->TrimStartNTs),
	explicitDerepSearchLength_(of->explicitDerepSearchLength_), TruncSeq(of->TruncSeq),
	iniSpacer(of->iniSpacer), userReqFastqVer(of->userReqFastqVer),
	userReqFastqOutVer(of->userReqFastqOutVer), maxAccumQP(of->maxAccumQP),
	alt_maxAccumQP(of->alt_maxAccumQP),
	//BChit, BCrevhit initialize to 0 - new set, new luck
	pairedSeq(of->pairedSeq),
	//revConstellationN(0),
	// Per-thread sub-filters (takeAll) share the file set's state; a new
	// per-file filter starts a fresh decision ("new set, new luck").
	runState_(takeAll ? of->runState_ : std::make_shared<SharedRunState>()),
	barcodesReversedLocally_(takeAll ? of->barcodesReversedLocally_ : std::array<bool, 2>{false, false}),
	firstXreadsW(of->firstXreadsW), firstXreadsR(of->firstXreadsR),
	b_optiClusterSeq(of->b_optiClusterSeq), b_subselectionReads(of->b_subselectionReads),
	b_doQualFilter(of->b_doQualFilter),
	b_doFilter(of->b_doFilter),
	bDoDereplicate(of->bDoDereplicate),
	bDoSeedExtension(of->bDoSeedExtension),
	bDoCombiSamples(of->bDoCombiSamples),
	maxReadsPerOFile(of->maxReadsPerOFile),
	demultiBPperSR(of->demultiBPperSR),
	//ReadsWritten(of->ReadsWritten), OFileIncre(of->OFileIncre),
	barcodeLengths1_(0), barcodeLengths2_(0),

	illuPEfwd(of->illuPEfwd), illuPErev(of->illuPErev), illuSEuni(of->illuSEuni), illuSEidx(of->illuSEidx),
	Bcheck4illuAdapts(of->Bcheck4illuAdapts),
	doGoldAxe(of->doGoldAxe),
	GoldAxeMinAmpli(of->GoldAxeMinAmpli), GoldAxeMaxAmpli(of->GoldAxeMaxAmpli),

	SequencingRun(0), cmdArgs(of->cmdArgs), passed_interval_reads(0)
{
	cdbg("New Filter object from copy\n");
	ReadsWritten = of->writtenReads();
	OFileIncre = of->getFileIncrementor();
	//collectStatistics.resize(2); statAddition.resize(2);
	//csMTX[0] = new mutex(); csMTX[1] = new mutex();

	collectStatistics[0] = make_shared<collectstats>();
	collectStatistics[1] = make_shared<collectstats>();
	collectStatistics[0]->setbLvsQlogsPreFilt(of->collectStatistics[0]->getbLvsQlogsPreFilt());
	statAddition[0] = make_shared<collectstats>(); statAddition[1] = make_shared<collectstats>();
	GAstatistics = make_shared<GAstats>();
	mergeStats = make_shared<MEstats>();


	cdbg("New Filter::resize collectStatistics done\n");
	if (takeAll) {
		this->allResize((uint)of->PrimerIdx.size());
		PrimerIdxRev = of->PrimerIdxRev;
		PrimerIdx = of->PrimerIdx;
		Barcode = of->Barcode;
		Barcode2 = of->Barcode2;
		SampleID = of->SampleID;
		SampleID_Combi = of->SampleID_Combi;
		HeadSmplID = of->HeadSmplID;
		PrimerL = of->PrimerL;
		PrimerR = of->PrimerR;
		PrimerL_RC = of->PrimerL_RC;
		PrimerR_RC = of->PrimerR_RC;
		hetPrimer = of->hetPrimer;
		lMD = of->lMD;
		barcodeLengths1_ = of->barcodeLengths1_;
		barcodeLengths2_ = of->barcodeLengths2_;
		SequencingRun = of->SequencingRun;
		SequencingRun2id = of->SequencingRun2id;
		BarcodePreStats();

	}

}


Filters::~Filters() {
	cdbg("Deleting filter .. ");
	//	for (size_t i = 0; i < csMTX.size(); i++){
	//		delete csMTX[i];
	//	}

	//	for (size_t i = 0; i < 2; i++) { delete PostFilt[i]; delete RepStatAddition[i]; }
	//	delete PreFiltP1; delete PreFiltP2;
	//cdbg("Done\n");
}


Filters* Filters::newFilterPerBCgroup(const vector<int> idxi) {

	if (idxi.size() < 1) {
		return nullptr;
	}
	cdbg("newFilterPerBCgroup::start : " + itos(idxi[0]) + "\n");

	// get filter from main filter object passing an index for mapping?!
//	shared_ptr<Filters> filter = make_shared<Filters>(shared_from_this(), idxi[0]);
	Filters* filter = DBG_NEW Filters(this, idxi[0]);
	cdbg("newFilterPerBCgroup::star2t\n");

	// number of mapping file lines associated with that unique fastx
	unsigned int tarSize = (unsigned int)idxi.size();
	filter->allResize(tarSize);
	// PrimerIdx was copied from the main filter (indices into its primer list);
	// reset so samples without a primer do not inherit another sample's index.
	filter->PrimerIdx.assign(tarSize, -1);
	filter->PrimerIdxRev.assign(tarSize, -1);

	int tarID = -1;
	bool isDoubleBarcoded = this->doubleBarcodes();
	cdbg("newFilterPerBCgroup::Go over BCs\n");

	// iterate over every occurence of unique fa
	for (unsigned int j = 0; j < tarSize; j++) { //fill in filter
		// Get id_ of file in tar
		tarID = idxi[j];
		if (this->PrimerIdx[tarID] > -1) {
			filter->addPrimerL(this->PrimerL[this->PrimerIdx[tarID]], j);
		}
		if (this->doReversePrimers() && this->PrimerIdxRev[tarID] > -1) {
			filter->addPrimerR(this->PrimerR[this->PrimerIdxRev[tarID]], j);
		}
		filter->Barcode[j] = this->Barcode[tarID];
		if (isDoubleBarcoded) {
			filter->Barcode2[j] = this->Barcode2[tarID];
		}
		filter->SampleID[j] = this->SampleID[tarID];
		filter->SampleID_Combi[j] = this->SampleID_Combi[tarID];
		filter->HeadSmplID[j] = this->HeadSmplID[tarID];
	}
	cdbg("newFilterPerBCgroup::check 4 doubles\n");
	//sanity check no double barcodes..
	filter->checkDoubleBarcode();
	filter->singReadBC2();


	return filter;
}

void Filters::miniCheckDNA(shared_ptr<DNA> d, shared_ptr<DNA> d2) {

	int BCoffs = getBCoffset();
	bool checkSwitchedRdPairs = this->checkSwitchedRdPairs();
	bool dualBCs = this->doubleBarcodes();
	bool doBCsAtAll = this->doBarcodes();
	int pairedRd = this->isPaired();

	//needs some basic cleanups here..
	bool wasReversed;
	if (pairedRd == 2) {
		vector< shared_ptr<DNA>>tdn(0); tdn.push_back(d);
		if (d2 != nullptr) { tdn.push_back(d2); }
		else { tdn.push_back(nullptr); }
		wasReversed = this->swapReverseDNApairs(tdn);
	}
	else if (d2 == nullptr) {
		wasReversed = this->isReversedAmplicon(d);
	}

	//remove base pairs 3' or 5' ?
	if (getcut5PR1()) { d->cutSeq(0, getcut5PR1()); }
	if (getcut5PR2()) { d2->cutSeq(0, getcut5PR2()); }
	if (removeAdapter) { remove_adapter(d); }


	if (BcutPrimer || Bcheck4illuAdapts) {
		int tagIdx = 0; //for now just set to 0.. if an experiment uses > 1 primers this would need to change
		bool fwdRC = false; bool revRC = true;//if this gets changed, the read needs to be reverse complemented
		cutPrimer(d, PrimerIdx[tagIdx], fwdRC, 0, BextensivePrimerChecks);
		if (bShortAmplicons) {//also check other end of primer.. also use for PacBio amplicons
			//case for 1) long read 2) look for both primers 3) rev required
			cutPrimerRev(d, PrimerIdxRev[tagIdx], revRC, BextensivePrimerChecks);
		}
		if (d2 != nullptr) {//pair_ == 1, check for fwd primer in pair_ 2 (rev-compl)
			bool revCheck = false;// pair == -1 || pair == 0;//1:false for RC, else always a reverse check
			cutPrimerRev(d2, PrimerIdxRev[tagIdx], revCheck, false);
			if (bShortAmplicons) {//also check other end of primer..
				cutPrimer(d, PrimerIdx[tagIdx], revCheck, 1);
			}
		}
		//conditions for failing read on not finding fwd primer
		if (!d->getFwdPrimDetect() && bRequireFwdPrim) {
			d->setYellowQual(true);
		}
		//conditions for failing read on not finding rev primer
		if (d2 != nullptr && bRequireRevPrim && !d->getRevPrimDetect()) {//failed to find reverse primer
			d->setYellowQual(true);
		}
	}

}

//service function to ini OTU Seed extension 
UClinks* Filters::ini_SeedsReadsDerep(UClinks* ucl, shared_ptr<ReadSubset>& RDSset,
	shared_ptr<Dereplicate>& Dere) {
	if (this->doOptimalClusterSeq()) {
		ucl = DBG_NEW UClinks(cmdArgs);
		if (cmdArgs->find("-mergedPairs") != cmdArgs->end() && (*cmdArgs)["-mergedPairs"] == "1") {
			ucl->pairedSeqsMerged();
			this->setFloatingEWin(0, 0.f);
		}
		else {
			this->setFloatingEWin(10, 25);
		}
		//are fallback fasta sequences available?
		if ((*cmdArgs)["-OTU_fallback"] != "") {
			shared_ptr<InputStreamer> FALL = make_shared<InputStreamer>(true,
				this->getuserReqFastqVer(), (*cmdArgs)["-ignore_IO_errors"], (*cmdArgs)["-pairedRD_HD_out"], 1);
			FALL->setupFna((*cmdArgs)["-OTU_fallback"]);
			ucl->setupDefSeeds(FALL, SampleID);
		}
		ucl->activateMerger(!(*cmdArgs)["-merg_readpos"].empty() || !(*cmdArgs)["-qual_readpos"].empty());
	}
	else if (this->doSubselReads()) {
		//this will select a list of reads and distribute these into multiple files
		RDSset = make_shared<ReadSubset>((*cmdArgs)["-specificReads"], "");
	}
	else if (this->doDereplicate()) {
		Dere = make_shared<Dereplicate>(cmdArgs, this);
		//	ReadMerger* merg = DBG_NEW ReadMerger(); //create special object for these functions
		Dere->activateMerger(!(*cmdArgs)["-merg_readpos"].empty() || !(*cmdArgs)["-qual_readpos"].empty());
	}
	return ucl;
}



//simulates that in mapping file links to sequence file was given.
bool Filters::setcmdArgsFiles() {

	if (FastqF.size() == 0 && QualF.size() == 0 && FastaF.size() > 0) {
		//fasta entry but no qual entries

		string path = "";
		if (cmdArgs->find("-i_path") != cmdArgs->end() && (*cmdArgs)["-i_path"].length() >= 1) {
			path = (*cmdArgs)["-i_path"] + string("/");
		}

		QualF.resize(FastaF.size());
		for (unsigned int i = 0; i < FastaF.size(); i++) {
			string newQ = FastaF[i];
			int pos = (int)newQ.find_last_of(".");
			newQ = newQ.substr(0, pos);
			newQ += string(".qual_");
			fstream fin;
			string fullQ = path + newQ;
			fin.open(fullQ.c_str(), ios::in);
			if (fin.is_open()) {
				cerr << "Using quality file: " << fullQ << endl;
			}
			else if (cmdArgs->find("-number") != cmdArgs->end() && (*cmdArgs)["-number"] == "T") {
				;
			}
			else {
				cerr << "You did not supply a quality file for" << path + FastaF[i] << ". \nPlease give the path to your quality file as command line argument:\n  -i_qual <PathToQualityFile>\n";
				newQ = "";
				//fin.close();return false;
			}
			fin.close();
			QualF[i] = newQ;
		}
	}

	int fileSiz = (int)Barcode.size();
	//instead of max:
	if (!bDoMultiplexing) { fileSiz = 1; }

	if (FastaF.size() == 0 && FastqF.size() == 0) {
		//set up fasta/fastq vector specific to corresponding BC (that should be in this file)
		if (cmdArgs->find("-i_fastq") == cmdArgs->end()) {
			FastaF.resize(fileSiz);
			QualF.resize(fileSiz);
			for (unsigned int i = 0; i < FastaF.size(); i++) {
				FastaF[i] = (*cmdArgs)["-i_fna"];
				QualF[i] = (*cmdArgs)["-i_qual"];
			}
		}
		else {//fastq input
			vector<string> fqTmp(1, (*cmdArgs)["-i_fastq"]);
			if ((*cmdArgs)["-i_fastq"].find(";") != string::npos) {//";" denotes several files
				if (fileSiz == 1) {//no BC, 
					fqTmp = splitByCommas((*cmdArgs)["-i_fastq"], ';');
					this->allResize((uint)fqTmp.size());
					fileSiz = (int)fqTmp.size();
					cerr << "Detected " << fileSiz << " input files (pairs)." << endl;
					FastqF = fqTmp;
				}
				else {
					cerr << "Fastq string contains symbol \";\". Not allowed in input string"; exit(32);
				}
			}
			else {
				FastqF.resize(fileSiz, (*cmdArgs)["-i_fastq"]);
			}
		}
	}


	if (MIDfqF.size() == 0)
		if (cmdArgs->find("-i_MID_fastq") != cmdArgs->end()) {
			MIDfqF.resize(fileSiz, "");
			for (unsigned int i = 0; i < MIDfqF.size(); i++) {
				MIDfqF[i] = (*cmdArgs)["-i_MID_fastq"];
			}
		}


	if ((*cmdArgs)["-o_dereplicate"] != "") {
		// The real writer checks the output path after input processing.
		// Preflight must not create or truncate an existing result.
		bDoDereplicate = true;
	}

	return true;
}


//only does BC 1
void Filters::reverseTS_all_BC() {
	//	for (int i=0; i<Barcode.size();i++){
	//		reverseTS(Barcode[i]);
	//	}
	Barcode = revBarcode;
	revBarcode.resize(0);
	barcodes1_.clear();
	for (uint i = 0; i < Barcode.size(); i++) {
		barcodes1_[Barcode[i]] = i;
		barcodeLengths1_[i] = (int)Barcode[i].length();
	}

}
void Filters::reverseTS_all_BC2() {
	//	for (int i=0; i<Barcode.size();i++){
	//		reverseTS(Barcode[i]);
	//	}
	Barcode2 = revBarcode2;
	revBarcode2.resize(0);
	barcodes2_.clear();
	for (uint i = 0; i < Barcode2.size(); i++) {
		barcodes2_[Barcode2[i]] = i;
		barcodeLengths2_[i] = (int)Barcode2[i].length();
	}
}

bool Filters::isReversedAmplicon(const shared_ptr<DNA>& tdn) {
	if (ontMode_ || !checkRevRd()) {
		return false;
	}


	//BC should be already cut at this point..
	//int tagIdx = 0;//just try

	//method 1: just check if primer is found reversed, most basic and seems to work fine..
	//simple check if fwd rev primer is in reverse position: then reverse transcribe

	bool fwdRd1Primer = checkIfPrimerHits(tdn, 0, 0);
	bool fwdRd1PrimerRev = checkIfRevPrimerHits(tdn, 0, 0);
	if (fwdRd1Primer) {
		return false;
	}
	if (fwdRd1PrimerRev) {
		tdn->reverse_compliment();
		collectStatistics[0]->reversedRds++;//take stats on this
		return true;
	}

	return false;
}


vector<shared_ptr<DNA>>  Filters::GoldenAxe(vector< shared_ptr<DNA>>& tdn) {
	vector<shared_ptr<DNA>> retDNA(0);
	if (!this->isGoldAxe() || this->isPaired() != 1) {
		return retDNA;
	}
	// An empty result makes the caller count the read as processed and
	// rejected (it used to vanish from every statistic).
	if (tdn[0]->length() < 100) {
		tdn[0]->QualCtrl.minL = true;
		tdn[0]->failed();
		return retDNA;
	}
	int idx = tdn[0]->getBCnumber();
	if (idx >= 0) { idx -= BCoffset; }

	///first check if amplicon wrongly oriented..
	isReversedAmplicon(tdn[0]);

	if (idx < 0) {
		//string presentBC(""); int c_err(0);
		//idx = this->findTag(tdn[0], presentBC, c_err, true,0,true);
		idx = detectCutBC(tdn[0], true);
		if (idx < 0) {
			if (isReversedAmplicon(tdn[0])) {
				//string presentBC(""); int c_err(0);
				//idx = this->findTag(tdn[0], presentBC, c_err, true,0,true);
				idx = detectCutBC(tdn[0], true);
			}
		}
		/*if (idx >= 0) { //this should be done within "detectCutBC"
			if (this->doubleBarcodes() ) {
				int tagIdx2(-2);
				tagIdx2 = this->findTag2(tdn[0], presentBC, c_err, false, -1);
				this->dblBCeval(idx, tagIdx2, presentBC, tdn[0], nullptr);
				if (idx != tagIdx2) {
					cerr << "GA Double BC eval unsuccesful!\n"; exit(828);
				}
			}
			tdn[0]->setBCnumber(idx, getBCoffset());
		}
		*/
		if (idx >= 0) { tdn[0]->setBCnumber(idx, getBCoffset()); }
	}
	if (idx < 0) {
		tdn[0]->QualCtrl.TagFail = true;
		tdn[0]->failed();	//retDNA.push_back(tdn[0]);
		//this->addGAstats(tdn[0], retDNA);
		GAstatistics->addBaseGAStats(tdn[0], retDNA, 0, BCoffset);

		return retDNA;
	}
	if (static_cast<size_t>(idx) >= PrimerIdx.size() ||
        static_cast<size_t>(idx) >= PrimerIdxRev.size() ||
        PrimerIdx[idx] < 0 || PrimerIdxRev[idx] < 0 ||
        static_cast<size_t>(PrimerIdx[idx]) >= PrimerL.size() ||
        static_cast<size_t>(PrimerIdxRev[idx]) >= PrimerR_RC.size()) {
        throw std::runtime_error("GoldenAxe requires forward and reverse primers for each sample.");
    }
    const string& forwardPrimer = PrimerL[PrimerIdx[idx]];
    const string& reversePrimer = PrimerR_RC[PrimerIdxRev[idx]];
    if (forwardPrimer.empty() || reversePrimer.empty()) {
        throw std::runtime_error("GoldenAxe requires non-empty forward and reverse primers.");
    }
	shared_ptr<DNA> dn = tdn[0];

	int limitF = 0;
	int limitF2 = -1;
	int limitR = 0;
	int SearchL = 6000;

	vector<int> posF(0), posR(0);
	vector<bool> isRC(0), isProblem(0);


	//do fwd amplicon search
	while (1) {
		if (limitF2 > limitR) {
			limitF = limitF2;
		}
		else {
			limitF = dn->matchSeq(forwardPrimer, PrimerErrs, SearchL + limitR, limitR);
		}
		if (limitF < 0) { break; }
		limitF2 = dn->matchSeq(forwardPrimer, PrimerErrs, SearchL + limitF + 10, limitF + 10);
		//records reverse-searched primer positions
		limitR = dn->matchSeq(reversePrimer, PrimerErrs, SearchL + limitF, limitF + 1);

		if (limitF2 > 0 && limitF2 < limitR) {//something went wrong.. couldn't detect correct reverse primer?
			limitF2 = -1;
			isProblem.push_back(true);
		}
		else {
			isProblem.push_back(false);
		}

		if (limitR < 0) { break; }
		posF.push_back(limitF);	posR.push_back(limitR); isRC.push_back(false);
	}
	//do rev amplicon search
/*	limitF = 0; limitR = 0;
	while (1) {
		limitF = dn->matchSeq(PrimerL_RC[PrimerIdx[idx]], PrimerErrs, SearchL + limitR, limitR);
		//records reverse-searched primer positions
		limitR = dn->matchSeq(PrimerR[PrimerIdx[idx]], PrimerErrs, SearchL + limitF, limitF + 1);
		if (limitF < 0 || limitR < 0) { break; }
		posF.push_back(limitF);	posR.push_back(limitR); isRC.push_back(false);
	}
*/

//create new DNA objects from each subset..
	int missedGAs(0);
	for (size_t i = 0; i < posF.size(); i++) {
		retDNA.push_back(
            dn->getDNAsubseq((int)posF[i], (int)(posR[i] + reversePrimer.length()),
                dn->getId() + "_" + itos((int)i))
		);
		// The sample is already known from the parent and the sub-read starts at
		// the forward primer: mark the barcode as resolved, or filtering re-scans
		// for a barcode (with keepBarcodeSeq 1 the parent was never marked cut)
		// and fails every sub-read as "barcode not identified".
		retDNA.back()->setBarcodeCut();
		BCintoHead(idx, retDNA.back(), "", -1, false, true);

		if (i > 0) {
			int disGAs = posF[i] - posR[i - 1] - (int)reversePrimer.length();
			if (disGAs > 12) {
				//cerr << ("disGA:"+itos(disGA));
				//std::cout << "disGA" << " ";
				missedGAs++;
			}
		}
		else if (posF[i] > 100) {
			missedGAs++;
		}

		if (isProblem[i]) {
			dn->setYellowQual(true);
		}
	}
	//int X = 0;

	//collect some stats
	if (retDNA.size() == 0) {//failure to find any GA sequences..
		tdn[0]->failed();	//retDNA.push_back(tdn[0]);
	}
	else if ((GoldAxeMinAmpli != -1 && retDNA.size() < GoldAxeMinAmpli)
		||
		(GoldAxeMaxAmpli != -1 && retDNA.size() > GoldAxeMaxAmpli)) {
		tdn[0]->failed();
		retDNA.resize(0);
	}
	//this->addGAstats(dn, retDNA);
	GAstatistics->addBaseGAStats(dn, retDNA, missedGAs, BCoffset);
	//GAstatistics->addMissedGAs(missedGAs);

	return retDNA;

}

bool Filters::swapReverseDNApairs(vector< shared_ptr<DNA>>& tdn) {
	const bool revCheck = checkRevRd();
	const bool switchedCheck = checkSwitchedRdPairs();
	if ((!revCheck && !switchedCheck) || tdn[1] == nullptr) {
		return false;
	}
	auto& read1 = tdn[0];
	auto& read2 = tdn[1];
	const int pairedMode = isPaired();

	//method 1: just check if primer is found reversed, most basic and seems to work fine..
	//simple check if fwd rev primer is in reverse position: then reverse transcribe

	bool fwdRd1Primer = checkIfPrimerHits(read1, 0, 0);
	if (fwdRd1Primer) {
		return false;
	}
	if (checkIfRevPrimerHits(read1, 0, 0)) {
		read1->reverse_compliment();
		collectStatistics[0]->reversedRds++;
		read2->reverse_compliment();
		collectStatistics[1]->reversedRds++;
		return true;
	}
	else if (switchedCheck && pairedMode == 2) {
		//more complex: check if second pair has reversed primer: whole pair swap
		if (checkIfRevPrimerHits(read2, 0, 0)) {//switched pairs && reversed
			read1->reverse_compliment();
			read2->reverse_compliment();
			swap(read2, read1);
			read2->setpairREV();		read1->setpairFWD();
			// Mate tags follow the output position, not the input file.
			read1->setMateNumber(1);	read2->setMateNumber(2);
			collectStatistics[0]->swappedRds++;
			collectStatistics[0]->reversedRds++;
			collectStatistics[1]->reversedRds++;
			//but redundant logging..
			read2->constellationPairRev(true);
			read1->constellationPairRev(true);
			return true;
		}
		else if (checkIfPrimerHits(read2, 0, 0)) {//switched pairs only
			swap(read2, read1);
			read2->setpairREV();		read1->setpairFWD();
			// Mate tags follow the output position, not the input file.
			read1->setMateNumber(1);	read2->setMateNumber(2);
			collectStatistics[0]->swappedRds++;
			return true;

		}
	}



	/*
	if (BcutPrimer) {
		//1test if fwd read has primer 1
		if (cutPrimer(tdn[0], PrimerIdx[tagIdx], false, 0) ||
			//test if read2 has primer2
			cutPrimerRev(tdn[1], PrimerIdxRev[tagIdx], false)) {
			return false;
		}


		if (cutPrimerRev(tdn[0], PrimerIdxRev[tagIdx], false) ||
			cutPrimer(tdn[1], PrimerIdxRev[tagIdx], false, 0)) {
			//swap out
			shared_ptr<DNA> x = tdn[1];
			tdn[0] = tdn[1];
			tdn[1] = x;
			return true;
		}
		//reversed?
		tdn[0]->reverse_compliment();
		tdn[1]->reverse_compliment();
		if (cutPrimer(tdn[0], PrimerIdx[tagIdx], false, 0) ||
			cutPrimerRev(tdn[1], PrimerIdxRev[tagIdx], false)) {
			return true;
		}

		//no? back to normal..
		tdn[0]->reverse_compliment();
		tdn[1]->reverse_compliment();
		return false;
	}
	tagIdx = -2;
	string presentBC = ""; int c_err = 0; int chkRev1=false;
	tagIdx = findTag(tdn[0], presentBC, c_err, true, chkRev1);
	*/

	/*
	if (true && checkReversedRead && (tagIdx2 < 0 && tagIdx < 0)) {
		tdn[0]->reverse_compliment(); tdn[1]->reverse_compliment();
		Pr1 = curFil->findPrimer(tdn[0], 0, false, 0);
		Pr2 = curFil->findPrimer(tdn[1], 0, false, 0);
		tagIdx = curFil->findTag(tdn[0], presentBC, c_err, true, chkRev1);
		tagIdx2 = curFil->findTag(tdn[1], presentBC, c_err, true, chkRev2);
		revT = true;
	}
	//this is all about barcodes..
	if (checkReversedRead && tdn[0] != NULL && tagIdx < 0) {
		if (!MIDuse) { tagIdx = -2; }
		//		curFil->sTotalMinus(0);
		tdn[0]->reverse_compliment();
		MD->analyzeDNA(tdn[0], -1, 0, tagIdx, curThread);
		ch1 = tdn[0]->isGreenQual();
		isReversed = ch1;
		if (!isReversed) {//reset
			tdn[0]->reverse_compliment();
		}
	}
	*/


	return false;
}

void Filters::preFilterSeqStat(const shared_ptr<DNA>& d, int pair) {
	if (d == NULL)
		return;
	const int easyPair = (pair <= 0) ? 0 : 1;
	//csMTX[easyPair]->lock();
	collectStatistics[easyPair]->addPreFilt(d);// PreFilt.addDNAStats(d);
	updateMaxSeqL(d->length());
	//csMTX[easyPair]->unlock();
}

void Filters::updateMaxSeqL(int x) {
	// Runs for every read. The running maximum is shared by the file set's
	// filters (all worker threads), so a fractional minSeqLength no longer
	// depends on which thread a read lands in. Each filter object is used by
	// one thread; it re-derives its own minimum lengths when the shared
	// maximum has grown past the value it last applied.
	auto& shared = runState_->maxReadLength;
	int maximum = shared.load(std::memory_order_relaxed);
	while (x > maximum && !shared.compare_exchange_weak(maximum, x, std::memory_order_relaxed)) {}
	if (x > maximum) { maximum = x; }
	if (maximum <= maxReadLength) { return; }
	maxReadLength = maximum;
	if (min_l_p != -1.f) {
		min_l = (int)((float)maximum * min_l_p);
		min_l_merged = min_l;
	}
	// A fractional *minSeqLength leaves alt_min_l at -1, which would rescue every short read.
	if (alt_min_l_p != -1.f) {
		alt_min_l = (int)((float)maximum * alt_min_l_p);
	}
}
void Filters::setSeqLength(float minL, int maxL) {
	if (minL > 1.f) {
		min_l = (int)minL;
		min_l_p = -1.f;
	}
	else {
		min_l = -1;
		min_l_p = minL;
	}
	min_l_merged = min_l;
	// max_l is unsigned: test the signed argument, otherwise -1 wraps to 0xFFFFFFFF
	// and (int)max_l == -1 rejects every read.
	if (maxL < 0) {
		max_l = (uint)1e9; //100 mil should be good enough for infinite length
	} else {
		max_l = (uint)maxL;
	}
}


//ever_best is the best %id_ that was ever observed for this cluster match
bool Filters::betterSeed(shared_ptr<DNAunique> d1,
	shared_ptr<DNAunique> ref, float ever_best,
	int usePair, bool checkBC) {
	int TagIdx(0);
	if (checkBC) {
		TagIdx = -2;
	}
	//0.2% difference is still ok, but within 0.5% of the best found seed (prevent detoriating sequence match)
	//float blen = (float)ref->length() + (float)d1->length();

	//*** DNA1
	//needs to quality filter first
	if (!checkYellowAndGreen(d1, usePair, TagIdx, true, FilteringContext::Seeding)) {
		return false;
	}
	if (d1->getPair() != nullptr) {
		checkYellowAndGreen(d1->getPair(), 1, TagIdx, true, FilteringContext::Seeding);
	}
	/*float d1pid(d1->getTempFloat()), refpid(ref->getTempFloat());
	if (d1pid<refpid - 0.4f || d1pid < ever_best - 1){ return false; }
	*/
	//at least 90% length of "good" hit
//	if (d1->length() / ref->length() < RefLengthRatio) { return false; }

	return whoIsBetter(d1, d1->getPair(), d1->getMerge(),
		ref, ref->getPair(), ref->getMerge(), ever_best, true);

	//checks if the new DNA has a better overall quality
	//1 added to qual, in case no qual DNA is used
	/*
	float thScore = (1+d1->getAvgQual())*(d1pid ) * log((float)d1->length() );
	float rScore = (1+ref->getAvgQual())*(refpid ) * log((float)ref->length() );
	if (thScore > rScore){
		//also check for stable lowest score
		if (d1->minQual() > ref->minQual() - MinQualDiff && (d2 == NULL || ref2 == NULL)) { return true; }
	}
	if (d2 == NULL || ref2 == NULL) {
		return false;
	}
	*/
	//*** DNA2
	//second pair_ likely to be of worse qual_, but only direct comparison relevant here



	/*d2 irrelevant when working primarily with merged reads..
	//at least 90% length of "good" hit
	if (d2->length() / ref2->length() < RefLengthRatio) { return false; }

	//checks if the new DNA has a better overall quality
	//weigh with average id_ to OTU seed
	thScore +=(1+ d2->getAvgQual()) * log((float)d2->length()) * 97;
	rScore += (1+ref2->getAvgQual()) * log((float)ref2->length()) * 97;
	if (thScore > rScore) {
		return true;
	}
	*/

	return false;
}


//DNA qual_ check, and some extra parameters
//should be safe to call from different threads
bool Filters::checkMergedLength(const shared_ptr<DNA>& d) {
    if (!d || d->length() == 0) { return false; }
    return !check_lengthXtra(d, 0, -1, true) && !d->isYellowQual() && !d->isFailed();
}

bool Filters::checkMergedDNA(const shared_ptr<DNA>& d, bool alreadyProcessed) {
    if (!d) { return false; }
    if (alreadyProcessed) {
        // Seed extension consumes processed HQ mates. Rank their full consensus,
        // without repeating quality trims or physical primer/barcode removal.
        // Neither a cached trim nor the shared TruncateSequenceLength setting
        // may shorten a seed. Minimum/maximum sequence lengths still apply.
        d->resetTruncation();
        d->setYellowQual(false);
        d->setPassed(false);
        if (!checkMergedLength(d)) { return false; }
        d->setPassed(true);
        return true;
    }
    if (d->length() == 0) { return false; }
    // Consensus quality must be evaluated independently of either mate's
    // quality tier. Barcode assignment and completed physical cuts are retained.
    d->setYellowQual(false);
    d->setPassed(false);
    if (!b_doFilter) {
        d->setPassed(true);
        return true;
    }
    int tagIdx = d->getBCnumber() - BCoffset;
    if (tagIdx < 0 && PrimerIdx.size() <= 1) { tagIdx = 0; }
    return checkYellowAndGreen(d, 0, tagIdx, false, FilteringContext::MergedRead) && d->isGreenQual();
}

bool Filters::checkYellowAndGreen(const shared_ptr<DNA>& d, int pairPre,
	int& tagIdx, bool doSeeding, FilteringContext filteringContext) {
	int pair = max(0, pairPre);//corrects for -1 (undefined pair_) to set to 0
	const int statsPair = std::min(std::max(pair, 0), (int)collectStatistics.size() - 1);
	auto& stats = *collectStatistics[statsPair];
	const bool shouldCommitDiagnostics = filteringContext == FilteringContext::FinalFiltering;
	const bool isMerged = filteringContext == FilteringContext::MergedRead;
	bool success = true;
	bool canUsePrimerIdx = true;
	bool forwardSearchAttempted = false;
	bool reverseSearchAttempted = false;
	bool forwardSearchSucceeded = false;
	bool reverseSearchSucceeded = false;
	bool rescuedAccumError = false;
	bool rescuedQuality = false;
	bool rescuedAmbiguousBases = false;
	uint32_t failureMask = 0;
	auto markFailed = [&](FailureReasonBit reason) {
		addFailureReason(failureMask, reason);
		d->failed();
		success = false;
	};
	auto setYellowIfNotFailed = [&]() {
		if (!d->isFailed()) {
			d->setYellowQual(true);
		}
	};

	// We trim for poly-G / homonucleotide tail here, before filtering for length, and before trimming adapter sequences etc. 
	if (trimHomonucleotide_ != 0) {
		unsigned int homoNTnewlength = d->HomoNTTrim(trimHomonucleotide_);
		if (homoNTnewlength > 0) {
			d->cutSeqPseudo(homoNTnewlength);
			d->QualCtrl.HomoNTtrimmed = true;
		}
	}

	//remove technical adapter (5' of read 1; callers pass pair 0 for it, so the former
	// pairPre == -1 test never removed anything). A merged consensus starts after it.
	if (pair == 0 && !isMerged && removeAdapter) {
		remove_adapter(d);
	}

	//set in outer routines that check mid (-1) or needs to be checked here(-2)
	if (tagIdx == -2) {
		if (bDoBarcode2 && pair == 1) {
			tagIdx = detectCutBC(d, false); //barcode 2nd part
		}
		else if (bDoBarcode && pair == 0) {
			tagIdx = detectCutBC(d, true); //barcode
		}
		else {
			tagIdx = 0;
		}
	}
	if ((bDoBarcode || bDoBarcode2) && tagIdx < 0) {
		d->QualCtrl.TagFail = true;
		// Fail (not just reject) so no later alternative threshold can rescue the read
		// as mid-quality; remaining checks still run for failure-reason statistics.
		markFailed(FailureReasonBit::Tag);
		canUsePrimerIdx = false;
	}

	if ((BextensivePrimerChecks || BcutPrimer || Bcheck4illuAdapts) &&
		(tagIdx < 0 || (size_t)tagIdx >= PrimerIdx.size() || (size_t)tagIdx >= PrimerIdxRev.size())) {
		d->QualCtrl.TagFail = true;
		markFailed(FailureReasonBit::Tag);
		canUsePrimerIdx = false;
	}

	if (!ontMode_ && !isMerged && canUsePrimerIdx && BextensivePrimerChecks) {
		// pair was hard-coded to 0: read 2 was tested for the forward primer's
		// reverse complement at its 3' end, which normal read-through contains.
		if (checkIfRevPrimerHits(d, PrimerIdx[tagIdx], pair, bShortAmplicons)) {
			d->reverse_compliment(false);
		}
	}
	//bShortAmplicons checks for reverse primer on 1st read
	// Primer variants are diagnostics: record them only in final filtering, so seeding
	// re-checks of already counted reads do not count them again.
	if (canUsePrimerIdx && (BcutPrimer || Bcheck4illuAdapts ||
        (ontMode_ && (!PrimerL.empty() || !PrimerR.empty())))) {
       if (pair == 1) {//pair_ == 1, check for fwd primer in pair_ 2 (rev-compl)
			bool revCheck = false;
			reverseSearchAttempted = true;
			cutPrimerRev(d, PrimerIdxRev[tagIdx], revCheck, false, shouldCommitDiagnostics);
			if (bShortAmplicons || isMerged) {//also check other end of primer..
				forwardSearchAttempted = true;
				cutPrimer(d, PrimerIdx[tagIdx], revCheck, pair, false, shouldCommitDiagnostics);
			}
		}
		else {//pair 0 or -1
			bool fwdRC = false;
			forwardSearchAttempted = true;
			cutPrimer(d, PrimerIdx[tagIdx], fwdRC, pair, !ontMode_ && BextensivePrimerChecks, shouldCommitDiagnostics);
			if (ontMode_ || bShortAmplicons || isMerged) {//also check the reverse primer in single-end ONT reads
               bool revRC = true;
				reverseSearchAttempted = true;
				cutPrimerRev(d, PrimerIdxRev[tagIdx], revRC, !ontMode_ && BextensivePrimerChecks, shouldCommitDiagnostics);
				//case for 1) long read 2) look for both primers 3) rev required
			}
		}
		forwardSearchSucceeded = forwardSearchAttempted && d->getFwdPrimDetect();
		reverseSearchSucceeded = reverseSearchAttempted && d->getRevPrimDetect();
		//conditions for failing read on not finding fwd primer
		if (pair != 1 && !d->getFwdPrimDetect() && bRequireFwdPrim) {
			if (alt_bRequireFwdPrim) {
				d->QualCtrl.PrimerFwdFail = true;
				markFailed(FailureReasonBit::PrimerFwd);
			}
			else {
				setYellowIfNotFailed();
			}
		}
		//conditions for failing read on not finding rev primer
		if (bRequireRevPrim && !d->getRevPrimDetect()
			&& (pair != 0 || isPaired() == 1 || isMerged)  //only pair2 or 1-read-PacBio will fail
			) {//failed to find reverse primer
			if (alt_bRequireRevPrim) {
				d->QualCtrl.PrimerRevFail = true;
				markFailed(FailureReasonBit::PrimerRev);
			}
			else {
				setYellowIfNotFailed();
			}
		}

	}


	if (doSeeding) {
		//cut off low qual, hard limits
		d->qualWinPos(EWwidth, EWthr);
		return success && !d->isFailed();
	}

	// The historical cap limits ordinary reads, not full merged consensus.
	if (!isMerged) { applyLengthLimit(d); }

	if (check_lengthXtra(d, 0, -1, isMerged)) {
		markFailed(d->QualCtrl.maxL ? FailureReasonBit::MaxLength : FailureReasonBit::MinLength);
	}

	if (b_doQualFilter) {
		//second cut off low qual_
		if (d->qualWinPos(EWwidth, EWthr)) {
			// The trim ran after the length check: re-check, as the accumulated-
			// error trim does (a read trimmed below minSeqLength, even to zero
			// bases, was still written as passing).
			if (d->length() == 0 || check_lengthXtra(d, 0, -1, isMerged)) {
				d->QualCtrl.minLqualTrim = true;
				markFailed(FailureReasonBit::MinLengthAfterTrim);
			}
		}
		//cut off accumulation error larger than maxAccumQP
		if (maxAccumQP > 0.0) {
			int cP = d->qualAccumulate(maxAccumQP);
			const PrimaryAltThresholdResult accumLengthResult = evaluatePrimaryAlt(
				check_lengthXtra(d, 0, cP, isMerged),
				alt_maxAccumQP > 0.0,
				true);
			if (accumLengthResult.primaryFailed) {
				// Mark as mid-quality (yellow) when trimming due to accumulated error
				setYellowIfNotFailed();  d->QualCtrl.minLqualTrim = true;//sMinQTrim(pair_);
				bool altLengthFails = true;
				if (alt_maxAccumQP > 0.0) {
					cP = d->qualAccumulate(alt_maxAccumQP);
					altLengthFails = check_lengthXtra(d, 0, cP, isMerged);
				}
				const PrimaryAltThresholdResult altAccumResult = evaluatePrimaryAlt(true, alt_maxAccumQP > 0.0, altLengthFails);
				if (altAccumResult.shouldFail()) {//check if passes alt
					markFailed(FailureReasonBit::MinLengthAfterTrim);
				}
				else if (cP >= 0 && cP < (int)d->length()) {
					d->cutSeqPseudo(cP);
					d->QualCtrl.AccErrTrimmed = true;
					rescuedAccumError = true;
				}
			}
			else {
				d->qualAccumTrim(maxAccumQP);//) {  AccErrTrim = true; }
			}
		}


        const bool usePrimaryQualWin = (min_q > 0 || FQWthr > 0);
		const bool useAltQualWin = (alt_min_q > 0 || alt_FQWthr > 0);
		int rea(2), rea2(2);
		float avgQ(min_q);
		float avgQalt(alt_min_q);
		if (usePrimaryQualWin) {
			avgQ = d->qualWinfloat(FQWwidth, FQWthr, rea);
		}
		if ((avgQ < min_q || rea == 1) && useAltQualWin) {
			avgQalt = d->qualWinfloat(FQWwidth, alt_FQWthr, rea2);
		}
		const PrimaryAltThresholdResult avgQualResult = evaluatePrimaryAlt(avgQ < min_q, useAltQualWin, avgQalt < alt_min_q);
		if (avgQualResult.primaryFailed) {
			d->QualCtrl.AvgQual = true; //sAvgQual(pair_);
			if (avgQualResult.shouldFail()) {
				d->QualCtrl.AvgQual = true; //statAddition.AvgQual++;
				markFailed(FailureReasonBit::AvgQuality);
			}
			else {
				d->QualCtrl.AvgQual = false;
				rescuedQuality = true;
				setYellowIfNotFailed();
			}
		}
		const PrimaryAltThresholdResult qualityWindowResult = evaluatePrimaryAlt(rea == 1, useAltQualWin, rea2 == 1);
		if (qualityWindowResult.primaryFailed) {
			d->QualCtrl.QualWin = true; //sQualWin(pair_);
			if (qualityWindowResult.shouldFail()) {
				markFailed(FailureReasonBit::QualityWindow);
			}
			else {
				// Rescued by the alternate window: second tier, like the other rescues.
				rescuedQuality = true;
				setYellowIfNotFailed();
			}
		}
		if (b_BinFilBothPairs || pair == 0) {
			float ExpErr = d->binomialFilter((int)BinFilErr, BinFilP);
			if (ExpErr > BinFilErr) {
				d->QualCtrl.BinomialErr = true;
				markFailed(FailureReasonBit::BinomialError);
			}
		}
	}
	// Fused single-pass: ambiguity count + homonucleotide run detection
	if (MaxAmb >= 0 || maxHomonucleotide_ != 0) {
		int ambNTs = 0;
		bool homoOK = d->scanSequenceChecks(maxHomonucleotide_, ambNTs);
		if (!homoOK) {
			d->QualCtrl.HomoNT = true;
			markFailed(FailureReasonBit::Homonucleotide);
		}
		const PrimaryAltThresholdResult maxAmbResult = evaluatePrimaryAlt(MaxAmb >= 0 && ambNTs > MaxAmb, alt_MaxAmb != -1, ambNTs > alt_MaxAmb);
		if (maxAmbResult.primaryFailed) {
			d->QualCtrl.MaxAmb = true;
			if (maxAmbResult.shouldFail()) {
				d->QualCtrl.MaxAmb = true;
				markFailed(FailureReasonBit::MaxAmbiguousBases);
			}
			else {
				rescuedAmbiguousBases = true;
				setYellowIfNotFailed();
			}
		}
	}

	// A merged read may become too short only after consensus-quality trimming.
	// Validate the full consensus against the configured minimum.
	if (isMerged && !d->isFailed() && check_lengthXtra(d, 0, -1, true)) {
		markFailed(d->QualCtrl.maxL ? FailureReasonBit::MaxLength : FailureReasonBit::MinLengthAfterTrim);
	}

	auto commitDiagnostics = [&]() {
		if (!shouldCommitDiagnostics) {
			return;
		}
		auto incrementByMate = [pair](uint64_t& read1Counter, uint64_t& read2Counter) {
			if (pair == 1) {
				read2Counter++;
			}
			else {
				read1Counter++;
			}
		};
		if (forwardSearchSucceeded) {
			incrementByMate(stats.primerSearchSucceededFwdRead1, stats.primerSearchSucceededFwdRead2);
		}
		if (reverseSearchSucceeded) {
			incrementByMate(stats.primerSearchSucceededRevRead1, stats.primerSearchSucceededRevRead2);
		}
		if (rescuedAccumError) {
			stats.altRescueAccumError++;
		}
		if (rescuedQuality) {
			stats.altRescueQuality++;
		}
		if (rescuedAmbiguousBases) {
			stats.altRescueAmbiguousBases++;
		}
		if (d->isFailed() && failureReasonCount(failureMask) > 1) {
			stats.multiFailReads++;
		}
	};

	// Remove leading bases after barcode/primer removal, with or without a
	// mapping file (it was applied only without one).
	if (!isMerged && TrimStartNTs > 0) {
		const size_t readLen = d->length();
		if (readLen <= (unsigned int)TrimStartNTs) {
			d->QualCtrl.minL = true;
			markFailed(FailureReasonBit::MinLength);
		}
		else if (readLen - TrimStartNTs > max_l) {//length check
			d->QualCtrl.maxL = true; //sMaxLength(pair_);
			markFailed(FailureReasonBit::MaxLength);
		}
		//remove start NTs
		if (!d->isFailed()) {
			d->cutSeq(0, TrimStartNTs);
			if (check_lengthXtra(d)) {
				markFailed(d->QualCtrl.maxL ? FailureReasonBit::MaxLength : FailureReasonBit::MinLengthAfterTrim);
			}
		}
	}

	//adapter removed, quality filtering done. If no map is provided, that is all that is needed
	if (!bDoMultiplexing) {
		if (!d->isYellowQual() && !d->isFailed() && success) {
			d->setPassed(true);
		}
		commitDiagnostics();
		return success && !d->isFailed();
	}

	if (!d->isYellowQual() && !d->isFailed() && success) {
		d->setPassed(true);
	}

	commitDiagnostics();
	return success && !d->isFailed();
}
void Filters::noMapMode() {
	string noMapTxt = "sdm run in No Map Mode.";
	if (cmdArgs->find("-paired") != cmdArgs->end() && ((*cmdArgs)["-paired"] == "2" || (*cmdArgs)["-paired"] == "2")) {
		pairedSeq = 2; //fakeEssentials();
		noMapTxt += " Using paired end sequencing files.";
	}

	BcutPrimer = false; bDoBarcode = false; bDoBarcode2 = false; bDoBarcode2Rd1 = false;
	removeAdapter = false; bDoMultiplexing = false;
	bDoHeadSmplID = false;
	minBCLength1_ = 0; minBCLength2_ = 0; maxBCLength1_ = 0; maxBCLength2_ = 0; minPrimerLength_ = 0;
	cerr << noMapTxt << endl;

	///very similar in principle but easier:
	//needs to correct some parts..
	if (Bcheck4illuAdapts) {
		//BcutPrimer = true;
		fakeEssentials(false);
		PrimerIdxRev.resize(1, 0); PrimerIdx.resize(1, 0);
		if (pairedSeq) {
			string segments = illuPErev;
			trim(segments);	transform(segments.begin(), segments.end(), segments.begin(), ::toupper);
			this->addPrimerR(segments, 0);
			segments = illuPEfwd;
			trim(segments);	transform(segments.begin(), segments.end(), segments.begin(), ::toupper);
			this->addPrimerL(segments, 0);
		}
		else {
			string segments = illuSEuni;
			trim(segments);	transform(segments.begin(), segments.end(), segments.begin(), ::toupper);
			this->addPrimerL(segments, 0);
		}
	}
	else {
		fakeEssentials(true);
	}


}
void Filters::fakeEssentials(bool all) {
	//create fake entries
	Barcode.push_back("NA");
	barcodeLengths1_.push_back(0);
	barcodeLengths2_.push_back(0);
	SequencingRun.push_back("");
	SequencingRun2id[""] = vector<int>(1, 0);
	SampleID.push_back("NA"); SampleID_Combi.push_back("NA");
	HeadSmplID.push_back(""); bDoHeadSmplID = false;
	collectStatistics[0]->BarcodeDetected.push_back(-1);
	collectStatistics[1]->BarcodeDetected.push_back(-1);
	collectStatistics[0]->BarcodeDetectedFail.push_back(-1);
	collectStatistics[1]->BarcodeDetectedFail.push_back(-1);
	if (all) {
		PrimerIdx.push_back(0); PrimerL.push_back(""); PrimerL_RC.push_back("");
	}

}
void Filters::allResize(unsigned int x) {
	//cerr<<"resize "<<x<<endl;
	PrimerIdx.resize(x, 0);
	PrimerIdxRev.resize(x, 0);
	Barcode.resize(x, "");
	Barcode2.resize(x, "");
	barcodeLengths1_.resize(x, 0);
	barcodeLengths2_.resize(x, 0);
	SampleID.resize(x, "");
	SampleID_Combi.resize(x, "");
	SequencingRun.resize(x, "");

	collectStatistics[0]->BarcodeDetected.resize(x, 0);
	collectStatistics[1]->BarcodeDetected.resize(x, 0);
	collectStatistics[0]->BarcodeDetectedFail.resize(x, 0);
	collectStatistics[1]->BarcodeDetectedFail.resize(x, 0);

	statAddition[0]->BarcodeDetected.resize(x, 0);
	statAddition[0]->BarcodeDetectedFail.resize(x, 0);
	statAddition[1]->BarcodeDetected.resize(x, 0);
	statAddition[1]->BarcodeDetectedFail.resize(x, 0);
	HeadSmplID.resize(x, "");
	vector<ofbufstream*> emptVec(2, NULL);
	vector<string> emptVec2(2, "");
}

bool Filters::remove_adapter(const shared_ptr<DNA>& d) { //technical adapter
	//allows for 0 errors, no shifts
	if (d->getTA_cut()) {
		return true;
	}
	const string& se = d->getSequence();
 if (se.size() < tAdapterLength) {
		return false;
	}
	for (unsigned int i = 0; i < tAdapterLength; i++) {
		if (se[i] != tAdapter[i]) {
			return false;
		}
	}
	d->cutSeq(0, tAdapterLength);
	d->setTA_cut(true);
	return true;
}
//only identifies based on dual BCding
void Filters::dblBCeval(int& tagIdx, int& tagIdx2, string& presentBC,
	shared_ptr<DNA> tdn, shared_ptr<DNA> tdn2) {
	//bool BCfail = false;// , BCfail2 = false;

	if (tagIdx < 0 || tagIdx2 < 0 || !tdn->getBarcodeDetected() ||
		(tdn2 != nullptr && !tdn2->getBarcodeDetected())) {
		tagIdx = -1; tagIdx2 = -1;
		if (tdn != nullptr) {
			tdn->setPassed(false); /*BCfail = true; */
			tdn->setBCnumber(tagIdx, BCoffset); tdn->setYellowQual(false);
		}
		if (tdn2 != nullptr) { tdn2->setPassed(false); tdn2->setYellowQual(false); tdn2->setBCnumber(tagIdx2, BCoffset); }

		collectStatistics[0]->dblTagFail++;
		return;
	}
	string BC1 = Barcode[tagIdx];
	string BC2 = Barcode2[tagIdx2];
	bool hit(false);
	if (tagIdx == tagIdx2) {
		hit = true;
	}
	else {
		//this routine finds two matching barcodes (as several combinations are possible)
		for (uint i = 0; i < Barcode.size(); i++) {
			if (Barcode[i] == BC1 && Barcode2[i] == BC2) {
				tagIdx = i; tagIdx2 = i; hit = true; break;
			}
		}
	}

	if (!hit) {
		//no BC, useless
		tagIdx = -1; tagIdx2 = -1;
		if (tdn != nullptr) { tdn->setPassed(false); tdn->setYellowQual(false); tdn->setBCnumber(tagIdx, BCoffset); }
		if (tdn2 != nullptr) { tdn2->setPassed(false); tdn2->setYellowQual(false); tdn2->setBCnumber(tagIdx2, BCoffset); }
		return;
	}
	presentBC = BC1 + "|" + BC2;
	//add new BC info to DNA
	//also reset BC in DNA
	// pair1 selects the barcode table for orig_bc: read 1 carries Barcode, read 2 Barcode2
	// (the flags were swapped, so each header named the other mate's barcode).
	if (tdn != NULL) {
		BCintoHead(tagIdx, tdn, presentBC, -1, true, true);
		//already done in BCintoHead
	}
	if (tdn2 != NULL) {
		BCintoHead(tagIdx2, tdn2, presentBC, -1, false, true);
	}
}

//cuts & identifies - version is just for mid sequences
/*int Filters::detectCutBC(shared_ptr<DNA> d, string& presentBC, int& c_err, bool isPair1) {
	int start = findTag(d, presentBC, c_err, isPair1,0);

	if (start != -1) {
		if (BcutTag && !d->isMIDseq()) {
			//remove tag from DNA
			d->cutSeq(start, stop);
			d->setBarcodeCut();
		}
	}
	else {
		idx = -1;
	}
	return idx;
}
*/

//2nd BC on same DNA sequence (from the 3' end)
//deactivated, as now implemented in findTag()
/*
int Filters::findTag2(shared_ptr<DNA> d, string& presentBC, int& c_err,
	bool isPair1, int revChecks) {
	//cerr << "findTag2\n"; exit(2316);
	int start(-1), stop(-1);
	int idx(-1);
	int scanRegion = 34; //dna region to scan for Tag sequence_

	scanBC(d, start, stop, idx, c_err, scanRegion, presentBC, isPair1,false,true);

	if (revChecks) {
	}

	return -1;
}
*/
int Filters::findTag(const shared_ptr<DNA>& d, string& presentBC, int& c_err,
	bool isPair1, int revChecks, bool cutBC, bool endCheck) {

	//cout << "FIND TAG DO HEAD " << bDoHeadSmplID << endl;
	if (bDoHeadSmplID) {
		// Longest matching tag wins: with first-wins, "S1" claimed every "S10" read.
		int best = -1; size_t bestPos = string::npos, bestLen = 0;
		const string& oldId = d->getOldId();
		for (unsigned int i = 0; i < HeadSmplID.size(); i++) {
			const size_t pos = oldId.find(HeadSmplID[i]);
			if (pos != string::npos && HeadSmplID[i].size() > bestLen) {
				best = (int)i; bestPos = pos; bestLen = HeadSmplID[i].size();
			}
		}
		if (best >= 0) { SampleIntoHead(best, d, bestPos); }
		return best;
	}
	/*BCdecide & locBCD(BCdFWD);
	if ( !isPair1 ) {
	locBCD = BCdREV;
	}*/
	int start(-1), stop(-1);
	int idx(-1);
	int scanRegion(4); //dna region to scan for Tag sequence_
	if (!d->getTA_cut() && isPair1) {//no technical adapter found / given by user: scan wider region for barcode
		scanRegion = 14; //arbitary value
	}
	if (d->isMIDseq()) {
		if (d->length() < minBCLength1_) { return -1; }
		scanRegion = d->length() - minBCLength1_ + 1;
	}

	// Apply a reversal another thread decided before scanning with this copy's tables.
	syncBarcodeOrientation(isPair1);
	scanBC(d, start, stop, idx, c_err, scanRegion, presentBC, isPair1, false, endCheck);

	auto& orientation = runState_->barcodes[isPair1 ? 0 : 1];
	const bool decided = orientation.fixed.load();
	// Until the orientation is decided, and for good if neither orientation dominates
	// (mixed), each read is checked for reverse-complemented barcodes too.
	if (!decided || orientation.mixed.load()) {
		const bool reversed = resolveBarcodeOrientation(d, start, stop, idx, c_err, scanRegion, presentBC, isPair1, endCheck);
		if (!decided && start != -1) {
			(reversed ? orientation.reverseHits : orientation.hits).fetch_add(1, std::memory_order_relaxed);
		}
		//check if BC direction can be fixed (hits of all threads of this file set)
		if (!decided && orientation.reverseHits.load(std::memory_order_relaxed) + orientation.hits.load(std::memory_order_relaxed) > DNA_MAX_IN_MEM) {
			eval_reversingBC(isPair1);
		}
	}
	else if (idx < 0 && revChecks > 0) {
		scanBC(d, start, stop, idx, c_err, scanRegion, presentBC, isPair1, true, endCheck);
		if (idx >= 0) {
			revChecks = 0;
		}
	}
	if (start == -1) {
		idx = -1;
	}
	if (idx != -1) {
		if (cutBC && BcutTag && !d->isMIDseq()) {
			//remove tag from DNA
			if (endCheck) {
				d->cutSeq(start, -1);
			}
			else {
				d->cutSeq(0, stop);//start,stop
			}
			d->setBarcodeCut();
		}
        if (cutBC) { BCintoHead(idx, d, presentBC, c_err, isPair1); }
	}

	return idx;
}

//somewhat redundant with findTag function..
int Filters::detectCutBC(const shared_ptr<DNA>& d, bool isPair1) {
    if (ontMode_) {
        if (d->getBarcodeDetected()) { return d->getBCnumber() - BCoffset; }
        auto& stats = *collectStatistics[0];
        auto reject = [&](uint64_t& counter) {
            ++counter;
            d->setBCnumber(-1, BCoffset);
            d->QualCtrl.TagFail = true;
            return -1;
        };
        const std::string_view sequence(d->getSequence().data(), d->length());
        int begin = 0, end = static_cast<int>(sequence.size()), idx = 0, errors = 0;
        string observed;
        if (!bOneFileSample) {
            struct EndMatch {
                int sample = -1;
                DNA::BarcodeMatch hit;
                bool sampleTie = false;
            };
            const size_t extent = min(sequence.size(),
                static_cast<size_t>(barcodeSearchWindow_ - 1) + maxBCLength1_ + barcodeErrors_);
            const auto front = sequence.substr(0, extent);
            const string rear = reverseTS2(string(sequence.substr(sequence.size() - extent)));
            auto scanEnd = [&](std::string_view bases) {
                EndMatch best;
                best.hit.errors = barcodeErrors_ + 1;
                // One exact-only pass avoids dynamic programming for ordinary reads.
                for (int budget : {0, barcodeErrors_}) {
                    for (size_t sample = 0; sample < Barcode.size(); ++sample) {
                        const auto hit = DNA::matchSeq_tot(bases, Barcode[sample], budget, barcodeSearchWindow_);
                        if (hit.start < 0) { continue; }
                        if (hit.errors < best.hit.errors) {
                            best = {static_cast<int>(sample), hit, false};
                        } else if (hit.errors == best.hit.errors && best.sample != static_cast<int>(sample)) {
                            best.sampleTie = true;
                        }
                    }
                    if (best.sample >= 0 || barcodeErrors_ == 0) { break; }
                }
                return best;
            };
            const auto left = scanEnd(front), right = scanEnd(rear);
            if (left.sample >= 0 && right.sample >= 0 && !left.sampleTie && !right.sampleTie &&
                left.sample != right.sample) {
                return reject(stats.ontConflictingEnds);
            }
            if (left.sampleTie || right.sampleTie || left.hit.ambiguous || right.hit.ambiguous) {
                return reject(stats.ontAmbiguous);
            }
            if ((left.sample < 0 && right.sample < 0) ||
                (ontBarcodeBothEnds_ && (left.sample < 0 || right.sample < 0))) {
                return reject(stats.ontUnassigned);
            }
            idx = left.sample >= 0 ? left.sample : right.sample;
            if (left.sample >= 0) {
                begin = left.hit.stop;
                errors += left.hit.errors;
                observed = string(front.substr(left.hit.start, left.hit.stop - left.hit.start));
            }
            if (right.sample >= 0) {
                end -= right.hit.stop;
                errors += right.hit.errors;
                if (!observed.empty()) { observed += "|"; }
                observed += rear.substr(right.hit.start, right.hit.stop - right.hit.start);
            }
            // Overlapping windows must never turn a single physical hit into two ends.
            if (begin >= end) { return reject(stats.ontAmbiguous); }
        }

        // Symmetric end barcodes cannot establish biological strand. Reuse primer
        // matching on immutable views before any sequence or quality is modified.
        const auto insert = sequence.substr(begin, end - begin);
        const int fwdIdx = idx < (int)PrimerIdx.size() ? PrimerIdx[idx] : -1;
        const int revIdx = idx < (int)PrimerIdxRev.size() ? PrimerIdxRev[idx] : -1;
        const string fwd = fwdIdx >= 0 && fwdIdx < (int)PrimerL.size() ? PrimerL[fwdIdx] : "";
        const string rev = revIdx >= 0 && revIdx < (int)PrimerR.size() ? PrimerR[revIdx] : "";
        bool reverseRead = false;
        if (!fwd.empty() || !rev.empty()) {
            const size_t extent = min(insert.size(), static_cast<size_t>(barcodeSearchWindow_ - 1) + max(fwd.size(), rev.size()));
            const auto front = insert.substr(0, extent);
            const string rear = reverseTS2(string(insert.substr(insert.size() - extent)));
            auto hasPrimer = [&](std::string_view bases, const string& primer) {
                return !primer.empty() && DNA::matchSeq(bases, primer, PrimerErrs, barcodeSearchWindow_, 0) >= 0;
            };
            const bool forward = hasPrimer(front, fwd) || hasPrimer(rear, rev);
            const bool reverse = hasPrimer(front, rev) || hasPrimer(rear, fwd);
            if (forward && reverse) { return reject(stats.ontAmbiguous); }
            reverseRead = reverse;
        }
        if (BcutTag && !bOneFileSample) {
            if (end < static_cast<int>(sequence.size())) { d->cutSeq(end); }
            if (begin > 0) { d->cutSeq(0, begin); }
            d->setBarcodeCut();
        }
        if (reverseRead) {
            d->reverse_compliment(false);
            ++stats.reversedRds;
        }
        if (bOneFileSample && removeAdapter) { remove_adapter(d); }
        BCintoHead(idx, d, observed, errors, true);
        d->QualCtrl.suc_correct_BC = errors > 0;
        ++stats.ontAssigned;
        return idx;
    }

    if (!d->sampleBarcode().empty()) {
        // BC is a sample/library tag, already in sequencing orientation. Match
        // the complete index (or index pair), without scanning or cutting SEQ.
        int idx = -1;
        if (!bDoBarcode2) {
            const auto found = barcodes1_.find(d->sampleBarcode());
            if (found != barcodes1_.end()) idx = found->second;
        } else {
            for (size_t i = 0; i < Barcode.size(); ++i) {
                if (Barcode[i] + "-" + Barcode2[i] != d->sampleBarcode()) continue;
                if (idx >= 0) throw std::runtime_error("Ambiguous dual barcode in mapping file");
                idx = static_cast<int>(i);
            }
        }
        d->setBCnumber(idx, BCoffset);
        if (idx >= 0) {
            d->setBarcodeCut(); // No inline barcode remains to search past for primers.
            BCintoHead(idx, d, d->sampleBarcode(), 0, isPair1);
        }
        return idx;
    }
	//seq too short for BC
	if (d->length() < (isPair1 ? minBCLength1_ : minBCLength2_)) {
		return -1;
	}
	//already detected barcode
	if (d->getBarcodeCut()) {// && !scndBC) {
		return d->getBCnumber() - BCoffset;
	}
	if ((isPair1 && !bDoBarcode) || (!isPair1 && !bDoBarcode2)) {
		d->setBCnumber(0, BCoffset);
		return 0; // Local index; setBCnumber already applied the global offset.
	}

	//ok, really start looking for BC in seq
	int idx(-1);
	if (bDoHeadSmplID) {
		// Longest matching tag wins (see findTag).
		size_t bestPos = string::npos, bestLen = 0;
		const string& oldId = d->getOldId();
		for (unsigned int i = 0; i < HeadSmplID.size(); i++) {
			const size_t pos = oldId.find(HeadSmplID[i]);
			if (pos != string::npos && HeadSmplID[i].size() > bestLen) {
				idx = (int)i; bestPos = pos; bestLen = HeadSmplID[i].size();
			}
		}
		if (idx >= 0) {
			if (!bDoBarcode2) {
				SampleIntoHead(idx, d, bestPos);
			}//this has to be done AFTER two BCs are read (on a higher lvl)
			else {
				d->setBCnumber(idx, BCoffset);
			}
		}
		return idx;
	}
	else if (bOneFileSample) {
		// if theres only one sample per file then there is no need for demultiplexing
		d->setBCnumber(0, this->currentBCnumber());

		// needs to be locked when multithreading
		BCintoHead(0, d, "FileName", 0, isPair1);

		return 0;
	}




	//int start(-1);int stop(-1);
	string presentBC; int c_err(0);
	bool useBC1 = isPair1; bool useBC2 = !useBC1;
	idx = findTag(d, presentBC, c_err, useBC1, 0, true, false);

	/*
	int scanRegion=4; //dna region to scan for Tag sequence_

	if (!d->getTA_cut() && isPair1){//no technical adapter found / given by user: scan wider region for barcode
		scanRegion = 22; //arbitary value
	}
	if (d->isMIDseq() || (int)d->length() < scanRegion){
		scanRegion = d->length() - minBCLength1_ + 1;
	}

	// needs to be locked when multithreaded
	scanBC(d, start, stop, idx, c_err, scanRegion, presentBC, isPair1);



	if ( !BCdFWDREV[!isPair1].b_BCdirFix ) {
		if (start == -1){//check reverse transcription
			//d->reverseTranscribe();
			scanBC(d, start, stop, idx, c_err, scanRegion, presentBC, isPair1,true);
			//cout << "scanBCrev: " << start << "," << stop << "," << idx << "," << c_err << "," << presentBC << endl;
			if (start!=-1){
				BCdFWDREV[!isPair1].BCrevhit++;
			}
		} else {
			BCdFWDREV[!isPair1].BChit++;
		}
		//check if BC direction can be fixed
		if ( BCdFWDREV[!isPair1].BCrevhit + BCdFWDREV[!isPair1].BChit > 5000 ) {
			eval_reversingBC(isPair1);//){return -1;}
		}
	}
	if (start < 0) {
		return (-1);
	}
	if (BcutTag && !d->isMIDseq()) {
		//remove tag from DNA
		d->cutSeq(0, stop);
		d->setBarcodeCut();

		// needs to be locked when multithreaded
		BCintoHead(idx, d, presentBC, c_err, isPair1);
	}
	*/

	//check also for reverse BC on same read??? (PacBio)
	if (bDoBarcode2Rd1) {
		string presentBCX(""); int c_errX(0);
		//scan for reverse barcode..
		int idxX = findTag(d, presentBCX, c_err, useBC2, 0, true, true);

		/*
		//int startX(-1), stopX(-1);
		//int scanRegionX = 44;
		//int idxX = idx;
		//scanBC(d, startX, stopX, idxX, c_errX, scanRegionX, presentBCX,false,false,true);
		scanBC_back(d, startX, stopX, idxX, c_errX, scanRegionX, presentBCX, false, true);
		if (idxX >= 0 && BcutTag) {
			d->cutSeq(startX);
		}
		*/


		dblBCeval(idx, idxX, presentBC, d, nullptr);
		c_err = -1;

		//check a second time that barcode was correctly identified, just to be double sure...
		if (idx != idxX) {
			cerr << "(2) Unequal BC numbers:" << idx << " : " << idxX << "; in object: " << d->getBCnumber() << endl;
			cerr << "In read:" << d->getId() << endl;
			exit(835);
		}

		//cout << "scanBCrev: " << start << "," << stop << "," << idx << "," << c_err << "," << presentBC << endl;
	}


	d->setBCnumber(idx, BCoffset);

	return idx;
}

void Filters::BCintoHead(int idx, const shared_ptr<DNA>& d, std::string_view presentBC,
	const int c_err, bool pair1, bool atEnd) {
	vector<string>* locBC = (!pair1) ? &Barcode2 : &Barcode;
	const string& oldId = d->getId();
	const size_t idStop = atEnd ? oldId.size() : oldId.find_first_of(' ', 0);
	const size_t idLen = idStop == string::npos ? oldId.size() : idStop;

	const string& samplePrefix = bDoCombiSamples ? SampleID_Combi[idx] : SampleID[idx];
	string nID;
	nID.reserve(samplePrefix.size() + iniSpacer.size() + idLen + (*locBC)[idx].size() + presentBC.size() + 40);
	nID.append(samplePrefix);
	nID.append(iniSpacer);
	nID.append(oldId.data(), idLen);
	nID += " orig_bc=";
	nID += (*locBC)[idx];
	if (!presentBC.empty() && (c_err > 0 || atEnd)) {//atEnd: dbl barcode
		nID += " new_bc=";
		nID.append(presentBC.data(), presentBC.size());
		nID += " bc_diffs=";
		nID += std::to_string(c_err);
	}
	d->setNewID(nID);
	d->setBCnumber(idx, BCoffset);
}

void Filters::SampleIntoHead(const int idx, shared_ptr<DNA> d, const size_t pos) {
    std::string_view on = d->getId();
	size_t pos2 = on.find_first_of(' ', pos);
	// on2 = on.substr(0, pos) + on.substr(pos2 + 1)
	size_t part2_start = (pos2 == std::string_view::npos) ? on.size() : pos2 + 1;
	size_t part2_len = (pos2 == std::string_view::npos) ? 0 : (on.size() - part2_start);
	// on3 = on.substr(pos, pos2)  (note: original used pos2 as length param)
	std::string_view on3 = (pos2 == std::string_view::npos) ? on.substr(pos) : on.substr(pos, pos2);

	string nID = bDoCombiSamples ? SampleID_Combi[idx] : SampleID[idx];
	nID.reserve(nID.size() + iniSpacer.size() + pos + part2_len + 1 + 12 + on3.size());
	nID.append(iniSpacer);
	// append on.substr(0, pos)
	nID.append(on.data(), pos);
	// append on.substr(pos2 + 1)
	if (part2_len > 0) {
		nID.append(on.data() + part2_start, part2_len);
	}
	nID += ' ';
	nID += "orig_hdPart=";
	nID.append(on3.data(), on3.size());
	d->setNewID(nID);
	d->setBCnumber(idx, BCoffset);
}
void Filters::countBCdetected(int BC, int Pair, bool MidQ) {

	if (!bDoMultiplexing) { return; }
    const int bcIdx = BC - BCoffset;
	if (bcIdx < 0) {
		return;
	}
	if (Pair < 0) { Pair = 0; }
    if (Pair >= (int)collectStatistics.size()) { return; }
	if (!MidQ) {
      if (bcIdx < (int)collectStatistics[Pair]->BarcodeDetected.size()) {
			collectStatistics[Pair]->BarcodeDetected[bcIdx]++;
		}
	}
	else {
       if (Pair < (int)statAddition.size() && statAddition[Pair] && bcIdx < (int)statAddition[Pair]->BarcodeDetected.size()) {
			statAddition[Pair]->BarcodeDetected[bcIdx]++;
		}
	}
}
// Decides the barcode orientation once for the file set, from the hits of all
// threads. Reads seen before the decision were accepted in whichever
// orientation matched (the former "restart" of the file set had no caller, and
// the read that triggered the decision was dropped); afterwards only the chosen
// orientation is searched. Every copy swaps its own tables in
// syncBarcodeOrientation. Without an 8:1 majority (mixed) both orientations stay
// searched; fixing forward there lost every later reverse-barcode read.
void Filters::eval_reversingBC(bool fwd) {
	if (!fwd && !bDoBarcode2) {
		return;
	}
	auto& orientation = runState_->barcodes[fwd ? 0 : 1];
	std::lock_guard<std::mutex> lock(runState_->decision);
	if (orientation.fixed.load()) { return; }
	const uint64_t hits = orientation.hits.load(), reverseHits = orientation.reverseHits.load();
	if (reverseHits > hits * 8) {//use reversed_ BC ..
		orientation.reversed.store(true);
	}
	else if (hits <= reverseHits * 8) {
		orientation.mixed.store(true);
	}
	orientation.fixed.store(true); // after reversed/mixed: a reader seeing fixed also sees them
	syncBarcodeOrientation(fwd);
}

bool Filters::primerFollowsBarcode(const shared_ptr<DNA>& d, int idx, int stop) const {
	if (idx < 0 || (size_t)idx >= PrimerIdx.size()) { return false; }
	const int primer = PrimerIdx[idx];
	if (primer < 0 || (size_t)primer >= PrimerL.size() || PrimerL[primer].empty()) { return false; }
	// The window cutPrimer searches once the barcode is cut.
	return d->matchSeq(PrimerL[primer], PrimerErrs, stop + (Bcheck4illuAdapts ? 40 : 22), stop) >= 0;
}

bool Filters::resolveBarcodeOrientation(const shared_ptr<DNA>& d, int& start, int& stop, int& idx, int& c_err,
	int scanRegion, string& presentBC, bool isPair1, bool endCheck) {
	// Only a read-1 barcode at the 5' end is followed by a forward primer.
	const bool primerCheck = isPair1 && !endCheck && !d->isMIDseq() && !PrimerL.empty();
	if (start != -1 && !primerCheck) { return false; } // forward wins without primer evidence
	int rStart(-1), rStop(-1), rIdx(-1), rErr(0);
	string rPresent;
	const auto qualityFlags = d->QualCtrl;
	scanBC(d, rStart, rStop, rIdx, rErr, scanRegion, rPresent, isPair1, true, endCheck);
	if (rStart == -1) {
		if (start != -1) { d->QualCtrl = qualityFlags; } // this scan's correction flags do not apply
		return false;
	}
	// Hits in both orientations: the one followed by its sample's primer wins, forward on a tie.
	if (start != -1 && (primerFollowsBarcode(d, idx, stop) || !primerFollowsBarcode(d, rIdx, rStop))) {
		d->QualCtrl = qualityFlags;
		return false;
	}
	start = rStart; stop = rStop; idx = rIdx; c_err = rErr;
	presentBC.swap(rPresent);
	return true;
}

void Filters::syncBarcodeOrientation(bool isPair1) {
	const int direction = isPair1 ? 0 : 1;
	if (barcodesReversedLocally_[direction] || !runState_->barcodes[direction].reversed.load()) { return; }
	reverse_all_BC(); // fills the reverse-complemented tables if this copy has none yet
	if (isPair1) { reverseTS_all_BC(); }
	else { reverseTS_all_BC2(); }
	barcodesReversedLocally_[direction] = true;
}


void Filters::reverse_all_BC() {

	if (Barcode2.size() != 0 && revBarcode2.size() == 0) {
		revBarcode2 = Barcode2;
		for (int i = 0; i < (int)Barcode2.size(); i++) {
			reverseTS(revBarcode2[i]);
			//and also prep search vector..
			revBarcodes2_[revBarcode2[i]] = i;
		}
	}
	if (Barcode.size() != 0 && revBarcode.size() == 0) {
		revBarcode = Barcode;
		for (size_t i = 0; i < Barcode.size(); i++) {
			reverseTS(revBarcode[i]);
           revBarcodes1_[revBarcode[i]] = (int)i;
		}
	}

}

/*
void Filters::scanBC_rev(shared_ptr<DNA> d,int& start,int& stop,int& idx,int c_err,
					 int scanRegion,string & presentBC,
					 bool fwdStrand) {
	if (d->length() < minBCLength1_) { return; }
	//vector<string> emptyV(0), emptyV2(0);
	reverse_all_BC();
	vector<string>* localBarcodesRev;
	if ( !fwdStrand ) {
		localBarcodesRev = &(revBarcode2);
	} else {
		localBarcodesRev = &(revBarcode);
	}
	int BCs = (int) localBarcodesRev->size();

	//check each possible BC for a match
	if (barcodeErrors_ == 0){
		for (idx=0; idx< BCs; idx++){
			start = d->matchSeq_tot((*localBarcodesRev)[idx], 0, scanRegion, c_err);
			if (start!=-1){
				presentBC = (*localBarcodesRev)[idx];
				stop = start+ (int)(*localBarcodesRev)[idx].length();
				break;
			}
		}
	} else {
		vector<int> stars(0),idxses(0);
		bool zeroErr = false;
		//this version tries all BC's and if there are more than one possible match, will reject all matches
		for (idx=0; idx< BCs; idx++){
			start = d->matchSeq_tot((*localBarcodesRev)[idx], barcodeErrors_, scanRegion, c_err);
			if (start!=-1){
				if (c_err==0){
					stop = start+ (int) (*localBarcodesRev)[idx].length();
					presentBC = (*localBarcodesRev)[idx];
					zeroErr = true;
					break;
				}
				stars.push_back(start);
				idxses.push_back(idx);
			}
		}
		if (!zeroErr && stars.size()>0){
			//int pair_ = (int)!fwdStrand;//d->getReadMatePos();
			if (stars.size() > 1){//too many matches, thus true seq can't be found
				//currently only have only one BC, could be changed in future
				//sTagNotCorrected(pair_);
				d->QualCtrl.fail_correct_BC = true;
				idx=-1; start = -1;
				return;
			}
			d->QualCtrl.suc_correct_BC = true;
			//sTagCorrected(pair_);// collectStatistics.suc_correct_BC++;
			start = stars[0];
			idx = idxses[0];
			stop = start+(int)(*localBarcodesRev)[idx].length();
			presentBC = d->getSubSeq(start,stop);
		}
	}
	if (start == -1) {
		idx = -1;
	}

}
*/
/*
void Filters::scanBC_back(shared_ptr<DNA> d, int& start, int& stop, int& idx, int c_err,
	int scanRegion, string& presentBC,
	bool useBC1, bool revBC) {
	if (d->length() < minBCLength1_) { return; }
	//vector<string> emptyV(0), emptyV2(0);
	if (revBC) {
		reverse_all_BC();
	}
	vector<string>* locBC;
	if (!useBC1) {
		if (revBC) {
			locBC = &(revBarcode2);
		} else {
			locBC = &(Barcode2);
		}
	}
	else {
		if (revBC) {
			locBC = &(revBarcode);
		}
		else {
			locBC = &(Barcode);
		}
	}
	int BCs = (int)locBC->size();

	//check each possible BC for a match
	if (barcodeErrors_ == 0) {
		for (; idx < BCs; idx++) {
			start = d->matchSeqRev((*locBC)[idx], 0, scanRegion, c_err);
			if (start != -1) {
				presentBC = (*locBC)[idx];
				stop = start + (int)(*locBC)[idx].length();
				break;
			}
		}
	}
	else {
		vector<int> stars(0), idxses(0);
		bool zeroErr = false;
		//this version tries all BC's and if there are more than one possible match, will reject all matches
		for (; idx < BCs; idx++) {
			start = d->matchSeqRev((*locBC)[idx], (*locBC)[idx].size(), scanRegion, c_err);
			if (start != -1) {
				if (c_err == 0) {
					stop = start + (int)(*locBC)[idx].length();
					presentBC = (*locBC)[idx];
					zeroErr = true;
					break;
				}
				stars.push_back(start);
				idxses.push_back(idx);
			}
		}
		if (!zeroErr && stars.size() > 0) {
			//int pair_ = (int)!fwdStrand;//d->getReadMatePos();
			if (stars.size() > 1) {//too many matches, thus true seq can't be found
				//currently only have only one BC, could be changed in future
				//sTagNotCorrected(pair_);
				d->QualCtrl.fail_correct_BC = true;
				idx = -1; start = -1;
				return;
			}
			d->QualCtrl.suc_correct_BC = true;
			//sTagCorrected(pair_);// collectStatistics.suc_correct_BC++;
			start = stars[0];
			idx = idxses[0];
			stop = start + (int)(*locBC)[idx].length();
			presentBC = d->getSubSeq(start, stop);
		}

	}
	if (start < 0) {
		idx = -1;
	}
}

*/

void Filters::scanBC(shared_ptr<DNA> d, int& start, int& stop, int& idx, int& c_err,
	int scanRegion, string& presentBC, bool fwdStrand, bool revBC, bool endScan) {
    start = stop = idx = -1; c_err = 0; presentBC.clear();
	bool leaveFunction = false;


	//    cout << "scanBC variables: " << endl;
	//    cout << "start: " << start << endl;
	//    cout << "stop: " << stop << endl;
	//    cout << "idx: " << idx << endl;
	//    cout << "scanRegion: " << scanRegion << endl;
	//    cout << "presentBC: " << presentBC << endl;

			//check each possible BC for a match
			//TODO: check for BC using suffix tree
			//vector<string> emptyV(0);

			//BarcodeMap &localBarcodes(emptyBarcodes);
			//BarcodeMap& localBarcodes(emptyBarcodes);
			//BarcodeMap* localBarcodes = nullptr;
	if (revBC) {
		reverse_all_BC();
	}


	BarcodeMap* localBarcodes = &emptyBarcodes;
	vector<int>* localBarcodeLengths;


	// was locked with an omp pragma
	unsigned int maxBCLength;
	unsigned int minBCLength;
	if (fwdStrand) {
		if (revBC) {
			localBarcodes = &revBarcodes1_;
		}
		else {
			localBarcodes = &barcodes1_;
		}
		localBarcodeLengths = &barcodeLengths1_;
		maxBCLength = maxBCLength1_;
		minBCLength = minBCLength1_;
	}
	else {
		if (revBC) {
			localBarcodes = &revBarcodes2_;
		}
		else { localBarcodes = &barcodes2_; }
		localBarcodeLengths = &barcodeLengths2_;
		maxBCLength = maxBCLength2_;
		minBCLength = minBCLength2_;
	}
	if (minBCLength == 0 || d->length() < minBCLength) {
		return;
	}

	int seqLen = d->length();

	//    cout << "minBCLength: " << minBCLength << endl;
	//    cout << "maxBCLength: " << maxBCLength << endl;
	//    cout << "barcodeErrs: " << barcodeErrors_ << endl;
	//

		//bool found = false;


    // Use a thread-local scratch string to avoid repeated allocations for temporary substring
	thread_local std::string scratch;
	for (int start2 = 0; start2 < min(scanRegion, seqLen - (int)maxBCLength + 1); start2++) {
		start = endScan ? (seqLen - start2 - maxBCLength) : start2;
		if (start < 0) { break; }
		// get a non-owning view of the substring
		std::string_view test = d->getSubSeq(start, (int)maxBCLength);
		// assign into scratch (reuses capacity across iterations/threads) for map lookup
		scratch.assign(test.data(), test.size());
		auto barcodeIterator = localBarcodes->find(scratch);

		if (barcodeIterator != localBarcodes->end()) {// set index if found
			idx = (*barcodeIterator).second;
			stop = start + (int)(*localBarcodeLengths)[idx];
			presentBC.assign(test.data(), test.size()); // copy into output string
			return;
		}
	}



	start = -1;
	if (barcodeErrors_ != 0 || minBCLength != maxBCLength) {
		vector<int> stars(0), indices(0), errors;
		bool zeroErr = false;

		//this version tries all BC's and if there are more than one possible match, will reject all matches
		for (auto jx = localBarcodes->begin(); jx != localBarcodes->end(); jx++) {
			start = d->matchSeq_tot((*jx).first, barcodeErrors_, scanRegion, c_err, endScan);
			if (start != -1) {
				idx = (*jx).second;
				if (c_err == 0) {
					stop = start + (int)(*localBarcodeLengths)[idx];
					presentBC = d->getSubSeq(start, (*localBarcodeLengths)[idx]);
					zeroErr = true;
					break;
				}
				stars.push_back(start);
				indices.push_back(idx);
                errors.push_back(c_err);
			}
		}
		if (!zeroErr && stars.size() > 0) {
			if (stars.size() > 1) {//too many matches, thus true seq can't be found
				//sTagNotCorrected(pair_);
				d->QualCtrl.fail_correct_BC = true;
				idx = -1;
				start = -1;
				return;
				//leaveFunction = true;
			}
			if (!leaveFunction) {
				d->QualCtrl.suc_correct_BC = true;
				//sTagCorrected(pair_);// collectStatistics.suc_correct_BC++;

				start = stars[0];
				idx = indices[0];
                c_err = errors[0];
				stop = start + (int)(*localBarcodeLengths)[idx];
				presentBC = d->getSubSeq(start, (*localBarcodeLengths)[idx]);
			}
		}


	}

	if (start == -1) {
		idx = -1;
	}


	return;
}

bool Filters::checkIfRevPrimerHits(shared_ptr<DNA> d, int primerID, int pair, bool twoPrimers) {
    if (primerID < 0) { return false; }
	// Forward primer already found: orientation is confirmed, so the read is not reversed
	// (returning true here made callers reverse-complement a correctly oriented read).
	if (d->getFwdPrimDetect()) {
		return false;
	}
	int start(-1), stop(-1);
	int tolerance(30); //, startSearch(0);
	int QS = d->length(); int limit = max(QS >> 1, QS - 150); stop = QS;
	if (pair == 1 && (size_t)primerID < PrimerR_RC.size()) {
		start = d->matchSeqRev(PrimerR_RC[primerID], PrimerErrs, limit);
		if (start != -1) {
			return true;
		}
	}
	if ((pair != 1 || twoPrimers) && (size_t)primerID < PrimerL_RC.size()) {
		start = d->matchSeqRev(PrimerL_RC[primerID], PrimerErrs, limit);
	}

	if (start != -1) {
		return true;
	}

	return false;

}
bool Filters::passedReads(int n) {
	if (collectStatistics[0]->total - passed_interval_reads > static_cast<uint64_t>(n)) {
		passed_interval_reads = collectStatistics[0]->total;
		return true;
	}
	return false;
}

bool Filters::checkIfPrimerHits(shared_ptr<DNA> d, int primerID, int pair) {
    const auto& primers = pair == 1 ? PrimerR : PrimerL;
    if (primerID < 0 || (size_t)primerID >= primers.size() || primers[primerID].empty()) { return false; }
	if (d->getFwdPrimDetect()) {
		return true;
	}
	int start(-1), stop(-1);
	int tolerance(30), startSearch(0);
	int QS = d->length();
	int limit = max(QS >> 1, QS - 150); stop = QS;
	if (QS < 20) {
		return false;
	}
	if (pair == 1) {
		start = d->matchSeq(PrimerR[primerID], PrimerErrs, tolerance, startSearch);
	}
	else {
		start = d->matchSeq(PrimerL[primerID], PrimerErrs, tolerance, startSearch);
	}

	if (start != -1) {
		return true;
	}

	return false;

}

//cuts primers, tags
bool Filters::cutPrimer(shared_ptr<DNA> d, int primerID, bool& RC, int pair, bool extensivePrimerCheck, bool recordVariants) {
	//only adapted to singular BC
    if (primerID < 0 || (size_t)primerID >= PrimerL.size() || PrimerL[primerID].empty()) { return true; }
	if (d->getFwdPrimDetect()) {
		return true;
	}
	int start(-1), stop(-1);
	int limit(50), startSearch(0), limit2(50);
	if (Bcheck4illuAdapts) {
		limit = 40;
	}
	else	if (!d->getBarcodeCut() && maxBCLength1_ > 0) {
		limit = maxBCLength1_ + 4;
	}
	else { limit = 22; }//in this case nothing is known about 5' end
	if (extensivePrimerCheck) {
		int QS = (int)d->length(); limit = min(QS - 1, max(((int)((float)d->length() * 0.75)), 250));
		limit2 = max(50, QS - 100); // length() is unsigned: short reads wrapped to <= 0
	}

	if (!BcutTag) {
		//Tag was not cut out of sequence_, take this into account
		startSearch = minBCLength1_ - 2;
		limit += (maxBCLength1_ - minBCLength1_) + 4;
	}
    if (ontMode_) { limit = barcodeSearchWindow_; startSearch = 0; }
	if (!RC) {
		start = d->matchSeq(PrimerL[primerID], PrimerErrs, limit, startSearch);
		stop = start + (int)PrimerL[primerID].length();
	}
	else {
		//if (1 && start == -1){
		int QS = d->length(); int limit = max(int(QS * 0.75), QS - 250); stop = QS;
		start = d->matchSeqRev(PrimerL_RC[primerID], PrimerErrs, limit, startSearch);
		//		start = d->matchSeq(PrimerL_RC[primerID], PrimerErrs, tolerance, startSearch);
		if (0 && start != -1) {
			int y = 0;//debug
		}
	}
	if (start < 0) {//failed to match primer
		//this should only be set if it led to failing to read
		//d->QualCtrl.PrimerFwdFail = true;
		//sPrimerFail(pair_);// max(0, (int)d->getReadMatePos()));
		if (alt_PrimerErrs != 0 && PrimerErrs < alt_PrimerErrs) {
			if (!RC) {
				start = d->matchSeq(PrimerL[primerID], alt_PrimerErrs, limit, startSearch);
				stop = start + (int)PrimerL[primerID].length();
			}
			else {
				int QS = d->length();  stop = QS;
				start = d->matchSeqRev(PrimerL_RC[primerID], alt_PrimerErrs, limit2, startSearch);
			}
		}
		if (start < 0) {
			int variantStart = -1;
			if (!RC) {
				variantStart = d->matchSeq(PrimerL[primerID], primerVariantMaxMismatches_, limit, startSearch);
			}
			else {
				variantStart = d->matchSeqRev(PrimerL_RC[primerID], primerVariantMaxMismatches_, limit2, startSearch);
			}
			// A variant beyond PrimerErrs is reported, but not as a detected primer.
			if (recordVariants) { recordPrimerVariant(d, PrimerL[primerID], variantStart, RC, PrimerVariantTracker::PrimerDirection::Forward, false); }
			//statAddition.PrimerFail++;
			return false;
		}
		else if (pair != 1) { //2nd read shouldnt be affected by fwd primer (but still checked in short read mode)
			d->setYellowQual(true);
		}
	}
	if (recordVariants) { recordPrimerVariant(d, PrimerL[primerID], start, RC, PrimerVariantTracker::PrimerDirection::Forward); }
	//remove everything before/after primer cut
	if (!BcutPrimer) {
		if (!RC) { d->cutSeq(0, start); }
		else { d->cutSeq(start + static_cast<int>(PrimerL[primerID].size()), -1); }
        d->setFwdPrimCut();
		return true;
	}
	else {
		//remove the primer, if confimed before
		if (!RC) { d->cutSeq(0, stop); }
		else { d->cutSeq(start, -1); }
	}
	d->setFwdPrimCut();
	return true;
}

void Filters::recordPrimerVariant(const shared_ptr<DNA>& d, const string& primer, int start, bool reverseComplement,
	PrimerVariantTracker::PrimerDirection direction, bool detected) {
	const string matchingPrimer = reverseComplement ? reverseTS2(primer) : primer;
	auto details = d->getPrimerMatchDetails(matchingPrimer, start);
	if (!details.fullLength || details.mismatches > primerVariantMaxMismatches_) {
		return;
	}
	if (reverseComplement) {
		reverseTS(details.observed);
	}
	collectStatistics[0]->primerVariants.record(d->getPositionFreeId(), start, direction,
		primer, details.observed, details.mismatches > 0, detected);
}
bool Filters::findPrimer(shared_ptr<DNA> d, int primerID, bool RC, int pair) {
	//only adapted to singular BC
    if (primerID < 0 || (size_t)primerID >= PrimerL.size() || PrimerL[primerID].empty()) { return false; }
	int start(-1);// , 
	//int stop(-1);
	int tolerance(22), startSearch(0);
	if (!d->getBarcodeCut() && maxBCLength1_ > 0) {
		tolerance = maxBCLength1_ + 4;
		startSearch = minBCLength1_ - 4;
	}
	else { tolerance = 16; }//in this case nothing is known about 5' end
	if (!RC) {
		start = d->matchSeq(PrimerL[primerID], PrimerErrs, tolerance, startSearch);
		//stop = start + (int)PrimerL[primerID].length();
	}
	else {
		int QS = d->length(); int limit = max(QS / 2, QS - 150); //stop = QS;
		start = d->matchSeqRev(PrimerL_RC[primerID], PrimerErrs, limit, startSearch);
	}
	if (start == -1) {//failed to match primer
		return false;
	}
	return true;
}
bool Filters::cutPrimerRev(shared_ptr<DNA> d, int primerID, bool& RC, bool extraCheck, bool recordVariants) {
	//const string& se = d->getSequence();
	if (d->getRevPrimDetect() || primerID < 0 || (size_t)primerID >= PrimerR.size() || PrimerR[primerID].empty()) {
		return true;
	}

	int start(-1), stop(d->length());
	int QS = d->length();
	const int legacyLimit = max(QS >> 1, QS - 250);
	int limit = legacyLimit;
	int limit2 = 50;
	if (true) {
		limit = min(QS - 1, max(((int)((float)d->length() * 0.75)), 250));
		// length() is unsigned: reads <= 100 bp wrapped to a window <= 0 and never matched.
		limit2 = max(50, QS - 100);
	}
	limit = min(limit, legacyLimit);
	if (primerID >= 0 && (size_t)primerID < PrimerR_RC.size()) {
		const int revPrimerLen = static_cast<int>(PrimerR_RC[primerID].length());
		if (revPrimerLen > 0) {
			const int maxTailAfterPrimer = 30;
			const int maxSearchSpace = max(0, QS - revPrimerLen - 1 - maxTailAfterPrimer);
			limit = min(limit, maxSearchSpace);
		}
	}

    if (ontMode_ && primerID >= 0 && (size_t)primerID < PrimerR_RC.size()) {
        limit = max(-1, QS - static_cast<int>(PrimerR_RC[primerID].size()) - barcodeSearchWindow_);
        limit2 = barcodeSearchWindow_;
    }
	//int limit = QS>>1;

	if (RC) {
		start = d->matchSeqRev(PrimerR_RC[primerID], PrimerErrs, limit, 0, extraCheck);
	}
	else {
		start = d->matchSeq(PrimerR[primerID], PrimerErrs, limit2, 0, extraCheck);
		stop = start + (int)PrimerR[primerID].length();
		if (start >= 0) {
			RC = false;
		}
	}

	if (start < 0) {//failed to match primer
		int variantStart = -1;
		if (RC) {
			variantStart = d->matchSeqRev(PrimerR_RC[primerID], primerVariantMaxMismatches_, limit, 0, extraCheck);
		}
		else {
			variantStart = d->matchSeq(PrimerR[primerID], primerVariantMaxMismatches_, limit2, 0, extraCheck);
		}
		if (recordVariants) { recordPrimerVariant(d, PrimerR[primerID], variantStart, RC, PrimerVariantTracker::PrimerDirection::Reverse, false); }
		//d->QualCtrl.PrimerRevFail = true;
		return false;
	}

	if (recordVariants) { recordPrimerVariant(d, PrimerR[primerID], start, RC, PrimerVariantTracker::PrimerDirection::Reverse); }

	if (!BcutPrimer) { //found it, but no cut
		if (!RC) { d->cutSeq(0, start); }
		else { d->cutSeq(start + static_cast<int>(PrimerR[primerID].size()), -1); }
        d->setRevPrimCut();
		return true;
	}
	else {
		//remove the primer, if confimed before
		if (!RC) {
			d->cutSeq(0, stop);//start  everything in front has to be removed
		}
		else {
			d->cutSeq(start, -1); // everything in the end has to be removed
		}
	}
	//string neSe = se.substr(0,start) + se.substr(stop);
	d->setRevPrimCut();

	return true;
}
bool Filters::readMap() {//core routine to read map info
	if (cmdArgs->find("-map") == cmdArgs->end()) {
		this->noMapMode();
		return true;
	}
	string MapF = (*cmdArgs)["-map"];
	if (cmdArgs->find("-optimalRead2Cluster") != cmdArgs->end()) {
		bDoSeedExtension = true;
	}



	string path = ""; bool pathMode = false;
	if (cmdArgs->find("-i_path") != cmdArgs->end() && (*cmdArgs)["-i_path"].length() >= 1) {
		path = (*cmdArgs)["-i_path"] + string("/");
		pathMode = true;//check later if mapping file contains fasta/fastq
	}

	auto stripUtf8Bom = [](std::string& s) {
		if (s.size() >= 3 &&
			static_cast<unsigned char>(s[0]) == 0xEF &&
			static_cast<unsigned char>(s[1]) == 0xBB &&
			static_cast<unsigned char>(s[2]) == 0xBF) {
			s.erase(0, 3);
		}
	};

	minBCLength1_ = 100000; minBCLength2_ = 1000000; maxBCLength1_ = 0; maxBCLength2_ = 0; minPrimerLength_ = 100000;
	string line;
	ifstream in(MapF.c_str());
	if (!in) {
		cerr << "Could not find " << MapF << " mapping file. Exiting.\n"; exit(2);
	}
	int ini_ColPerRow(0), cnt(0), physicalLine(0);
	bool headerSeen = false;
	auto firstContent = [](const string& value) {
		return value.find_first_not_of(" \t");
	};
	auto countTsvColumns = [](const string& value) {
		return value.empty() ? 0 : 1 + static_cast<int>(std::count(value.begin(), value.end(), '\t'));
	};
	vector<string> terms(17); terms[0] = "SampleID";
	terms[1] = "BarcodeSequence"; terms[2] = "LinkerPrimerSequence";
	terms[3] = "ReversePrimer"; terms[4] = "fastqFile";
	terms[5] = "fnaFile"; terms[6] = "qualFile";
	terms[7] = "SampleIDinHead"; terms[8] = "MIDfqFile";
	terms[9] = "CombineSamples"; terms[10] = "ForwardPrimer";
	terms[11] = "Barcode2ndPair";
	terms[12] = "HetSpacerFwd"; terms[13] = "HetSpacerRev";
	terms[14] = "derepMin"; terms[15] = "SequencingRun";
	terms[16] = "alignmentFile";
	auto looksLikeMapHeader = [&terms](const string& candidate) {
		stringstream headerStream(candidate);
		string field;
		int knownFields = 0;
		bool hasSampleId = false;
		while (getline(headerStream, field, '\t')) {
			trim(field);
			for (const string& term : terms) {
				if (field == term) {
					++knownFields;
					hasSampleId = hasSampleId || term == "SampleID";
					break;
				}
			}
		}
		return hasSampleId || knownFields >= 2;
	};

	//check MAP format
	while (!safeGetline(in, line).eof()) {
		++physicalLine;
		stripUtf8Bom(line);
		const size_t content = firstContent(line);
		if (content == string::npos) { continue; }
		const bool comment = line[content] == '#';
		if (!headerSeen) {
			const string header = comment ? line.substr(content + 1) : line.substr(content);
			if (comment && !looksLikeMapHeader(header)) { continue; }
			headerSeen = true;
			ini_ColPerRow = countTsvColumns(header);
			continue;
		}
		if (comment) { continue; }

		const int ColsPerRow = countTsvColumns(line);
		if (ColsPerRow != ini_ColPerRow) {
			cerr << "Number of columns on line " << physicalLine << " is " << ColsPerRow
				<< ". Expected " << ini_ColPerRow << " columns.\n";
			return false;
		}
		cnt++;
	}
	if (ini_ColPerRow == 0) {
		cerr << "Mapping File exists, but appears to be badly formated (0 columns detected). Exiting\n"; exit(2);
	}
	if (cnt == 0) {
		cerr << "Mapping File exists, but appears to be badly formated (0 lines detected). Exiting\n"; exit(2);
	}


	PrimerIdx.resize(cnt, -1); PrimerIdxRev.resize(cnt, -1);
	Barcode.resize(cnt, "");
	Barcode2.resize(cnt, "");
	SampleID.resize(cnt, "");
	SampleID_Combi.resize(cnt, "");
	barcodeLengths1_.resize(cnt, 0);
	barcodeLengths2_.resize(cnt, 0);
	SequencingRun.resize(cnt, "");

	collectStatistics[0]->BarcodeDetected.resize(cnt, 0);
	collectStatistics[1]->BarcodeDetected.resize(cnt, 0);
	collectStatistics[0]->BarcodeDetectedFail.resize(cnt, 0);
	collectStatistics[1]->BarcodeDetectedFail.resize(cnt, 0);
	HeadSmplID.resize(cnt, "");
	statAddition[0]->BarcodeDetected.resize(cnt, 0);
	statAddition[0]->BarcodeDetectedFail.resize(cnt, 0);
	statAddition[1]->BarcodeDetected.resize(cnt, 0);
	statAddition[1]->BarcodeDetectedFail.resize(cnt, 0);
	hetPrimer[0].resize(cnt, ""); hetPrimer[1].resize(cnt, "");
	in.clear();
	in.seekg(0, ios::beg);

	// Keep alignment paths separate until each sample row has been validated.
	vector<string> alignmentFiles(cnt, "");
	//extract MAP content
	cnt = 0;
	headerSeen = false;
	bool hasQualityColumn = false;
	bool hetOneSide = false;

	vector<int> termIdx(terms.size(), -1);

	while (!safeGetline(in, line).eof()) {
		stripUtf8Bom(line);
		const size_t content = firstContent(line);
		if (content == string::npos) { continue; }
		const bool comment = line[content] == '#';
		if (!headerSeen) {
			const string header = comment ? line.substr(content + 1) : line.substr(content);
			if (comment && !looksLikeMapHeader(header)) { continue; }
			headerSeen = true;
			line = header;
		}
		else if (comment) {
			continue;
		}

		string segments;
		stringstream ss;
		ss << line;
		// getline alone skips a trailing empty cell, which would shift file/sample indices.
		for (int tbcnt = 0; tbcnt < ini_ColPerRow; ++tbcnt) {
			segments.clear();
			getline(ss, segments, '\t');
			trim(segments);
			if (cnt == 0 && headerSeen) { //search for header
				//Primer, BarcodeSequence, LinkerPrimerSequence
				//PrLCol(-1), PrRCol(-1), BCCol(-1), SIDCol(-1);
				for (unsigned int i = 0; i < terms.size(); i++) {
					if (segments == terms[i]) {
						if (i == 6) { hasQualityColumn = true; }
						if (i == 12) { if (hetOneSide) { doHetPrimerExplicit = true; } else { hetOneSide = true; } }
						if (i == 13) { if (hetOneSide) { doHetPrimerExplicit = true; } else { hetOneSide = true; } }
						if (termIdx[i] != -1) {
							cerr << "Header contains ambiguous entries: " << segments << "\n";
							exit(9);
						}
						termIdx[i] = tbcnt;
					}
				}
			}
			else { //read data into entries
				for (uint k = 0; k < terms.size(); k++) {
					if (termIdx[k] == tbcnt) {
						if (k == 16) { alignmentFiles[cnt - 1] = segments; }
						else { extractMap(k, cnt - 1, tbcnt, segments, hasQualityColumn); }
					}
				}
			}
		}
		cnt++;
	}

    if (ontMode_ && (termIdx[11] >= 0 || termIdx[8] >= 0 || termIdx[7] >= 0 || termIdx[16] >= 0)) {
        throw std::runtime_error("ONT mapping supports BarcodeSequence or per-file assignment; Barcode2ndPair, MIDfqFile, SampleIDinHead and alignmentFile are incompatible");
    }
	if (termIdx[16] != -1) {
		FastqF.resize(SampleID.size(), "");
		for (size_t row = 0; row < SampleID.size(); ++row) {
			const string context = "Mapping sample '" + SampleID[row] + "': ";
			const auto hasEntry = [row](const vector<string>& entries) {
				return row < entries.size() && !entries[row].empty();
			};
			if (hasEntry(FastaF))
				throw std::runtime_error(context + "fnaFile inputs must use a separate mapping run from alignmentFile inputs");
			if (FastqF[row].empty() == alignmentFiles[row].empty())
				throw std::runtime_error(context + "provide exactly one of fastqFile or alignmentFile; leave the other cell empty");
			if (hasEntry(QualF))
				throw std::runtime_error(context + "qualFile is only supported with fnaFile inputs");
			if (alignmentFiles[row].empty()) { continue; }
			if (hasEntry(MIDfqF))
				throw std::runtime_error(context + "alignmentFile cannot be combined with MIDfqFile");
			if (alignmentFiles[row].find(',') != string::npos)
				throw std::runtime_error(context + "alignmentFile accepts one SAM/BAM/CRAM file; both mates belong in that file");
			const string format = detectSeqFmt(path + alignmentFiles[row]);
			if (format != "-i_sam" && format != "-i_bam" && format != "-i_cram")
				throw std::runtime_error(context + "alignmentFile requires SAM/BAM/CRAM input: " + alignmentFiles[row]);
			// Reuse the existing grouping, per-sample assignment and input detection.
			FastqF[row] = alignmentFiles[row];
		}
		FastaF.clear();
		QualF.clear();
	}
	//check some prerequisites 
	if (HeadSmplID.size() == 0 && Barcode.size() == 0) {
		cerr << "Could not find in mapping file either (1) valid Barcodes or (2) valid SampleID's in Sequence header. Exiting\n";
		exit(2);
	}
	if (pathMode) {
		if (termIdx[5] == -1 && termIdx[4] == -1 && termIdx[16] == -1) {
			cerr << "The defined input through a directory (-i_path) requires \"fnaFile\", \"fastqFile\" or \"alignmentFile\" columns in the mapping file. \nAborting..\n";
			exit(55);
		}
	}

	decideHeadBC();
    if (ontMode_ && !bOneFileSample) {
        for (const auto& barcode : Barcode) {
            if (barcode.empty() || barcode.find_first_not_of("ACGT") != string::npos ||
                barcode.size() <= static_cast<size_t>(barcodeErrors_)) {
                throw std::runtime_error("ONT BarcodeSequence must contain A/C/G/T and be longer than maxBarcodeErrs");
            }
        }
    }

	//check for duplicate barcodes, but only if no list provided
	if (termIdx[4] != -1 && termIdx[5] != -1 && termIdx[6] != -1) {
		checkDoubleBarcode();
	}
	if (termIdx[9] != -1) { bDoCombiSamples = true; }
	checDoubleSampleID();

	//eleminate required checks for primers, if there is simply no primer given
    const bool hasForwardPrimer = std::any_of(PrimerL.begin(), PrimerL.end(), [](const string& p) { return !p.empty(); });
    const bool hasReversePrimer = std::any_of(PrimerR.begin(), PrimerR.end(), [](const string& p) { return !p.empty(); });
    if (!hasForwardPrimer && !hasReversePrimer) { BcutPrimer = false; }
	if (!hasForwardPrimer) {
		bRequireFwdPrim = false;
		alt_bRequireFwdPrim = false;
	}
	if (!hasReversePrimer) {
		alt_bRequireRevPrim = false;
		bRequireRevPrim = false;
	}
	if (pathMode) {
		this->sanityCheckFilesSRs();
	}
	else {
		this->removeSRs();
	}

	this->BarcodePreStats();

	return true;
}
void Filters::decideHeadBC() {
	bDoMultiplexing = true;
	if (HeadSmplID[0].length() > 0 && Barcode[0].length() == 0) {
		bDoBarcode = true; bDoHeadSmplID = true; minPrimerLength_ = 0; return;
	}
	else if (HeadSmplID[0].length() == 0 && Barcode[0].length() > 0 && Barcode2[0].length() > 0) {
		bDoBarcode = true; bDoHeadSmplID = false; bDoBarcode2 = true;  return;
	}
	else if (HeadSmplID[0].length() == 0 && Barcode[0].length() > 0) {
		bDoBarcode = true; bDoHeadSmplID = false; bDoBarcode2 = false;  return;
	}
	else if (HeadSmplID[0].length() == 0 && Barcode[0].length() == 0) {
		//simply check if each filename is different
		if (FastqF.size() > 0) {
			for (uint i = 0; i < FastqF.size(); i++) {
				for (uint j = i + 1; j < FastqF.size(); j++) {
					if (FastqF[i] == FastqF[j]) {
						cerr << "File names " << i << " and " << j << " are equal - no identification by filename possible.\n   Aborting..\n"; exit(55);
					}
				}
			}
			bOneFileSample = true; bDoBarcode = true; bDoHeadSmplID = false;
			return;
		}
		if (FastaF.size() > 0) {
			for (uint i = 0; i < FastaF.size(); i++) {
				for (uint j = i + 1; j < FastaF.size(); j++) {
					if (FastaF[i] == FastaF[j]) {
						cerr << "File names " << i << " and " << j << " are equal - no identification by filename possible.\n   Aborting..\n"; exit(55);
					}
				}
			}

			bOneFileSample = true; bDoBarcode = true; bDoHeadSmplID = false;
			return;
		}
	}

	bDoMultiplexing = false;
	cerr << "No Barcode and no id_ in header defined.. aborting\n";
	exit(53);

}


void Filters::checkDoubleBarcode() {
	if (!bDoBarcode || bDoHeadSmplID || Barcode.size() == 0) { return; }
	vector<vector<int>> doubles(0);	vector<int> empty(2, 0);
	if (bDoBarcode2) {
		if (Barcode.size() != Barcode2.size()) {
			cerr << "Unequal Barcode vector sizes in dual barcoding controls. Exiting.."; exit(45);
		}
		for (unsigned int i = 0; i < Barcode.size(); i++) {
			for (unsigned int j = i + 1; j < Barcode.size(); j++) {
				if (strcmp(Barcode[i].c_str(), Barcode[j].c_str()) == 0 && strcmp(Barcode2[i].c_str(), Barcode2[j].c_str()) == 0) {
					empty[0] = i; empty[1] = j; doubles.push_back(empty);
				}
			}
		}
		if (doubles.size() > 0) {
			for (uint x = 0; x < doubles.size(); x++) {
				int i = doubles[x][0]; int j = doubles[x][1];
				cerr << "Duplicate dual Barcode detected: Barcode1 " << i + 1 << " (" << Barcode[i] << ") and " << j + 1 << " (" << Barcode[j] << ")  as well as Barcode1 " << i + 1 << " (" << Barcode2[i] << ") and " << j + 1 << " (" << Barcode2[j] << ") are equal.\n";
			}
			exit(8);
		}
	}
	else {
		for (unsigned int i = 0; i < Barcode.size(); i++) {
			for (unsigned int j = i + 1; j < Barcode.size(); j++) {
				if (strcmp(Barcode[i].c_str(), Barcode[j].c_str()) == 0) {
					empty[0] = i; empty[1] = j; doubles.push_back(empty);
				}
			}
		}
		if (doubles.size() > 0) {
			for (uint x = 0; x < doubles.size(); x++) {
				int i = doubles[x][0]; int j = doubles[x][1];
				cerr << "Duplicate Barcode detected: Barcode " << i + 1 << " (" << Barcode[i] << ") and " << j + 1 << " (" << Barcode[j] << ") are equal.\n";
			}
			exit(8);
		}

	}
}
void Filters::checkDoubleSampleIDHead() {
	if (!bDoHeadSmplID) { return; }
	vector<vector<int>> doubles(0);	vector<int> empty(2, 0);
	for (unsigned int i = 0; i < HeadSmplID.size(); i++) {
		for (unsigned int j = i + 1; j < HeadSmplID.size(); j++) {
			if (strcmp(HeadSmplID[i].c_str(), HeadSmplID[j].c_str()) == 0) {
				empty[0] = i; empty[1] = j; doubles.push_back(empty);
			}
		}
	}
	if (doubles.size() > 0) {
		for (uint x = 0; x < doubles.size(); x++) {
			int i = doubles[x][0]; int j = doubles[x][1];
			cerr << "Duplicate Header2split detected: pattern " << i + 1 << " and " << j + 1 << " are equal.\n";
		}
		exit(8);
	}

}

void Filters::checDoubleSampleID() {
	vector<vector<int>> doubles(0);	vector<int> empty(2, 0);
	for (unsigned int i = 0; i < SampleID.size(); i++) {
		for (unsigned int j = i + 1; j < SampleID.size(); j++) {
			if (strcmp(SampleID[i].c_str(), SampleID[j].c_str()) == 0) {
				empty[0] = i; empty[1] = j; doubles.push_back(empty);
			}
		}
	}
	if (doubles.size() > 0) {
		for (uint x = 0; x < doubles.size(); x++) {
			int i = doubles[x][0]; int j = doubles[x][1];
			cerr << "Duplicate SampleID detected: SampleID " << i + 1 << " and " << j + 1 << " are equal.\n";
		}
		exit(8);
	}
	if (!bDoCombiSamples) {
		return;
	}
	bDoCombiSamples = false;
	if (SampleID_Combi.size() <= 1) {
		return;
	}

	string prevCSID = SampleID_Combi[0];
	// Start at 0 so a blank group for the first sample is filled as well.
	for (unsigned int i = 0; i < SampleID_Combi.size(); i++) {
		if (SampleID_Combi[i] != prevCSID) {
			bDoCombiSamples = true;
		}
		if (SampleID_Combi[i] == "") {
			SampleID_Combi[i] = SampleID[i];
		}
	}
}

void Filters::removeSRs(void) {
	SequencingRun2id.clear();
	SequencingRun2id[""] = vector(0, 0);
	auto XX = SequencingRun2id.find("");
	for (int k = 0; k < (int)SequencingRun.size(); k++) {
		SequencingRun[k] = "";
		XX->second.push_back(k);

	}
}
void Filters::sanityCheckFilesSRs(void) {
	//just checks that SampleRun and input files+BCs do not collide
	//so same SampleRunshould be in the same file(s)
	unordered_map<string, int> files;
	int curBlk = -1;
	for (auto YY : SequencingRun2id) {
		vector<int> ids = YY.second;
		curBlk++;
		for (auto J : ids) {
			string FQ("");
			if (FastqF.size() == 0) {
				FQ = FastaF[J];
			}
			else {
				FQ = FastqF[J];
			}
			auto XX = files.find(FQ);
			if (XX == files.end()) {
				files[FQ] = curBlk;
			}
			else if (XX->second != curBlk) {
				cerr << "Sample " << SampleID[J] << "(" << FQ << ") has SequencingRun " << SequencingRun[J] << " already found for other files. This is not allowed.\n";
				exit(323);
			}
		}
	}
}

void Filters::BarcodePreStats() {
    barcodes1_.clear(); barcodes2_.clear();
    revBarcode.clear(); revBarcode2.clear(); revBarcodes1_.clear(); revBarcodes2_.clear();
	minBCLength1_ = 100000; maxBCLength1_ = 0;
	for (unsigned int i = 0; i < Barcode.size(); i++) {
		if (Barcode[i].length() < minBCLength1_) minBCLength1_ = (unsigned int)Barcode[i].length();
		if (Barcode[i].length() > maxBCLength1_) maxBCLength1_ = (unsigned int)Barcode[i].length();
		//initialize Barcodes
		barcodes1_[Barcode[i]] = i;
		barcodeLengths1_[i] = (int)Barcode[i].length();
	}
	if (minBCLength1_ == maxBCLength1_) {
		bBarcodeSameSize = true;
	}
	// One empty BarcodeSequence set the minimum length to 0, which made scanBC
	// return at once: every read of the file group failed "barcode not identified".
	if (bDoBarcode && !bDoHeadSmplID && !bOneFileSample && minBCLength1_ == 0 && maxBCLength1_ > 0) {
		for (size_t i = 0; i < Barcode.size(); ++i) {
			if (Barcode[i].empty()) {
				throw std::invalid_argument("Mapping file: BarcodeSequence is empty for sample " +
					(i < SampleID.size() ? SampleID[i] : std::to_string(i)) + " while other samples have barcodes");
			}
		}
	}
	minBCLength2_ = 100000; maxBCLength2_ = 0;
	for (unsigned int i = 0; i < Barcode2.size(); i++) {
		//create index
		barcodes2_[Barcode2[i]] = i;
		if (Barcode2[i].length() < minBCLength2_) minBCLength2_ = (unsigned int)Barcode2[i].length();
		if (Barcode2[i].length() > maxBCLength2_) maxBCLength2_ = (unsigned int)Barcode2[i].length();
		barcodeLengths2_[i] = (int)Barcode2[i].length();
	}
	//fix empty last column specifically for derepMinNum
	if (derepMinNum.size() > 0) {
		derepMinNum.resize(Barcode.size(), -1);
	}

}
void Filters::resetStats() {
	for (size_t i = 0; i < 2; i++) {
		collectStatistics[i]->reset();
        if (statAddition[i]) {
			statAddition[i]->reset();
		}
	}

}

void Filters::failedStats2(const shared_ptr<DNA>& d, int pair) {
	int pa = max(pair, 0);
  if (pa >= (int)collectStatistics.size()) {
		return;
	}
	if (bDoMultiplexing) {
		int idx = d->getBCnumber() - BCoffset;
		if (bOneFileSample) {
            if (!collectStatistics[pa]->BarcodeDetectedFail.empty()) {
				collectStatistics[pa]->BarcodeDetectedFail[0]++;
			}
		}
		else if (idx >= 0) {


#ifdef DEBUG
			if (pa < 0 || pa>1) { cerr << "Pair in failedStats2 set to:" << pa << endl; }
			if (idx >= (int)collectStatistics[pa]->BarcodeDetectedFail.size()) {
				cerr << "idx in failedStats2 too big:" << idx << endl;
			}
#endif // DEBUG
			collectStatistics[pa]->BarcodeDetectedFail[idx]++;
		}
	}

}

void Filters::debugVerifyStats(const char* context) const {
#ifdef _DEBUG
	cerr << "[Filters::debugVerifyStats] " << context << ": Verifying statistics consistency...\n";
	for (size_t i = 0; i < 2; i++) {
		if (!collectStatistics[i]) {
			cerr << "[Filters::debugVerifyStats] " << context << " pair " << i << ": collectStatistics is null\n";
			continue;
		}
     const collectstats& cs = *collectStatistics[i];
		const std::vector<std::string> warnings = get_stats_invariant_warnings(cs, "pair " + itos((int)i));
		for (const auto& w : warnings) {
			cerr << "[Filters::debugVerifyStats] " << context << " " << w << "\n";
		}

		if (bAdditionalOutput) {
			if (i >= statAddition.size() || !statAddition[i]) {
				cerr << "[Filters::debugVerifyStats] " << context << " pair " << i << ": statAddition is null\n";
				continue;
			}
          const collectstats& sa = *statAddition[i];
			const std::vector<std::string> addWarnings = get_stats_invariant_warnings(sa, "add pair " + itos((int)i));
			for (const auto& w : addWarnings) {
				cerr << "[Filters::debugVerifyStats] " << context << " " << w << "\n";
			}
		}
	}
#else
	(void)context;
#endif
}

void Filters::addMergeStats(OutputStreamer* out) {
	mergeStats->BPwritten = out->getBPwrittenInSR();
	mergeStats->BPmergeWritte = out->getBPwrittenInSRmerg();
	mergeStats->total_read_preMerge_ = out->total_read_preMerge_.load();
	mergeStats->merged_counter_ = out->merged_counter_.load();



}
void Filters::prepStats() {
    debugVerifyStats("prepStats:before");
	for (size_t i = 0; i < 2; i++) {
     float remSeqs = float(collectStatistics[i]->total - collectStatistics[i]->totalRejected);
		collectStatistics[i]->PostFilt.calcSummaryStats(remSeqs, min_l, min_q);
		if (bAdditionalOutput) {
           remSeqs = float(statAddition[i]->total - statAddition[i]->totalRejected);
			statAddition[i]->PostFilt.calcSummaryStats(remSeqs, min_l, min_q);//yellow

		}
		collectStatistics[i]->PreFilt.calcSummaryStats(1, min_l, min_q);
	}
	debugVerifyStats("prepStats:after");

}


void Filters::addPrimerL(string segments, int cnt) {
	int used = -1;
	for (unsigned int i = 0; i < PrimerL.size(); i++) {
		if (segments == PrimerL[i]) { used = i; }
	}
	if (used == -1) {
		PrimerL.push_back(segments);
		PrimerL_RC.push_back(reverseTS2(segments));
		PrimerIdx[cnt] = (int)PrimerL.size() - 1;
		if (segments.length() < minPrimerLength_) minPrimerLength_ = (unsigned int)segments.length();
	}
	else {
		PrimerIdx[cnt] = used;
	}
}
void Filters::addPrimerR(string segments, int cnt) {
	bPrimerR = true;
	int used = -1;
	for (unsigned int i = 0; i < PrimerR.size(); i++) {
		if (segments == PrimerR[i]) { used = i; }
	}
	if (used == -1) {
		PrimerR.push_back(segments);
		PrimerR_RC.push_back(reverseTS2(segments));
		PrimerIdxRev[cnt] = (int)PrimerR.size() - 1;
	}
	else {
		PrimerIdxRev[cnt] = used;
	}
}


void Filters::extractMap(int k, int cnt, int tbcnt, string& segments,
	bool hasQualityColumn) {
	//terms[4] = "fastqFile";terms[5] = "fnaFile"; terms[6] = "qualFile";
	switch (k)
	{
	case 4: // fastq file
		trim(segments);
		FastqF.push_back(segments);
		break;
	case 5: // fna file
		trim(segments);
		FastaF.push_back(segments);
		if (!hasQualityColumn) {//code to create artificial quality file name
			string newQ;
			if (!segments.empty()) {
				newQ = segments.substr(0, segments.find_last_of(".")) + ".qual_";
			}
			QualF.push_back(newQ);
		}
		break;
	case 6: // qual_ file
		trim(segments);
		QualF.push_back(segments);
		break;
	case 2: //left primer 		
	case 10:
		trim(segments);
		transform(segments.begin(), segments.end(), segments.begin(), ::toupper);
		this->addPrimerL(segments, cnt);
		break;
	case 3: // right primer
		trim(segments);
		transform(segments.begin(), segments.end(), segments.begin(), ::toupper);
		this->addPrimerR(segments, cnt);
		break;

	case 0: //id_
		trim(segments);
		SampleID[cnt] = segments;
		break;

	case 1: //Barcode
		trim(segments);
		transform(segments.begin(), segments.end(), segments.begin(), ::toupper);
		Barcode[cnt] = segments;
		break;
	case 11: //Barcode rev
		trim(segments);
		transform(segments.begin(), segments.end(), segments.begin(), ::toupper);
		Barcode2[cnt] = segments;
		break;
	case 7: //sample id_ in head
		trim(segments);
		HeadSmplID[cnt] = segments;
		break;
	case 8://mid xtra fq
		trim(segments);
		MIDfqF.push_back(segments);
		break;
	case 9://combine samples
		trim(segments);
		SampleID_Combi[cnt] = segments;
		break;
	case 14://demultiplex num
		if (segments.length() == 0) {
			derepMinNum.push_back(-1);
		}
		else if (!is_digits(segments)) {
			cerr << "Wrong map entry \"" << segments << "\". For header derepMin only number can be used.\n"; exit(313);
		}
		else {
			int nint = atoi(segments.c_str());
			derepMinNum.push_back(nint);
		}
		break;
	case 12://het primer fw
		if (!doHetPrimerExplicit) { break; }
		hetPrimer[0][cnt] = segments;
		break;
	case 13://het primer rv
		if (!doHetPrimerExplicit) { break; }
		hetPrimer[1][cnt] = segments;
		break;
	case 15: //SequencingRun
		trim(segments);
		SequencingRun[cnt] = segments;
		auto XX = SequencingRun2id.find(segments);
		if (XX != SequencingRun2id.end()) {
			XX->second.push_back(cnt);
		}
		else {
			SequencingRun2id[segments] = vector<int>(1, cnt);
		}
		break;
	}

	if (k == 6 || k == 5) {//a qual_ pushback was "" (was empty); takeOver
		if (!FastaF.empty() && QualF.size() == FastaF.size() && QualF.back().empty() && !FastaF.back().empty()) {
			string newQ = FastaF.back();
			size_t pos = newQ.find_last_of(".");
			newQ = newQ.substr(0, pos);
			newQ += string(".qual_");
			QualF.back() = newQ;
		}
	}

}

void Filters::printLenVsQual(ostream& give) {
	collectStatistics[0]->PreFilt.printLvsQ(give);
}

void Filters::printHisto(ostream& give, int which, int set) {
	bool p2stat = pairedSeq > 1;

	if (set == 0) {
		vector<uint64_t> colStats(collectStatistics[0]->PostFilt.get_rstat_Vmed(which));
		vector<size_t> ra(collectStatistics[0]->PostFilt.getVrange(which));

		if (which == 1) {
			give << "qual_\tFilterObs" << endl;
		}
		else {
			give << "Length\tFilterObs" << endl;
		}
		for (size_t i = ra[0]; i < std::min(ra[1], colStats.size()); i++) {
			give << i << "\t" << colStats[i] << endl;
		}
	}
	else if (set == 1) {
		vector<size_t> ra(2, 0), tra;
		vector<uint64_t> stat;
		vector<bool> skips(6, false);
		vector<vector<uint64_t>> matHist;
		if (which == 1) {
			give << "#qual_\t";
		}
		else { give << "#Length\t"; }
		if (p2stat && b_doFilter) { give << "FilteredP1\tFilteredP2\t"; }
		else if (b_doFilter) { give << "Filtered\t"; skips[1] = true; }
		else { skips[1] = true; skips[0] = true; }

		if (bAdditionalOutput && b_doFilter) {
			if (p2stat) { give << "AddFilterP1\tAddFilterP2\t"; }
			else { give << "AddFilter\t"; skips[3] = true; }
		}
		else {
			skips[2] = true; skips[3] = true;
		}
		if (p2stat) { give << "RawReadsP1\tRawReadsP2"; }
		else { give << "RawReads"; skips[5] = true; }
		give << endl;
		ra = collectStatistics[0]->PostFilt.getVrange(which);
		if (p2stat) { tra = collectStatistics[1]->PostFilt.getVrange(which); ra[0] = min(tra[0], ra[0]); ra[1] = max(tra[1], ra[1]); }
		if (!skips[2]) {
			tra = statAddition[0]->PostFilt.getVrange(which); ra[0] = min(tra[0], ra[0]); ra[1] = max(tra[1], ra[1]);
           if (p2stat) { tra = statAddition[1]->PostFilt.getVrange(which); ra[0] = min(tra[0], ra[0]); ra[1] = max(tra[1], ra[1]); }
		}
		tra = collectStatistics[0]->PreFilt.getVrange(which); ra[0] = min(tra[0], ra[0]); ra[1] = max(tra[1], ra[1]);
		if (p2stat) { tra = collectStatistics[1]->PreFilt.getVrange(which); ra[0] = min(tra[0], ra[0]); ra[1] = max(tra[1], ra[1]); }
		vector<uint64_t> empt(ra[1], 0);
		matHist = vector<vector<uint64_t>>(6, empt);
		for (size_t kk = 0; kk < 6; kk++) {
			if (skips[kk]) { continue; }
			switch (kk) {
			case 0:	stat = collectStatistics[0]->PostFilt.get_rstat_Vmed(which); break;
			case 1:	stat = collectStatistics[1]->PostFilt.get_rstat_Vmed(which); break;
			case 2:	stat = statAddition[0]->PostFilt.get_rstat_Vmed(which); break;
			case 3:	stat = statAddition[1]->PostFilt.get_rstat_Vmed(which); break;
			case 4:	stat = collectStatistics[0]->PreFilt.get_rstat_Vmed(which); break;
			case 5:	stat = collectStatistics[1]->PreFilt.get_rstat_Vmed(which); break;
			}
			for (size_t i = 0; i < stat.size(); i++) {
				if (i >= ra[1]) { break; }
				matHist[kk][i] = stat[i];
			}
		}
		for (size_t i = ra[0]; i < ra[1]; i++) {
			give << i;
			for (size_t kk = 0; kk < matHist.size(); kk++) {
				if (skips[kk]) { continue; }
				give << "\t" << matHist[kk][i];
			}
			give << endl;
		}

	}
}
void Filters::FileEssentials(filesStr& files, OptContainer* cmdArgs) {//unordered_map<string, int>& UFF) {
    files.cramRef = cmdArgs->get("-cramRef");
    files.htsBarcode = cmdArgs->get("-htsBarcode") == "BC";
    if (files.htsBarcode && (bDoHeadSmplID || !bDoBarcode || bOneFileSample))
        throw std::runtime_error("-htsBarcode BC requires a BarcodeSequence mapping (not header or per-file assignment)");

	files.FastaF = this->getFastaFiles();
	files.QualF = this->getQualFiles();
	files.FastqF = this->getFastqFiles();
	files.MIDfq = this->getMIDfqFiles();
    if (ontMode_) {
        if (!files.FastaF.empty() || std::any_of(files.MIDfq.begin(), files.MIDfq.end(), [](const string& file) { return !file.empty(); })) {
            throw std::runtime_error("-ontMode 1 supports single-end FASTQ/FASTQ.gz only (no FASTA or MID)");
        }
        const string path = cmdArgs->get("-i_path").empty() ? "" : cmdArgs->get("-i_path") + "/";
        for (const auto& file : files.FastqF) {
            if (file.find(',') != string::npos || detectSeqFmt(path + file) != "-i_fastq") {
                throw std::runtime_error("-ontMode 1 requires one single-end FASTQ/FASTQ.gz per input set: " + file);
            }
        }
    }



	//set up some log structures
	files.deLog = "";//dereplication main log
	files.logF = (*cmdArgs)["-log"];
	files.logFA = (*cmdArgs)["-log"].substr(0, (*cmdArgs)["-log"].length() - 3) + "add.log";


	// Set folder path
	if (cmdArgs->find("-i_path") != cmdArgs->end() && (*cmdArgs)["-i_path"].length() >= 1) {
		files.path = (*cmdArgs)["-i_path"] + string("/");
	}

	// Set up b_derep_as_fasta_ or fastq way and save file vector in tar in case it is zipped
	if (files.FastaF.size() > 0) { // If b_derep_as_fasta_ vector contains elements
		files.fastXtar = files.FastaF;
		files.isFastq = false; // Set boolean Fastq to false
	}
	else { // If no files.FastaF present assume there are Fastq files
		files.fastXtar = files.FastqF;
		if (files.FastqF.size() == 0) { // no Fasta and no Fastq files -> abort
			cerr << "No FASTQ, FASTA or SAM/BAM/CRAM file given.\n  Aborting..\n";
			exit(12);
		}
	}



	// We dont know if it is a tar yet, but we call it tar
	//this routine is important for managing the blocks of files to be read together
	for (unsigned int i = 0; i < files.fastXtar.size(); i++) {
		bool suc = false;
		auto XX = files.uniqueFastxFiles.find(files.fastXtar[i]);
		if (XX == files.uniqueFastxFiles.end()) {//no entry for this fastq yet
			files.uniqueFastxFiles[files.fastXtar[i]] = (int)files.uniqueFastxFiles.size();
			files.idx.push_back(vector<int>(1, i));
		}
		else {//exists already..
			files.idx[XX->second].push_back(i);
		}

	}


	//files.uniqFxFls = mapToVector(files.uniqueFastxFiles);









	//is SeqRun covered at all?
	if (SequencingRun.size() < files.uniqueFastxFiles.size()) {
		SequencingRun.resize(files.uniqueFastxFiles.size(), "");
	}
	//transfer  uniqueFastxFiles to vector with SR info
	vector<pair<string, string>>SR2File;
	for (auto uFX : files.uniqueFastxFiles) {
		int tarID = files.idx[uFX.second][0];
		string SR = this->SequencingRun[tarID];
		pair<string, string> tmp(SR, uFX.first);
		SR2File.push_back(tmp);
	}
	//sort vector
	std::sort(SR2File.begin(), SR2File.end());

	for (auto fx : SR2File) {
		pair<string, int> tmp(fx.second, files.uniqueFastxFiles[fx.second]);
		files.uniqFxFls.push_back(tmp);
	}

	if (files.uniqFxFls.size() != files.uniqueFastxFiles.size()) {
		cerr << "Wrong size files.uniqFxFls vs files.uniqueFastxFiles\nAborting..\n";
		exit(623);
	}


	//unique Fas files set up.. check for their existence
	shared_ptr<InputStreamer> testFiles =
		make_shared<InputStreamer>(!files.isFastq, this->getuserReqFastqVer(), "1", "1", 1);
	// For each unique Fa file, create to see if path etc are right
	for (auto uFX : files.uniqFxFls) {
		int tarID = files.idx[uFX.second][0]; string tmp;
		string x = testFiles->setupInput(files.path, tarID, uFX.first, files, this->setPaired(), (*cmdArgs)["-onlyPair"], tmp, true);
	}



}

vector<int> Filters::combiSmplConvergeVec(const vector<string>& inNames) {
	vector<int> retV(inNames.size(), -1);
	unordered_map<string, int> smpl2combi;
	unordered_map<string, int>::iterator s2cIT;
	int cntGrps(-1);
	for (size_t i = 0; i < SampleID_Combi.size(); i++) {
		s2cIT = combiMapCollectGrp.find(SampleID_Combi[i]);
		if (s2cIT == combiMapCollectGrp.end()) {
			cntGrps++;
			combiMapCollectGrp[SampleID_Combi[i]] = cntGrps;
		}
		smpl2combi[SampleID[i]] = combiMapCollectGrp[SampleID_Combi[i]];
	}
	for (size_t i = 0; i < inNames.size(); i++) {
		s2cIT = smpl2combi.find(inNames[i]);
		if (s2cIT == smpl2combi.end()) {
			cerr << "Can't find SampleID " << inNames[i] << " in reference sample_id_ Names\n"; exit(113);
		}
		retV[i] = s2cIT->second;
	}
	return retV;
}


string Filters::shortStats(const string& file) {
	shared_ptr<collectstats> cst = collectStatistics[0];
	string ret("");
	if (file != "") {
		ret += file + "\n";
	}
	if (pairedSeq > 1) {
		ret += "Pair 1: ";
	}
	//char buffer[50];
   const float p1Total = static_cast<float>(cst->total);
	float tmp = p1Total > 0.f ? (100.f * float(cst->total - cst->totalRejected) / p1Total) : 0.f;
	float p1Trimmed = p1Total > 0.f ? (100.f * float(cst->Trimmed) / p1Total) : 0.f;
	ostringstream os;
  os << tmp << "% of " << cst->total << " reads accepted (" << p1Trimmed << "% end-trimmed)\n";
	//	sprintf(buffer, "%.3f%% of %d", tmp, cst->total); ret += buffer;
	//	sprintf(buffer," reads accepted (%.3f%% end-trimmed)\n", (100.f* float(cst->total - cst->Trimmed) / (float)cst->total)); ret += buffer;

	if (pairedSeq > 1) {
		shared_ptr<collectstats> cst = collectStatistics[1];
      const float p2Total = static_cast<float>(cst->total);
		float p2Accepted = p2Total > 0.f ? (100.f * float(cst->total - cst->totalRejected) / p2Total) : 0.f;
		float p2Trimmed = p2Total > 0.f ? (100.f * float(cst->Trimmed) / p2Total) : 0.f;
		os << "Pair 2: " << p2Accepted << "% of " << cst->total;
		os << " reads accepted (" << p2Trimmed << "% end-trimmed)\n";
		//		sprintf(buffer,"Pair 2: %.3f%% of %d", (100.f*float(cst->total - cst->totalRejected) / (float)cst->total), cst->total); ret += buffer;
		//		sprintf(buffer," reads accepted (%.3f%% end - trimmed)\n", (100.f* float(cst->total - cst->Trimmed) / (float)cst->total)); ret += buffer;
	}
	ret += os.str();
	return ret;
}
void Filters::printGC(ostream& os, int Npair) {
	os << "Subset\t\tOccurence\t\tAvg.Quality\n";
	os << "\tA\tT\tG\tC\tA\tT\tG\tC\n";
	os << "R1 pre-filter";
	collectStatistics[0]->PreFilt.printGCstats(os);
	if (Npair > 1) {
		os << "R2 pre-filter";
		collectStatistics[1]->PreFilt.printGCstats(os);
	}
	if (!b_doFilter) { return; }
	os << "R1 filtered";
	collectStatistics[0]->PostFilt.printGCstats(os);
	if (Npair > 1) {
		os << "R2 filtered";
		collectStatistics[1]->PostFilt.printGCstats(os);
	}
}

void Filters::writePrimerVariantReport(const string& filename) const {
	uint64_t totalForwardMatches = 0;
	uint64_t totalReverseMatches = 0;
	map<pair<string, string>, uint64_t> forwardVariants;
	map<pair<string, string>, uint64_t> reverseVariants;
	{
		lock_guard<mutex> lock(collectStatistics[0]->primerVariants.mutex);
		totalForwardMatches = collectStatistics[0]->primerVariants.totalForwardMatches;
		totalReverseMatches = collectStatistics[0]->primerVariants.totalReverseMatches;
		forwardVariants = collectStatistics[0]->primerVariants.forwardVariants;
		reverseVariants = collectStatistics[0]->primerVariants.reverseVariants;
	}

	std::unique_ptr<std::ostream> reportHolder = openOutputFile(
		filename, ios_base::out | ios_base::trunc, 64 * 1024, true);
	std::ostream& report = *reportHolder;
	report << "# Primer variant report (full-length primer matches only; orientations separated)\n";
	report << "# Minimum occurrences threshold: " << primerVariantMinCount_ << "\n";
	report << "# Minimum percentage threshold: " << primerVariantMinFraction_ * 100.f << "%\n";

	auto writeSection = [this, &report](const string& label, uint64_t totalMatches,
		const map<pair<string, string>, uint64_t>& variants) {
		report << "\n[" << label << "]\n";
		report << "# Full-length " << label << " primer matches observed: " << totalMatches << "\n";
		report << "ExpectedPrimer\tObservedPrimer\tOccurrences\tPercentOfOrientationMatches\n";
	vector<pair<pair<string, string>, uint64_t>> allVariants(variants.begin(), variants.end());
		sort(allVariants.begin(), allVariants.end(), [](const auto& left, const auto& right) {
			if (left.second != right.second) {
				return left.second > right.second;
			}
			return left.first < right.first;
		});
		uint64_t reportedVariants = 0;
		for (const auto& variant : allVariants) {
			float fraction = totalMatches == 0 ? 0.f : static_cast<float>(variant.second) / static_cast<float>(totalMatches);
			const bool meetsMinCount = primerVariantMinCount_ == 0 || variant.second >= primerVariantMinCount_;
			const bool meetsMinPercent = primerVariantMinFraction_ <= 0.f || fraction >= primerVariantMinFraction_;
			if (!(meetsMinCount && meetsMinPercent)) {
				continue;
			}
			reportedVariants++;
			report << variant.first.first << '\t' << variant.first.second << '\t' << variant.second << '\t' << fraction * 100.f << '\n';
		}
		if (reportedVariants == 0) {
			report << "# No variants met report thresholds.\n";
		}
	};
	writeSection("Forward", totalForwardMatches, forwardVariants);
	writeSection("Reverse", totalReverseMatches, reverseVariants);
	finalizeOutputFile(reportHolder, filename);
	reportHolder.reset();
}

void Filters::printStats(ostream& give, string file, string outf, bool greenQualStats) {
    debugVerifyStats("printStats");
	//TODO switch min_l to min_l_add
	shared_ptr<collectstats> cst = collectStatistics[0];
	shared_ptr<collectstats> cst2 = collectStatistics[1];
	if (cst2->total != cst->total) {
		//cerr << "Unequal read numbers recorded " << cst->total << "," << cst2->total << endl;
	}
	if (!greenQualStats) {
		cst = statAddition[0];
	}
	bool p2stat = pairedSeq > 1 && greenQualStats;
	constexpr int metricColumnWidth = 50;
	constexpr int countColumnWidth = 20;
	auto printSection = [&give, p2stat, metricColumnWidth, countColumnWidth](const string& title) {
		give << "\n";
		if (p2stat) {
			give << left << setw(metricColumnWidth + 2) << (title + ":")
				<< right << setw(countColumnWidth) << "Read 1"
				<< setw(countColumnWidth) << "Read 2\n";
		}
		else {
			give << title << ":\n";
		}
	};
	auto printCountRow = [&give, p2stat, metricColumnWidth, countColumnWidth](const string& label, uint64_t read1, uint64_t read2 = 0) {
		give << "  " << left << setw(metricColumnWidth) << (label + ":")
			<< right << setw(countColumnWidth) << intwithcommas(read1);
		if (p2stat) {
			give << setw(countColumnWidth) << intwithcommas(read2);
		}
		give << '\n';
	};
	auto formatCountPct = [](uint64_t value, uint64_t total) {
		ostringstream formatted;
		formatted << intwithcommas(value);
		const double pct = total == 0 ? 0.0 : (100.0 * static_cast<double>(value) / static_cast<double>(total));
		formatted << " (" << fixed << setprecision(1) << pct << "%)";
		return formatted.str();
	};
	auto formatLengthImpact = [](double preLength, double postLength, unsigned long preCount, unsigned long postCount) {
		if (preCount == 0 || postCount == 0) {
			return string("n/a");
		}
		ostringstream formatted;
		formatted << fixed << setprecision(1) << preLength << "->" << postLength << " (";
		const double delta = postLength - preLength;
		if (delta >= 0.0) {
			formatted << "+";
		}
		formatted << delta << " bp)";
		return formatted.str();
	};
	auto printPercentRow = [&give, p2stat, metricColumnWidth, countColumnWidth, &formatCountPct](
		const string& label,
		uint64_t read1, uint64_t total1,
		uint64_t read2 = 0, uint64_t total2 = 0) {
		give << "  " << left << setw(metricColumnWidth) << (label + ":")
			<< right << setw(countColumnWidth) << formatCountPct(read1, total1);
		if (p2stat) {
			give << setw(countColumnWidth) << formatCountPct(read2, total2);
		}
		give << '\n';
	};
	auto printInfoRow = [&give, metricColumnWidth](const string& label) {
		give << "  " << left << setw(metricColumnWidth) << label << '\n';
	};
	auto printValueRow = [&give, p2stat, metricColumnWidth, countColumnWidth](const string& label, const string& read1, const string& read2 = string()) {
		give << "  " << left << setw(metricColumnWidth) << (label + ":")
			<< right << setw(countColumnWidth) << read1;
		if (p2stat) {
			give << setw(countColumnWidth) << (read2.empty() ? "-" : read2);
		}
		give << '\n';
	};
	auto formatDecimal = [](float value) {
		ostringstream formatted;
		formatted << fixed << setprecision(2) << value;
		return formatted.str();
	};
	auto sharedPrimerSequence = [](const vector<string>& primers) {
		if (primers.empty() || primers.front().empty() || primers.front().front() == ' ') {
			return string();
		}
		const string& sequence = primers.front();
		for (const string& primer : primers) {
			if (primer != sequence) {
				return string();
			}
		}
		return sequence;
	};
	const bool searchesPrimers = BcutPrimer || Bcheck4illuAdapts;
	const bool searchesForwardPrimer = searchesPrimers && !PrimerL.empty() && !PrimerL.front().empty() && PrimerL.front().front() != ' ';
	const bool searchesReversePrimer = searchesPrimers && bPrimerR && !PrimerR.empty() && !PrimerR.front().empty() && PrimerR.front().front() != ' ';
	const string sharedForwardPrimer = searchesForwardPrimer ? sharedPrimerSequence(PrimerL) : string();
	const string sharedReversePrimer = searchesReversePrimer ? sharedPrimerSequence(PrimerR) : string();
	uint64_t fullLengthForwardPrimerMatches = 0;
	uint64_t fullLengthReversePrimerMatches = 0;
	{
		lock_guard<mutex> lock(collectStatistics[0]->primerVariants.mutex);
		fullLengthForwardPrimerMatches = collectStatistics[0]->primerVariants.totalForwardMatches;
		fullLengthReversePrimerMatches = collectStatistics[0]->primerVariants.totalReverseMatches;
	}
	const uint64_t totalReads1 = cst->total;
	const uint64_t totalReads2 = p2stat ? cst2->total.load() : 0;
	give << "sdm " << sdm_version << " " << sdm_status << endl;
	if (file.length() > 0) {
		give << "Input File:  " << file << endl;
	}
	if (outf == "-") {
		give << "Output File: stdout\n";
	}
	else if (outf.length() > 0) {
		give << "Output File: " << outf << endl;
	}
    if (ontMode_ && greenQualStats) {
        printSection("ONT assignment (before primer/quality filtering)");
        printCountRow("ONT assigned", cst->ontAssigned);
        printCountRow("ONT unassigned", cst->ontUnassigned);
        printCountRow("ONT ambiguous", cst->ontAmbiguous);
        printCountRow("ONT conflicting ends", cst->ontConflictingEnds);
    }
	if (!b_doFilter) {
		give << "No valid Filter file provided; no filtering done on files\n";
		return;
	}
	/*if (!greenQualStats) {
		give << "Statistics of reads that passed the mid qual filter\n";
	} else {
		give << "Statistics of high quality reads\n";
	}*/
	float remSeqs = float(cst->total - cst->totalRejected);
	string ReadTag = "Reads";
	if (isGoldAxe()) { ReadTag = "(Sub)Reads"; }

	printSection("Processing summary");
	if (!greenQualStats) {
		printCountRow(ReadTag + " not meeting high-quality criteria", cst->totalRejected);
	}
	else {
		printCountRow("Reads processed", cst->total, cst2->total);
	}
	if (cst->reversedRds > 0 || cst->swappedRds > 0) {
		if (cst->reversedRds > 0) {
			printCountRow("Reads reverse-complemented", cst->reversedRds, cst2->reversedRds);
		}
		if (cst->swappedRds > 0) {
			printCountRow("Read pairs swapped", cst->swappedRds);
		}
	}

	//int numAccept = (int)(cst->total - cst->totalRejected);
	uint64_t numAccept = cst->totalSuccess - cst->totalMid;
	uint64_t numMid = cst->totalMid;
	if (!greenQualStats) {
		printPercentRow("Rejected", cst->totalRejected, totalReads1);
		printPercentRow("Accepted (high quality)", numAccept, totalReads1);
		printPercentRow("Accepted (mid quality)", numMid, totalReads1);
		printPercentRow("Reads trimmed at the end", cst->Trimmed, totalReads1);
	}
	else {
		uint64_t numMid2 = cst2->totalMid;
		uint64_t numAccept2 = cst2->totalSuccess - cst2->totalMid;
		printPercentRow("Rejected", cst->totalRejected, totalReads1, cst2->totalRejected, totalReads2);
		printPercentRow("Accepted (high quality)", numAccept, totalReads1, numAccept2, totalReads2);
		printPercentRow("Accepted (mid quality)", numMid, totalReads1, numMid2, totalReads2);
		printPercentRow("Reads trimmed at the end", cst->Trimmed, totalReads1, cst2->Trimmed, totalReads2);
	}


	if (false && bPrimerR) { //confusing collectStatistics
		give << ", with rev. primer: " << intwithcommas(cst->RevPrimFound); if (p2stat) { give << "; " << intwithcommas(cst2->RevPrimFound); }
	}

	if (pairedSeq > 1) {
		printCountRow("Recovered singleton reads", cst->singleton, cst2->singleton);
	}
	printCountRow("Low-quality reads recovered (dereplication)", cst->DerepAddBadSeq);
/*	printSection("Filter diagnostics");
	printPercentRow("Alt-threshold rescue: accum. error", cst->altRescueAccumError, totalReads1, cst2->altRescueAccumError, totalReads2);
	printPercentRow("Alt-threshold rescue: avg quality", cst->altRescueQuality, totalReads1, cst2->altRescueQuality, totalReads2);
	printPercentRow("Alt-threshold rescue: ambiguous bases", cst->altRescueAmbiguousBases, totalReads1, cst2->altRescueAmbiguousBases, totalReads2);
	printPercentRow("Reads with multiple fail reasons", cst->multiFailReads, totalReads1, cst2->multiFailReads, totalReads2);
	if (p2stat) {
		printPercentRow("Primer search succeeded (forward)", cst->primerSearchSucceededFwdRead1, totalReads1, cst2->primerSearchSucceededFwdRead2, totalReads2);
		printPercentRow("Primer search succeeded (reverse)", cst->primerSearchSucceededRevRead1, totalReads1, cst2->primerSearchSucceededRevRead2, totalReads2);
	}
	else {
		printPercentRow("Primer search succeeded (forward)", cst->primerSearchSucceededFwdRead1, totalReads1);
		printPercentRow("Primer search succeeded (reverse)", cst->primerSearchSucceededRevRead1, totalReads1);
	}
	*/
	if (p2stat) {
		const uint64_t totalPairs = std::min(totalReads1, totalReads2);
		const uint64_t maxAcceptedPairs = std::min(cst->totalSuccess, cst2->totalSuccess);
		const uint64_t acceptedImbalance = cst->totalSuccess >= cst2->totalSuccess
			? cst->totalSuccess - cst2->totalSuccess
			: cst2->totalSuccess - cst->totalSuccess;
		printSection("Paired-read consistency");
		printValueRow("Maximum pairs with both reads accepted", formatCountPct(maxAcceptedPairs, totalPairs), "n/a");
		printValueRow("Accepted-read imbalance |R1-R2|", formatCountPct(acceptedImbalance, totalPairs), "n/a");
	}

	if (bShortAmplicons) {
		give << "  Short-amplicon mode enabled.\n";
	}
	if (checkSwitchedRdPairs()) {
		//give << "Looked for switched read pairs (" << intwithcommas(revConstellationN) << " detected)" << endl;
	}
	if (greenQualStats) {
		printSection("Post-filter read characteristics (accepted reads only)");
		cst->PostFilt.printStats2(give, remSeqs, 0);
		collectStatistics[1]->PostFilt.printStats2(give, remSeqs, 1);
	}
	else {
		printSection("Additional-output read characteristics (accepted reads only)");
		statAddition[0]->PostFilt.printStats2(give, remSeqs, 0);
	}
	const ReportStats& preStats1 = greenQualStats ? cst->PreFilt : collectStatistics[0]->PreFilt;
	const ReportStats& postStats1 = cst->PostFilt;
	string read2TrimImpact = "n/a";
	if (p2stat) {
		const ReportStats& preStats2 = cst2->PreFilt;
		const ReportStats& postStats2 = cst2->PostFilt;
		read2TrimImpact = formatLengthImpact(preStats2.meanReadLength(), postStats2.meanReadLength(), preStats2.readCount(), postStats2.readCount());
	}
//	printSection("Trim impact summary");
//	printValueRow("Mean read length pre->post",
//		formatLengthImpact(preStats1.meanReadLength(), postStats1.meanReadLength(), preStats1.readCount(), postStats1.readCount()),
//		read2TrimImpact);

	printSection("End trimming");
	float dval = (float)EWthr;	if (!greenQualStats) { dval = (float)alt_EWthr; }
	int Xval = EWwidth;
	if (dval > 0) {
		printPercentRow("Quality < " + formatDecimal(dval) + " in " + to_string(Xval) + " bp window", cst->QWinTrimmed, totalReads1, cst2->QWinTrimmed, totalReads2);
	}
	dval = (float)maxAccumQP;	if (!greenQualStats) { dval = (float)alt_maxAccumQP; }
	if (dval > 0.0) {
		printPercentRow("Accumulated errors > " + formatDecimal(dval), cst->AccErrTrimmed, totalReads1, cst2->AccErrTrimmed, totalReads2);
	}
	if (trimHomonucleotide_ > 0 || cst->HomoNTtrimmed > 0) {
		printPercentRow("Trailing homopolymer >= " + to_string(trimHomonucleotide_) + " nt", cst->HomoNTtrimmed, totalReads1, cst2->HomoNTtrimmed, totalReads2);
	}

	printSection("Rejection reasons (all processed reads)");
	float val = (float)min_l;
	if (val == -1.f) { val = min_l_p; }
	if (!greenQualStats) { val = (float)alt_min_l; }

	printPercentRow("Sequence length below " + formatDecimal(val) + " bp", cst->minL, totalReads1, cst2->minL, totalReads2);
	if (cst->minLqualTrim > 0) {//this is failed because seq was too short after trimming
		printPercentRow("Includes: too short after quality trimming", cst->minLqualTrim, totalReads1, cst2->minLqualTrim, totalReads2);
	}
	float valf = min_q;	if (!greenQualStats) { valf = alt_min_q; }
	printPercentRow("Average quality below " + formatDecimal(valf), cst->AvgQual, totalReads1, cst2->AvgQual, totalReads2);
	printPercentRow("Quality < " + formatDecimal(FQWthr) + " in " + to_string(FQWwidth) + " nt window", cst->QualWin, totalReads1, cst2->QualWin, totalReads2);
	printPercentRow("Sequence length above " + to_string(max_l) + " bp", cst->maxL, totalReads1, cst2->maxL, totalReads2);
	printPercentRow("Homopolymer run above " + to_string(maxHomonucleotide_) + " nt", cst->HomoNT, totalReads1, cst2->HomoNT, totalReads2);
	int val2 = MaxAmb;	if (!greenQualStats) { val2 = alt_MaxAmb; }
	printPercentRow("Ambiguous bases above " + to_string(val2), cst->MaxAmb, totalReads1, cst2->MaxAmb, totalReads2);
	if (BinFilP >= 0.f) {
		printPercentRow("Binomial estimated errors > " + formatDecimal(BinFilErr), cst->BinomialErr, totalReads1, cst2->BinomialErr, totalReads2);
	}
	if ((removeAdapter && tAdapter != "") || bDoMultiplexing || searchesForwardPrimer || searchesReversePrimer) {
		printSection("Primer, adapter, and barcode processing");
	}
	if (removeAdapter && tAdapter != "") {
		printPercentRow("Adapter removed", cst->adapterRem, totalReads1, cst2->adapterRem, totalReads2);
		printInfoRow("Adapter sequence: " + tAdapter);
	}
	if (searchesForwardPrimer) {
		//printPercentRow("Forward primer missing (<= " + to_string(PrimerErrs) + " mismatches)", cst->PrimerFail, totalReads1, cst2->PrimerFail, totalReads2);
		if (!sharedForwardPrimer.empty()) {
			printInfoRow("Forward primer sequence: " + sharedForwardPrimer);
		}
		const uint64_t forwardDetectedRead1 = fullLengthForwardPrimerMatches;
		if (p2stat) {
			printValueRow("Forward primer detected (<= " + to_string(PrimerErrs) + " mismatches)", formatCountPct(forwardDetectedRead1, totalReads1), "n/a");
		}
		else {
			printPercentRow("Forward primer detected (<= " + to_string(PrimerErrs) + " mismatches)", forwardDetectedRead1, totalReads1);
		}
	
	}
	if (searchesReversePrimer) {
		//printPercentRow("Reverse primer missing (<= " + to_string(PrimerErrs) + " mismatches)", cst->PrimerRevFail, totalReads1, cst2->PrimerRevFail, totalReads2);
		if (!sharedReversePrimer.empty()) {
			printInfoRow("Reverse primer sequence: " + sharedReversePrimer);
		}
		const uint64_t reverseDetected = fullLengthReversePrimerMatches;
		if (p2stat) {
			printValueRow("Reverse primer detected (<= " + to_string(PrimerErrs) + " mismatches)", "n/a", formatCountPct(reverseDetected, totalReads2));
		}
		else {
			printPercentRow("Reverse primer detected (<= " + to_string(PrimerErrs) + " mismatches)", reverseDetected, totalReads1);
		}
	}	
	if (greenQualStats && primerVariantMinCount_ > 0 && primerVariantMinFraction_ > 0.f) {
		uint64_t totalForwardMatches = 0;
		uint64_t totalReverseMatches = 0;
		map<pair<string, string>, uint64_t> forwardVariants;
		map<pair<string, string>, uint64_t> reverseVariants;
		{
			lock_guard<mutex> lock(collectStatistics[0]->primerVariants.mutex);
			totalForwardMatches = collectStatistics[0]->primerVariants.totalForwardMatches;
			totalReverseMatches = collectStatistics[0]->primerVariants.totalReverseMatches;
			forwardVariants = collectStatistics[0]->primerVariants.forwardVariants;
			reverseVariants = collectStatistics[0]->primerVariants.reverseVariants;
		}
		const float warningFraction = primerVariantWarningFraction_;
		auto printWarnings = [&give, warningFraction](const string& label, uint64_t totalMatches,
			const map<pair<string, string>, uint64_t>& variants) {
			if (totalMatches > 0) {
				for (const auto& variant : variants) {
				float fraction = static_cast<float>(variant.second) / static_cast<float>(totalMatches);
				if (fraction >= warningFraction) {
					ostringstream variantWarning;
					variantWarning << std::fixed << std::setprecision(1) << fraction * 100.f;
					give << "WARNING: " << label << " primer variant expected primer '" << variant.first.first
						<< "' observed as '" << variant.first.second
						<< "' occurred " << variant.second << " times ("
						<< variantWarning.str() << "% of " << totalMatches
						<< " full-length primer matches).\n";
				}
			}
			}
		};
		printWarnings("Forward", totalForwardMatches, forwardVariants);
		printWarnings("Reverse", totalReverseMatches, reverseVariants);
	}

	if (bDoMultiplexing) {
		if (bDoBarcode) {
			printPercentRow("Barcode not identified (<= " + to_string(barcodeErrors_) + " errors)", cst->TagFail, totalReads1, cst2->TagFail, totalReads2);
			if (doubleBarcodes()) {
				printPercentRow("Read pairs with both barcodes missing", cst->dblTagFail, totalReads1);
			}

			if (barcodeErrors_ > 0) {
				printPercentRow("Barcodes corrected", cst->suc_correct_BC, totalReads1, cst2->suc_correct_BC, totalReads2);
			}

			if (bDoBarcode2) {
				string barcodeMode = "Dual-index barcodes enabled";
				if (barcodesReversed(true) || barcodesReversed(false)) {
					barcodeMode += " (reversed ";
					if (barcodesReversed(false) && barcodesReversed(true)) {
						barcodeMode += "fwd & rev";
					}
					else	if (barcodesReversed(true)) {
						barcodeMode += "fwd";
					}
					else	if (barcodesReversed(false)) {
						barcodeMode += "rev";
					}
					barcodeMode += " barcodes)";
				}
				if (barcodesMixed(true) || barcodesMixed(false)) {
					barcodeMode += string(" (mixed orientation, both searched: ") +
						(barcodesMixed(true) && barcodesMixed(false) ? "fwd & rev" : barcodesMixed(true) ? "fwd" : "rev") + " barcodes)";
				}
				printInfoRow(barcodeMode);
			}
			else if (barcodesReversed(true)) {
				printInfoRow("All barcodes reversed");
			}
			else if (barcodesMixed(true)) {
				printInfoRow("Barcodes in mixed orientation (both searched)");
			}


		}
		else if (bDoHeadSmplID) {
			printPercentRow("Header-tag assignment failed", cst->BarcodeDetectedFail.empty() ? 0 : static_cast<uint64_t>(std::max<int64_t>(0, std::accumulate(cst->BarcodeDetectedFail.begin(), cst->BarcodeDetectedFail.end(), int64_t{0}))), totalReads1,
				cst2->BarcodeDetectedFail.empty() ? 0 : static_cast<uint64_t>(std::max<int64_t>(0, std::accumulate(cst2->BarcodeDetectedFail.begin(), cst2->BarcodeDetectedFail.end(), int64_t{0}))), totalReads2);
		}
	}



	if (isGoldAxe()) {
		GAstatistics->setBCs(SampleID, Barcode, Barcode2);
		GAstatistics->printSummary(give);
		//GAstatistics->printBCtabs(give);
	}

	mergeStats->print(give);


	if (bDoMultiplexing) {
		constexpr int sampleIdWidth = 20;
		constexpr int sampleGroupWidth = 20;
		constexpr int barcodeWidth = 18;
		constexpr int inputFileWidth = 30;
		constexpr int assignedReadsWidth = 16;

		if (bDoBarcode && Barcode.size() > 0 && Barcode[0] != "") {
			//printSection("Per-sample assignments");
			give << "\nPer-sample assignments:\n";
			give << "  " << left << setw(sampleIdWidth) << "Sample ID";
			if (bDoCombiSamples) {
				give << left << setw(sampleGroupWidth) << "Sample group";
			}
			give << left << setw(barcodeWidth) << "Barcode";
			if (bDoBarcode2) { give << left << setw(barcodeWidth) << "Barcode2"; }
			give << right << setw(assignedReadsWidth) << "Instances\n";
			for (unsigned int i = 0; i < Barcode.size(); i++) {
				give << "  " << left << setw(sampleIdWidth) << SampleID[i];
				if (bDoCombiSamples) { give << left << setw(sampleGroupWidth) << SampleID_Combi[i]; }
				give << left << setw(barcodeWidth) << Barcode[i];
				if (bDoBarcode2) {
					give << left << setw(barcodeWidth) << Barcode2[i];
				}
				give << right << setw(assignedReadsWidth) << intwithcommas(cst->BarcodeDetected[i]) << endl;
			}

		}
		else if (bDoHeadSmplID) {
			give << "\nPer-sample assignments:\n";
			give << "  " << left << setw(sampleIdWidth) << "Sample ID";
			if (bDoCombiSamples) { give << left << setw(sampleGroupWidth) << "Sample group"; }
			give << left << setw(barcodeWidth) << "Header tag"
				<< right << setw(assignedReadsWidth) << "Instances\n";
			for (unsigned int i = 0; i < Barcode.size(); i++) {
				give << "  " << left << setw(sampleIdWidth) << SampleID[i];
				if (bDoCombiSamples) { give << left << setw(sampleGroupWidth) << SampleID_Combi[i]; }
				give << left << setw(barcodeWidth) << HeadSmplID[i]
					<< right << setw(assignedReadsWidth) << intwithcommas(cst->BarcodeDetected[i]) << endl;
			}
		}
		else {
			give << "\nPer-sample assignments:\n";
			give << "  " << left << setw(sampleIdWidth) << "Sample ID";
			if (bDoCombiSamples) { give << left << setw(sampleGroupWidth) << "Sample group"; }
			give << left << setw(inputFileWidth) << "Input file (Read 1)" ;
			give << right << setw(assignedReadsWidth) << "Instances" << '\n';
			for (unsigned int i = 0; i < SampleID.size(); i++) {
				string read1File;
				if (i < FastqF.size() && !FastqF[i].empty()) {
					read1File = FastqF[i];
				}
				else if (i < FastaF.size() && !FastaF[i].empty()) {
					read1File = FastaF[i];
				}
				else {
					read1File = "(not assigned)";
				}
				if (read1File != "(not assigned)") {
					size_t separatorPos = read1File.find_last_of("/\\");
					if (separatorPos != string::npos) {
						read1File = read1File.substr(separatorPos + 1);
					}
					separatorPos = read1File.find_first_of(",");
					if (separatorPos != string::npos) {
						read1File = read1File.substr(0,separatorPos);
					}

				}
				give << "  " << left << setw(sampleIdWidth) << SampleID[i];
				if (bDoCombiSamples) { give << left << setw(sampleGroupWidth) << SampleID_Combi[i]; }
				give << left << setw(inputFileWidth) << read1File ;
				give << right << setw(assignedReadsWidth) << intwithcommas(cst->BarcodeDetected[i]) << endl;
			}
		}
	}

}


void Filters::printStats_old(ostream& give, string file, string outf, bool greenQualStats) {
	debugVerifyStats("printStats");
	//TODO switch min_l to min_l_add
	shared_ptr<collectstats> cst = collectStatistics[0];
	shared_ptr<collectstats> cst2 = collectStatistics[1];
	if (cst2->total != cst->total) {
		//cerr << "Unequal read numbers recorded " << cst->total << "," << cst2->total << endl;
	}
	if (!greenQualStats) {
		cst = statAddition[0];
	}
	bool p2stat = pairedSeq > 1 && greenQualStats;
	give << "sdm " << sdm_version << " " << sdm_status << endl;
	if (file.length() > 0) {
		give << "Input File:  " << file << endl;
	}
	if (outf == "-") {
		give << "Output File: stdout\n";
	}
	else if (outf.length() > 0) {
		give << "Output File: " << outf << endl;
	}
	if (!b_doFilter) {
		give << "No valid Filter file provided; no filtering done on files\n";
		return;
	}
	/*if (!greenQualStats) {
		give << "Statistics of reads that passed the mid qual filter\n";
	} else {
		give << "Statistics of high quality reads\n";
	}*/
	float remSeqs = float(cst->total - cst->totalRejected);

	give << endl;

	string ReadTag = "Reads";
	if (isGoldAxe()) { ReadTag = "(Sub)Reads"; }

	if (!greenQualStats) {
		give << ReadTag << " not High qual_: " << intwithcommas(cst->totalRejected.load());
	}
	else {
		give << "Reads processed: " << intwithcommas(cst->total.load());
		if (p2stat) {
			give << "; " << intwithcommas(cst2->total.load()) << " (pair 1;pair 2)";
		}
	}
	give << endl;
	if (cst->reversedRds > 0 || cst->swappedRds > 0) {
		if (cst->reversedRds > 0) {
			give << cst->reversedRds;
			if (p2stat) { give << ";" << cst2->reversedRds; }
			give << " reads reverse-translated";
			if (cst->swappedRds > 0) {
				give << ", ";
			}
		}
		if (cst->swappedRds > 0) {
			give << cst->swappedRds << " read pairs swapped";
		}
		give << endl;
	}

	//int numAccept = (int)(cst->total - cst->totalRejected);
	uint64_t numAccept = cst->totalSuccess - cst->totalMid;
	uint64_t numMid = cst->totalMid;
	if (!greenQualStats) {
		give << "Rejected:" << intwithcommas(cst->totalRejected.load()) << endl;
		give << "Accepted (High qual): " << intwithcommas(numAccept) << " (" << intwithcommas(cst->Trimmed) << " end-trimmed)\n";
		give << "Accepted (Mid qual): " << intwithcommas(numMid) << endl;
	}
	else {
		if (p2stat) {
			uint64_t numMid2 = cst2->totalMid;
			uint64_t numAccept2 = cst2->totalSuccess - cst2->totalMid;
			give << "Rejected: " << intwithcommas(cst->totalRejected.load()) << "; " << intwithcommas(cst2->totalRejected.load()) << endl;
			give << "Accepted (High qual): " << intwithcommas(numAccept) << "; " << intwithcommas(numAccept2) << " (" << intwithcommas(cst->Trimmed) << "; " << intwithcommas(cst2->Trimmed) << " end-trimmed)\n";
			give << "Accepted (Mid qual): " << intwithcommas(numMid) << "; " << intwithcommas(numMid2) << endl;
		}
		else {
			give << "Rejected: " << intwithcommas(cst->totalRejected.load()) << endl;
			give << "Accepted (High qual): " << intwithcommas(numAccept) << " (" << intwithcommas(cst->Trimmed) << " end-trimmed)\n";
			give << "Accepted (Mid qual): " << intwithcommas(numMid) << endl;
		}
	}


	if (false && bPrimerR) { //confusing collectStatistics
		give << ", with rev. primer: " << intwithcommas(cst->RevPrimFound); if (p2stat) { give << "; " << intwithcommas(cst2->RevPrimFound); }
	}

	if (pairedSeq > 1) {
		give << "Singletons among these: " << intwithcommas(cst->singleton) << "; " << intwithcommas(cst2->singleton) << endl;
	}
	give << "Bad Reads recovered with dereplication: " << intwithcommas(cst->DerepAddBadSeq) << endl;

	if (bShortAmplicons) {
		give << "Short amplicon mode.\n";
	}
	if (checkSwitchedRdPairs()) {
		//give << "Looked for switched read pairs (" << intwithcommas(revConstellationN) << " detected)" << endl;
	}
	if (greenQualStats) {
		cst->PostFilt.printStats2(give, remSeqs, 0);
		collectStatistics[1]->PostFilt.printStats2(give, remSeqs, 1);
	}
	else {
		statAddition[0]->PostFilt.printStats2(give, remSeqs, 0);
	}

	give << "Trimmed due to:\n";
	//EWwidth, EWthr  no stat for this so far
	float dval = (float)EWthr;	if (!greenQualStats) { dval = (float)alt_EWthr; }
	int Xval = EWwidth;
	if (EWthr > 0) {
		give << "  > " << EWthr << " avg qual_ in " << Xval << " bp windows : " << spaceX(10 - digitsFlt(dval)) << intwithcommas(cst->QWinTrimmed);
		if (p2stat) { give << "; " << intwithcommas(cst2->QWinTrimmed); } give << endl;
	}
	dval = (float)maxAccumQP;	if (!greenQualStats) { dval = (float)alt_maxAccumQP; }
	if (maxAccumQP > 0.0) {
		give << "  > (" << dval << ") acc. errors, trimmed seqs : " << spaceX(8 - digitsFlt(dval)) << intwithcommas(cst->AccErrTrimmed);
		if (p2stat) { give << "; " << intwithcommas(cst2->AccErrTrimmed); } give << endl;
	}

	give << "  > (" << trimHomonucleotide_ << ") trailing homo-nt trimmed  : " << spaceX(17 - digitsInt(maxHomonucleotide_)) << intwithcommas(cst->HomoNTtrimmed);
	if (p2stat) { give << "; " << intwithcommas(cst2->HomoNTtrimmed); } give << endl;

	give << "Rejected due to:\n";
	float val = (float)min_l;
	if (val == -1.f) { val = min_l_p; }
	if (!greenQualStats) { val = (float)alt_min_l; }

	give << "  < min Sequence length (" << val << ")  : " << spaceX(18 - digitsFlt(val)) << intwithcommas(cst->minL);
	if (p2stat) { give << "; " << intwithcommas(cst2->minL); } give << endl;
	if (cst->minLqualTrim > 0) {//this is failed because seq was too short after trimming
		give << "       -after Quality trimming : " << spaceX(10) << intwithcommas(cst->minLqualTrim);
		if (p2stat) { give << "; " << intwithcommas(cst2->minLqualTrim); } give << endl;
	}
	float valf = min_q;	if (!greenQualStats) { valf = alt_min_q; }
	give << "  < avg Quality (" << valf << ")  : " << spaceX(21 - digitsInt((int)min_q)) << intwithcommas(cst->AvgQual);
	if (p2stat) { give << "; " << intwithcommas(cst2->AvgQual); } give << endl;
	give << "  < window (" << FQWwidth << " nt) avg. Quality (" << FQWthr << ")  : " << spaceX(5 - digitsInt(FQWwidth)) << intwithcommas(cst->QualWin);
	if (p2stat) { give << "; " << intwithcommas(cst2->QualWin); } give << endl;
	give << "  > max Sequence length (" << max_l << ")  : " << spaceX(18 - digitsInt(max_l)) << intwithcommas(cst->maxL);
	if (p2stat) { give << "; " << intwithcommas(cst2->maxL); } give << endl;
	give << "  > (" << maxHomonucleotide_ << ") homo-nt run  : " << spaceX(21 - digitsInt(maxHomonucleotide_)) << intwithcommas(cst->HomoNT);
	if (p2stat) { give << "; " << intwithcommas(cst2->HomoNT); } give << endl;
	int val2 = MaxAmb;	if (!greenQualStats) { val2 = alt_MaxAmb; }
	give << "  > (" << val2 << ") amb. Bases  : " << spaceX(22 - digitsInt(val2)) << intwithcommas(cst->MaxAmb);
	if (p2stat) { give << "; " << intwithcommas(cst2->MaxAmb); } give << endl;
	if (BinFilP >= 0.f) {
		give << "  > (" << BinFilErr << ") binomial est. errors : " << spaceX(13 - digitsFlt(BinFilErr)) << intwithcommas(cst->BinomialErr);
		if (p2stat) { give << "; " << intwithcommas(cst2->BinomialErr); } give << endl;
	}
	if ((removeAdapter && tAdapter != "") || (bDoMultiplexing || cst->PrimerFail > 0) || ((!greenQualStats && alt_bRequireFwdPrim) || bRequireFwdPrim)
		|| bPrimerR) {
		give << "Specific sequence searches:\n";
	}
	if (removeAdapter && tAdapter != "") {
		give << "  -removed adapter (" << tAdapter << ")  : " << spaceX(18 - (uint)tAdapter.length()) << intwithcommas(cst->adapterRem);
		if (p2stat) { give << "; " << intwithcommas(cst2->adapterRem); } give << endl;
	}
	if ((bDoMultiplexing || cst->PrimerFail > 0) || ((!greenQualStats && alt_bRequireFwdPrim) || bRequireFwdPrim)) {
		give << "  -With fwd Primer remaining (<= " << PrimerErrs << " mismatches";
		if ((!greenQualStats && alt_bRequireFwdPrim) || bRequireFwdPrim) {
			give << ", required) : ";
			give << spaceX(1 - digitsInt(PrimerErrs));
		}
		else {
			give << ") : " << spaceX(11 - digitsInt(PrimerErrs));
		}
		give << intwithcommas(cst->PrimerFail);
		if (p2stat) { give << "; " << intwithcommas(cst2->PrimerFail) << endl; }
		else { give << endl; }
	}
	if (greenQualStats && primerVariantMinCount_ > 0 && primerVariantMinFraction_ > 0.f) {
		uint64_t totalForwardMatches = 0;
		uint64_t totalReverseMatches = 0;
		map<pair<string, string>, uint64_t> forwardVariants;
		map<pair<string, string>, uint64_t> reverseVariants;
		{
			lock_guard<mutex> lock(collectStatistics[0]->primerVariants.mutex);
			totalForwardMatches = collectStatistics[0]->primerVariants.totalForwardMatches;
			totalReverseMatches = collectStatistics[0]->primerVariants.totalReverseMatches;
			forwardVariants = collectStatistics[0]->primerVariants.forwardVariants;
			reverseVariants = collectStatistics[0]->primerVariants.reverseVariants;
		}
		const float warningFraction = primerVariantWarningFraction_;
		auto printWarnings = [&give, warningFraction](const string& label, uint64_t totalMatches,
			const map<pair<string, string>, uint64_t>& variants) {
			if (totalMatches > 0) {
				for (const auto& variant : variants) {
					float fraction = static_cast<float>(variant.second) / static_cast<float>(totalMatches);
					if (fraction >= warningFraction) {
					ostringstream variantWarning;
					variantWarning << std::fixed << std::setprecision(1) << fraction * 100.f;
					give << "WARNING: " << label << " primer variant expected primer '" << variant.first.first
						<< "' observed as '" << variant.first.second
						<< "' occurred " << variant.second << " times ("
						<< variantWarning.str() << "% of " << totalMatches
						<< " full-length primer matches).\n";
				}
			}
			}
		};
		printWarnings("Forward", totalForwardMatches, forwardVariants);
		printWarnings("Reverse", totalReverseMatches, reverseVariants);
	}
	if (bPrimerR) {
		give << "  -With rev Primer remaining (<= " << PrimerErrs << " mismatches";
		if ((!greenQualStats && alt_bRequireRevPrim) || bRequireRevPrim) {
			give << ", required) : ";
			give << spaceX(1 - digitsInt(PrimerErrs));
		}
		else {
			give << ") : " << spaceX(11 - digitsInt(PrimerErrs));
		}
		give << intwithcommas(cst->PrimerRevFail);
		if (p2stat) { give << "; " << intwithcommas(cst2->PrimerRevFail) << endl; }
		else { give << endl; }
	}
	if (bDoMultiplexing) {
		if (bDoBarcode) {
			give << "  -Barcode unidentified (max " << barcodeErrors_ << " errors) : " << spaceX(19 - digitsInt(barcodeErrors_)) << intwithcommas(cst->TagFail);
			if (p2stat && (cst2->TagFail > 0 || doubleBarcodes())) { give << "; " << intwithcommas(cst2->TagFail); give << " (" << intwithcommas(cst->dblTagFail) << " pairs failed)"; }
			give << endl;

			if (barcodeErrors_ > 0) {
				give << "    -corrected barcodes: " << spaceX(18) << intwithcommas(cst->suc_correct_BC);
				if (p2stat) { give << "; " << intwithcommas(cst2->suc_correct_BC); }
				give << endl;
				//<< ", failed to correct barcode: " << spaceX(5 - digitsInt(FQWwidth)) << intwithcommas((int)cst->fail_correct_BC) << endl;
			}

			if (bDoBarcode2) {
				give << "    -used dual index barcodes";
				if (barcodesReversed(true) || barcodesReversed(false)) {
					give << " (reversed_ ";
					if (barcodesReversed(false) && barcodesReversed(true)) {
						give << " fwd & rev";
					}
					else	if (barcodesReversed(true)) {
						give << " fwd";
					}
					else	if (barcodesReversed(false)) {
						give << " rev";
					}
					give << " BCs)" << endl;
				}

			}
			else if (barcodesReversed(true)) {
				give << "    -reversed_ all barcodes" << endl;
			}


		}
		else if (bDoHeadSmplID) {
			give << "  -Failed to assign sequences to header tag : " << intwithcommas((int)barcodeErrors_) << endl;
		}
	}



	if (isGoldAxe()) {
		GAstatistics->setBCs(SampleID, Barcode, Barcode2);
		GAstatistics->printSummary(give);
		//GAstatistics->printBCtabs(give);
	}

	mergeStats->print(give);


	if (bDoMultiplexing) {

		if (bDoBarcode) {
			give << endl << "SampleID";
			if (bDoCombiSamples) {
				give << "\tSampleGroup";
			}
			give << "\tBarcode";
			if (bDoBarcode2) { give << "\tBarcode2"; }
			give << "\tInstances\n";
			for (unsigned int i = 0; i < Barcode.size(); i++) {
				give << SampleID[i] << "\t";
				if (bDoCombiSamples) { give << SampleID_Combi[i] << "\t"; }
				give << Barcode[i];
				if (bDoBarcode2) {
					give << "\t" << Barcode2[i];
				}
				give << "\t" << intwithcommas(cst->BarcodeDetected[i]) << endl;
			}

		}
		else if (bDoHeadSmplID) {
			give << endl << "SampleID\t";
			if (bDoCombiSamples) { give << "\tSampleGroup"; }
			give << "\tSampleID\tInstances\n";
			for (unsigned int i = 0; i < Barcode.size(); i++) {
				give << SampleID[i] << "\t";
				if (bDoCombiSamples) { give << SampleID_Combi[i] << "\t"; }
				give << HeadSmplID[i] << "\t" << intwithcommas(cst->BarcodeDetected[i]) << endl;
			}
		}
	}

}


//statistics for each single sample 
void Filters::SmplSpecStats(ostream& give) {
	shared_ptr<collectstats> cst = collectStatistics[0];
	shared_ptr<collectstats> cst2 = collectStatistics[1];
	bool p2stat = pairedSeq > 1;
	give << std::setprecision(3);
	give << "SampleID";
	if (bDoCombiSamples) {
		give << "\tSampleGroup";
	}
	if (bDoHeadSmplID) {
		give << "\tSampleID";

	}
	else {
		if (bDoBarcode2) { give << "\tBarcode\tBarcode2"; }
		else { give << "\tBarcode"; }
	}
	if (p2stat) {
		give << "\tRead1Accepted\tRead1Filtered\tRead1PassedFrac\tRead2Accepted\tRead2Filtered\tRead2PassedFrac\n";
	}
	else {
		give << "\tReadsAccepted\tReadsFailed\tPassed%\n";
	}
	for (unsigned int i = 0; i < Barcode.size(); i++) {
		give << SampleID[i] << "\t";
		if (bDoCombiSamples) { give << SampleID_Combi[i] << "\t"; }
		if (p2stat) {
			give << (bDoHeadSmplID ? HeadSmplID[i] : Barcode[i]) << "\t";
			if (!bDoHeadSmplID && bDoBarcode2) { give << Barcode2[i] << "\t"; }
			give << cst->BarcodeDetected[i] << "\t" << cst->BarcodeDetectedFail[i] << "\t";
			float totSum = (float(cst->BarcodeDetected[i]) + float(cst->BarcodeDetectedFail[i]));
			if (totSum > 0) {
				give << float(cst->BarcodeDetected[i]) / totSum << "\t";
			}
			else { give << "NA\t"; }

			give << cst2->BarcodeDetected[i] << "\t" << cst2->BarcodeDetectedFail[i] << "\t";
			totSum = (float(cst2->BarcodeDetected[i]) + float(cst2->BarcodeDetectedFail[i]));
			if (totSum > 0) {
				give << float(cst2->BarcodeDetected[i]) / totSum << "";
			}
			else { give << "NA"; }
			give << endl;
		}
		else {
			give << (bDoHeadSmplID ? HeadSmplID[i] : Barcode[i]) << "\t";
			if (!bDoHeadSmplID && bDoBarcode2) { give << Barcode2[i] << "\t"; }
			give << cst->BarcodeDetected[i]
				<< "\t" << cst->BarcodeDetectedFail[i] << "\t";

			float totSum = (float(cst->BarcodeDetected[i]) + float(cst->BarcodeDetectedFail[i]));
			if (totSum > 0) {
				give << float(cst->BarcodeDetected[i]) / totSum << "";
			}
			else { give << "NA"; }
			give << endl;
		}
	}



}



void Filters::addStats(Filters* fil, vector<int>& idx) {
	for (size_t i = 0; i < 2; i++) {
		collectStatistics[i]->addStats(fil->collectStatistics[i], idx);
		if (bAdditionalOutput) {
			statAddition[i]->addStats(fil->statAddition[i], idx);
		}
	}
	// Worker statistics do not own output counters or file generations.

	GAstatistics->addStats(fil->GAstatistics);
	mergeStats->addStats(fil->mergeStats);
	//revConstellationN += fil->revConstellationN;
}
