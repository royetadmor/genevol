#include "LikelihoodUtils.h"
#include <algorithm>

using namespace bpp;
using namespace std;


std::shared_ptr<NonHomogeneousSubstitutionProcess> LikelihoodUtils::createSubstitutionProcess(ModelParameters* m, std::shared_ptr<bpp::PhyloTree> tree, std::map<int, std::vector<double>> rateParams, std::vector<int> rateChangeType, std::shared_ptr<DiscreteDistributionInterface> rDist, std::map<uint, double> wgdQMap, double rootLambda, bool freeLambda) {
    // Create substitution process components
    auto parTree = std::make_shared<ParametrizablePhyloTree>(*tree);

    // Create substitution model
    auto subModel = std::make_shared<GeneCountSubstitutionModel>(
        m->alphabet_, rateParams, GeneCountSubstitutionModel::rootFreqType::ROOT_LL, rateChangeType, m);

    // Calculate and set root frequencies
    std::shared_ptr<FrequencySetInterface> rootFrequencies;
    if (m->rootFreqModel_ == "NegBinomial") {
        rootFrequencies = negBinRootFreqSet(m, subModel->getStateMap());
    } else {
        rootFrequencies = poissonRootFreqSet(m, subModel->getStateMap(), rootLambda, freeLambda);
    }

    // Create substitution process
    auto subProcesses = std::make_shared<NonHomogeneousSubstitutionProcess>(rDist, parTree, rootFrequencies);

    std::vector<uint> regularEdgeIds;
    std::vector<uint> wgdEdgeIds;
    for (auto& node : tree->getAllNodes()) {
        if (tree->getNodeIndex(node) == tree->getRootIndex()) continue;
        auto edge = tree->getEdgeToFather(node);
        if (edge->getLength() != 0)
            regularEdgeIds.push_back(tree->getEdgeIndex(edge));
        else
            wgdEdgeIds.push_back(tree->getEdgeIndex(edge));
    }

    subProcesses->addModel(subModel, regularEdgeIds);
    for (uint edgeId : wgdEdgeIds) {
        double q = (!wgdQMap.empty() && wgdQMap.count(edgeId)) ? wgdQMap.at(edgeId) : 0.0;
        std::string modelId = "WGD_" + std::to_string(edgeId);
        auto wgdSubModel = std::make_shared<WGDSubstitutionModel>(subModel, q, m->maxState_, modelId);
        subProcesses->addModel(wgdSubModel, std::vector<uint>{edgeId});
    }

    return subProcesses;
}

SingleProcessPhyloLikelihood* LikelihoodUtils::createLikelihoodProcess(ModelParameters* m, std::shared_ptr<bpp::PhyloTree> tree, std::map<int, std::vector<double>> rateParams, std::vector<int> rateChangeType, std::map<string, string> constraintedParams, std::shared_ptr<DiscreteDistributionInterface> rDist, std::map<uint, double> wgdQMap, double rootLambda, bool freeLambda) {
    auto subProcesses = createSubstitutionProcess(m, tree, rateParams, rateChangeType, rDist, wgdQMap, rootLambda, freeLambda);
    
    auto nsubPro = std::shared_ptr<SubstitutionProcessInterface>(subProcesses->clone());
    // Check for constrainted params, avoid constraining when computing WGD
    std::vector<uint> wgdEdgeIds;
    for (auto& node : tree->getAllNodes()) {
        if (tree->getNodeIndex(node) == tree->getRootIndex()) continue;
        if (tree->getEdgeToFather(node)->getLength() == 0)
            wgdEdgeIds.push_back(tree->getEdgeIndex(tree->getEdgeToFather(node)));
    }
    if (!constraintedParams.empty() && wgdEdgeIds.empty()) {
        auto aliasable = dynamic_cast<AbstractParameterAliasable*>(nsubPro.get());
        setProcessConstraintedParams(constraintedParams, aliasable);
    }

    Context* context = new Context();
    auto lik = std::make_shared<LikelihoodCalculationSingleProcess>(*context, m->container_, nsubPro);
    return new SingleProcessPhyloLikelihood(*context, lik, lik->getParameters());
}

void LikelihoodUtils::deleteLikelihoodProcess(SingleProcessPhyloLikelihood* lik) {
    auto context = &(lik->context());
    delete context;
    delete lik;
}

int LikelihoodUtils::getParamIndex(string name) {
    
    // find underscore, if non exist that it's a non-substitution parameter
    size_t pos = name.find('_');
    if (pos == std::string::npos || pos == 0) {
        return 0;
    }
    char index = name[pos - 1];
    if (!std::isdigit(static_cast<unsigned char>(index))) {
        throw std::runtime_error(std::string("Character before underscore is not a digit: ") + index);
    }

    return index - '0'; // convert char digit to int
}

std::vector<string> LikelihoodUtils::filterParamsByName(std::vector<std::string> listOfParams, std::string paramName)
{
    std::vector<std::string> result;

    // find underscore, if non exist that it's a non-substitution parameter
    size_t pos = paramName.find('_');
    if (pos == std::string::npos) {
        result.push_back(paramName);
        return result;
    }

    // extract substring before underscore
    std::string prefix = paramName.substr(0, pos-1);

    // collect matches
    for (const auto& s : listOfParams)
    {
        if (s.find(prefix) != std::string::npos)
        {
            result.push_back(s);
        }
    }

    return result;
}

void LikelihoodUtils::setProcessConstraintedParams(std::map<string, string> constraintedParams, AbstractParameterAliasable* aliasable) {
    ParameterList params = aliasable->getParameters();
    for (const auto& pair : constraintedParams) {
        vector<string> p1 = LikelihoodUtils::getParametersByName(params, pair.first);
        vector<string> p2 = LikelihoodUtils::getParametersByName(params, pair.second);
        for (const auto& s1 : p1) {
            for (const auto& s2 : p2) {
                if (s1.substr(s1.size() - 3) == s2.substr(s2.size() - 3)) {
                    std::cout << "Aliasing " << s1 << " <-> " << s2 << std::endl;
                    aliasable->aliasParameters(s1,s2);
                    continue;
                }
            }
        }
    }
}

// Given a parameter name, returns all matching parameters names from the substitution model
// i.e., if the parameter name is "gain", it will return "GeneCount.gain0_1, GeneCount.gain1_1" etc.
vector<string> LikelihoodUtils::getParametersByName(ParameterList params, string name) {
    vector<string> res;
    for (size_t i = 0; i < params.size(); ++i)
    {
        const string paramName = params[i].getName();
        if (paramName.find(name) != std::string::npos) // substring found
        {
            res.push_back(paramName);
        }
    }
    return res;
}

std::vector<double> LikelihoodUtils::calculateExpectedRatePerSite(SingleProcessPhyloLikelihood* lik, const bool normalize) {
  std::vector<double> res;
  std::shared_ptr<const SubstitutionProcessInterface> pSP = lik->getSubstitutionProcess();
  auto pDD = pSP->getRateDistribution();
  auto sites = lik->getData();
  for (size_t i = 0; i < sites->getNumberOfSites(); ++i) {
    auto post = lik->getPosteriorProbabilitiesForSitePerClass(i);
    double expectedR = 0;
    for (size_t j = 0; j < post.size(); ++j) {
      auto cat = pDD->getCategory(j);
      expectedR += post[j] * cat;
    }
    res.push_back(expectedR);
  }
  if (normalize) {
    normalizeVector(res);
  }
  return res;
}

void LikelihoodUtils::normalizeVector(vector<double>& data) {
    if (data.empty()) {
        throw invalid_argument("Input vector is empty.");
    }

    // Compute mean
    double sum = accumulate(data.begin(), data.end(), 0.0);
    double size = static_cast<double>(data.size());
    double mean = sum / size;

    // Compute standard deviation
    double sq_sum = 0.0;
    for (double val : data) {
        sq_sum += (val - mean) * (val - mean);
    }
    double stdev = sqrt(sq_sum / size);

    if (stdev == 0.0) {
        throw runtime_error("Standard deviation is zero. Cannot normalize.");
    }

    // Normalize each element
    for (double& val : data) {
        val = (val - mean) / stdev;
    }
}

bool LikelihoodUtils::isFixedParam(const std::string& name, const std::vector<string> params) {
    for (const std::string& element : params) {
        if (name.find(element) != std::string::npos) {
            return true;
        }
    }
    return false;
}

void LikelihoodUtils::printResults(SingleProcessPhyloLikelihood* lik, bool printRate4Site, size_t fixedParams) {
    double likelihood = lik->getValue();
    double aic = ModelAdequacyUtils::calculateAIC(lik, 0, fixedParams);

    std::cout << "Likelihood: " << likelihood << std::endl;
    std::cout << "AIC score: " << aic << std::endl;

    ParameterList params = lik->getParameters();
    double totalTreeLength = 0.0;
    for (size_t i = 0; i < params.size(); ++i) {
        if (params[i].getName().find("BrLen") != std::string::npos)
            totalTreeLength += params[i].getValue();
    }

    std::cout << "Parameter values:" << std::endl;
    for (size_t i = 0; i < params.size(); ++i) {
        if (params[i].getName().find("BrLen") == std::string::npos) {
            std::cout << "  " << params[i].getName() << " = " << params[i].getValue();
            if (params[i].getName().find("GeneCount") != std::string::npos)
                std::cout << "  (expected events: " << params[i].getValue() * totalTreeLength << ")";
            std::cout << std::endl;
        }
    }

    if (printRate4Site) {
        std::cout << "Calculating expected rate per site" << std::endl;
        auto ratePerSite = LikelihoodUtils::calculateExpectedRatePerSite(lik, false);
        for (size_t i = 0; i < ratePerSite.size(); ++i) {
            std::cout << "Expected rate at site " << i << " is " << ratePerSite[i] << std::endl;
        }
    }
}

void LikelihoodUtils::printLikelihoodPerSite(SingleProcessPhyloLikelihood* lik)
{
    auto perSite = lik->getLikelihoodPerSite();
    std::cout << "Log-likelihood per site:" << std::endl;
    for (size_t i = 0; i < perSite.size(); ++i) {
        double ll = -(std::log(bpp::ExtendedFloat::convert(perSite[i])));
        std::cout << "  site " << i << ": " << ll << std::endl;
    }
}

// Function mostly for debugging, consider removing in the future
void LikelihoodUtils::printRootFreqsPerSite(SingleProcessPhyloLikelihood* lik)
{
    auto process = lik->getSubstitutionProcess();

    if (process->hasRootFrequencySet())
    {
    auto rootFreqSet = process->getRootFrequencySet();
    const std::vector<double>& freqs = rootFreqSet->getFrequencies();

    std::cout << "Root frequencies:\n";
    for (size_t i = 0; i < freqs.size(); ++i)
        std::cout << "  f[" << i << "] = " << freqs[i] << '\n';
    }
}

std::shared_ptr<PoissonFrequencySet> LikelihoodUtils::poissonRootFreqSet(ModelParameters* m, std::shared_ptr<const StateMapInterface> stateMap, double rootLambda, bool freeLambda) {
    if (rootLambda > 0.0) {
        return std::make_shared<PoissonFrequencySet>(stateMap, rootLambda, freeLambda);
    }

    double total = 0.0;
    double totalDataSize = 0.0;
    const size_t nSites = m->container_->getNumberOfSites();

    for (size_t i = 0; i < nSites; ++i)
    {
        const bpp::Site& site = m->container_->site(i);
        const size_t siteSize = site.size();
        totalDataSize += siteSize;
        for (size_t j = 0; j < siteSize; ++j)
            total += site[j];
    }
    double lambda = total / totalDataSize;
    return std::make_shared<PoissonFrequencySet>(stateMap, lambda, true);
}

std::shared_ptr<NegBinomialFrequencySet> LikelihoodUtils::negBinRootFreqSet(ModelParameters* m, std::shared_ptr<const StateMapInterface> stateMap) {
    double total = 0.0;
    double totalDataSize = 0.0;
    const size_t nSites = m->container_->getNumberOfSites();

    for (size_t i = 0; i < nSites; ++i)
    {
        const bpp::Site& site = m->container_->site(i);
        const size_t siteSize = site.size();
        totalDataSize += siteSize;
        for (size_t j = 0; j < siteSize; ++j)
            total += site[j];
    }
    double mu = total / totalDataSize;
    return std::make_shared<NegBinomialFrequencySet>(stateMap, 1.0, mu);
}


void LikelihoodUtils::optimizeModelParametersOneDimension(SingleProcessPhyloLikelihood* likelihoodProcess, ModelParameters* m,double tol, unsigned int maxNumOfIterations)
{
    // Initialize optimizer
    SecondOrderDerivable* f = likelihoodProcess;
    // This is passed to the optimizer to the original object isn't deleted
    auto fBorrowed = std::shared_ptr<SecondOrderDerivable>(f, [](SecondOrderDerivable*) {});
    // Using ExtendedBrentOptimizer to enable BRACKET_SIMPLE. this can be reverted by switching to BrentOneDimension
    ExtendedBrentOptimizer* optimizer = new ExtendedBrentOptimizer(std::shared_ptr<SecondOrderDerivable>(fBorrowed));
    optimizer->setVerbose(1);
    optimizer->setProfiler(0);
    optimizer->setMessageHandler(0);
    optimizer->setConstraintPolicy(AutoParameter::CONSTRAINTS_AUTO);
    optimizer->setMaximumNumberOfEvaluations(100);

    // Can use BRACKET_INWARD or BRACKET_OUTWARD instead
    optimizer->setBracketing(ExtendedBrentOptimizer::BRACKET_SIMPLE);

    // initializing the likelihood values
    double currentLikelihood = likelihoodProcess->getValue();
    double prevLikelihood;
    int minDomain = m->minState_;
    int maxDomain = m->maxState_;
    std::vector<int> rateChangeType = m->rateChangeType_;

    
    vector<string> rParamsNames = likelihoodProcess->getRateDistributionParameters().getParameterNames();
    vector<string> rootFreqParamsNames = likelihoodProcess->getRootFrequenciesParameters().getParameterNames();
    vector<string> parametersNames = likelihoodProcess->getSubstitutionModelParameters().getParameterNames();
    parametersNames.insert(parametersNames.end(), rParamsNames.begin(), rParamsNames.end());
    parametersNames.insert(parametersNames.end(), rootFreqParamsNames.begin(), rootFreqParamsNames.end());
    ParameterList params = likelihoodProcess->getParameters();


    size_t nbParams = parametersNames.size();
    // starting iterations of optimization
    for (size_t i = 0; i < maxNumOfIterations; i++)
    {
        prevLikelihood = currentLikelihood;
        for (size_t j = 0; j < nbParams; j ++)
        {
            double lowerBound, upperBound;            
            const string nameOfParam = parametersNames[j];
            std::cout << "Previous value of "+ nameOfParam + " is: "+ std::to_string(likelihoodProcess->getParameters().getParameter(nameOfParam)->getValue()) << std::endl;

            if (LikelihoodUtils::isFixedParam(nameOfParam, m->fixedParams_) || nameOfParam.find("WGD") != std::string::npos) {
                std::cout << "Skipping " << nameOfParam << std::endl;
                continue;
            }

            // param names corresponding to the parameter type
            std::vector<string> paramsNames = LikelihoodUtils::filterParamsByName(parametersNames, nameOfParam);

            size_t index = LikelihoodUtils::getParamIndex(nameOfParam);

            // Handle bound calculation for gamma dist params and NegBinomial r
            if (nameOfParam.find("Gamma") != std::string::npos) {
                lowerBound = 0.05;
                upperBound = 100;
            } else if (nameOfParam.find("NegBinomial") != std::string::npos) {
                lowerBound = 0.01;
                upperBound = 100;
            } else if (nameOfParam.find("Poisson") != std::string::npos) {
                lowerBound = 0.01;
                upperBound = 100;
            } else {
                GeneCountDependencyFunction* functionOp;
                GeneCountDependencyFunction::FunctionType funcType = static_cast<GeneCountDependencyFunction::FunctionType>(rateChangeType[GeneCountSubstitutionModel::getParamIndexByName(nameOfParam)]);
                functionOp = compositeParameter::getDependencyFunction(funcType);
                functionOp->setDomainsIfNeeded(minDomain, maxDomain);
                functionOp->updateBounds(params, paramsNames, index, &lowerBound, &upperBound, maxDomain);
                functionOp->updateBounds(f, nameOfParam, lowerBound, upperBound);
                delete functionOp;
            };

            std::cout << "Parameter name is: " + nameOfParam << std::endl;
            optimizer->getStopCondition()->setTolerance(tol);
            optimizer->setInitialInterval(lowerBound, upperBound);
            optimizer->init(params.createSubList(nameOfParam));
            currentLikelihood = optimizer->optimize();
            std::cout << "\nCurrent likelihood: " + std::to_string(currentLikelihood) << std::endl;
            std::cout << nameOfParam + " parameter value after optimization "+ std::to_string(likelihoodProcess->getParameters().getParameter(nameOfParam)->getValue()) << std::endl;
        }

        if (std::abs(prevLikelihood-currentLikelihood) < tol){
            break;
        }

    }
    delete optimizer;
}

std::map<int, std::vector<double>> LikelihoodUtils::createRandomRateParams(ModelParameters* m) {
    std::map<int, std::vector<double>> result;

    for (const auto& kv : m->paramMap_) {
        int key = kv.first;
        const std::vector<double>& userValues = kv.second;

        GeneCountDependencyFunction::FunctionType funcType =
            static_cast<GeneCountDependencyFunction::FunctionType>(m->rateChangeType_[key]);

        // Sample each sub-parameter log-uniformly (equal probability per order of magnitude),
        // falling back to uniform when the range includes zero. Bounds are queried sequentially
        // so coupled constraints are respected (e.g. LINEAR slope depends on the sampled intercept).
        bool isFixed = LikelihoodUtils::isFixedParam(GeneCountSubstitutionModel::eventTypeToString.at(key), m->fixedParams_);
        if (funcType == GeneCountDependencyFunction::FunctionType::IGNORE || isFixed) {
            result[key] = userValues;
            continue;
        }

        GeneCountDependencyFunction* func = compositeParameter::getDependencyFunction(funcType);
        func->setDomainsIfNeeded(m->minState_, m->maxState_);

        std::vector<double> randomValues;
        for (size_t i = 0; i < userValues.size(); ++i) {
            double lower, upper;
            func->getBoundsForInitialParams(i, randomValues, &lower, &upper, m->maxState_);
            double sampled;
            if (lower <= 0) {
                sampled = RandomTools::giveRandomNumberBetweenZeroAndEntry(upper - lower) + lower;
            } else {
                double logLower = std::log(lower);
                double logUpper = std::log(upper);
                double logSampled = RandomTools::giveRandomNumberBetweenZeroAndEntry(logUpper - logLower) + logLower;
                sampled = std::exp(logSampled);
            }
            randomValues.push_back(sampled);
        }
        delete func;
        result[key] = randomValues;
    }

    return result;
}

std::vector<SingleProcessPhyloLikelihood*> LikelihoodUtils::selectTopK(
    const std::vector<SingleProcessPhyloLikelihood*>& candidates, int k)
{
    std::vector<std::pair<double, int>> scores;
    for (int i = 0; i < (int)candidates.size(); ++i) {
        double val = candidates[i]->getValue();
        if (!std::isinf(val))
            scores.push_back({val, i});
    }

    std::sort(scores.begin(), scores.end());

    int actualK = std::min(k, (int)scores.size());
    std::vector<SingleProcessPhyloLikelihood*> result;
    for (int i = 0; i < actualK; ++i)
        result.push_back(candidates[scores[i].second]);

    return result;
}

SingleProcessPhyloLikelihood* LikelihoodUtils::multiStartOptimize(
    ModelParameters* m,
    std::shared_ptr<bpp::PhyloTree> tree,
    std::vector<int> rateChangeType,
    std::map<string, string> constraintedParams,
    std::shared_ptr<DiscreteDistributionInterface> rDist)
{
    const int NUM_STARTS = m->numStarts_;
    const int TOP_K = m->topK_;

    // Create all candidates: 1 user-supplied + 9 random
    std::vector<SingleProcessPhyloLikelihood*> candidates;
    candidates.push_back(createLikelihoodProcess(m, tree, m->paramMap_, rateChangeType, constraintedParams, rDist,{}, m->rootLambda_));
    std::cout << "Start 0 (user) initial likelihood: " << candidates[0]->getValue() << std::endl;

    for (int i = 1; i < NUM_STARTS; ++i) {
        auto randomParams = createRandomRateParams(m);
        candidates.push_back(createLikelihoodProcess(m, tree, randomParams, rateChangeType, constraintedParams, rDist, {}, m->rootLambda_));
        std::cout << "Start " << i << " initial likelihood: " << candidates[i]->getValue() << std::endl;
    }

    // Select top K before optimization
    auto topCandidates = selectTopK(candidates, TOP_K);
    if (topCandidates.empty()) {
        for (auto* c : candidates) deleteLikelihoodProcess(c);
        return nullptr;
    }

    // Delete rejected candidates
    std::set<SingleProcessPhyloLikelihood*> topSet(topCandidates.begin(), topCandidates.end());
    for (auto* c : candidates) {
        if (topSet.find(c) == topSet.end())
            deleteLikelihoodProcess(c);
    }

    // Optimize each surviving candidate independently
    for (auto* c : topCandidates) {
        std::cout << "\nOptimizing candidate with initial likelihood: " << c->getValue() << std::endl;
        optimizeModelParametersOneDimension(c, m, m->optTolerance_, m->optNumIterations_);
    }

    // Select best after optimization
    auto best = selectTopK(topCandidates, 1);

    // Delete non-best candidates
    for (auto* c : topCandidates) {
        if (c != best[0])
            deleteLikelihoodProcess(c);
    }

    std::cout << "Best likelihood after multi-start optimization: " << best[0]->getValue() << std::endl;
    return best[0];
}