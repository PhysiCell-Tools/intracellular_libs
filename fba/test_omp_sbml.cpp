/*

Reads a constraint-based model with libSBML in each cell, the way the dFBA addon of PhysiCell
does (dFBAModel::readSBMLModel): metabolites, reactions with their stoichiometry, flux bounds
and objective from the fbc package.

To compile, try variations on these (link the static libraries of the package, by path):

g++ -fopenmp -DLIBSBML_STATIC -I<path-to-headers> test_omp_sbml.cpp <path-to-lib>/libsbml-static.a <its dependencies> -o test_omp_sbml

then try to run (assumes Ecoli_core.xml exists):
$ test_omp_sbml 1 1

*/

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include <omp.h>

#include <sbml/SBMLTypes.h>
#include <sbml/packages/fbc/common/FbcExtensionTypes.h>

LIBSBML_CPP_NAMESPACE_USE

// Returns true if the model was read as expected
static bool read_model(int icell)
{
    SBMLReader reader;
    SBMLDocument* document = reader.readSBML("Ecoli_core.xml");

    if (document->getNumErrors(LIBSBML_SEV_FATAL) + document->getNumErrors(LIBSBML_SEV_ERROR) > 0) {
        printf("Error while loading SBML file\n");
        document->printErrors();
        delete document;
        return false;
    }

    Model* model = document->getModel();
    ListOfParameters* parameters = model->getListOfParameters();

    int n_metabolites = 0;
    for (unsigned int i = 0; i < model->getNumSpecies(); i++)
        if (!model->getSpecies(i)->getBoundaryCondition())
            n_metabolites++;

    int n_bounds = 0;
    int n_stoichiometries = 0;
    double glucose_lb = NAN;
    for (unsigned int i = 0; i < model->getNumReactions(); i++) {
        Reaction* reaction = model->getReaction(i);
        n_stoichiometries += reaction->getNumReactants() + reaction->getNumProducts();

        FbcReactionPlugin* fbc = static_cast<FbcReactionPlugin*>(reaction->getPlugin("fbc"));
        if (fbc && parameters->get(fbc->getLowerFluxBound()) && parameters->get(fbc->getUpperFluxBound())) {
            n_bounds++;
            if (reaction->getId() == "R_EX_glc__D_e")
                glucose_lb = parameters->get(fbc->getLowerFluxBound())->getValue();
        }
    }

    std::string objective_reaction;
    FbcModelPlugin* mplugin = static_cast<FbcModelPlugin*>(model->getPlugin("fbc"));
    if (mplugin) {
        Objective* objective = mplugin->getObjective(mplugin->getListOfObjectives()->getActiveObjective());
        if (objective && objective->getNumFluxObjectives() == 1)
            objective_reaction = objective->getFluxObjective(0)->getReaction();
    }

    bool ok = model->getId() == "e_coli_core" && n_metabolites == 72 && model->getNumReactions() == 95
        && n_bounds == 95 && n_stoichiometries > 0 && glucose_lb == -10.0
        && objective_reaction == "R_BIOMASS_Ecoli_core_w_GAM";

    #pragma omp critical
    {
        printf("------------  cell %d  ---------------\n", icell);
        printf("Model id = %s\n", model->getId().c_str());
        printf("Number of metabolites = %d\n", n_metabolites);  // 72
        printf("Number of reactions = %u\n", model->getNumReactions());  // 95
        printf("Number of reactions with flux bounds = %d\n", n_bounds);  // 95
        printf("Number of stoichiometric coefficients = %d\n", n_stoichiometries);
        printf("Glucose exchange lower bound = %g\n", glucose_lb);  // -10
        printf("Objective = %s\n", objective_reaction.c_str());  // R_BIOMASS_Ecoli_core_w_GAM
        if (!ok)
            printf("Error: unexpected model content\n");
    }

    delete document;
    return ok;
}

int main(int argc, char* argv[])
{
    if (argc < 3) {
        printf("Provide args:  <num cells> <num threads>\n");
        exit(1);
    }
    // Unbuffered, so that the output shows how far a crashing run went
    setvbuf(stdout, NULL, _IONBF, 0);

    int ncells = atoi(argv[1]);
    printf("------  # of cells = %d\n\n", ncells);
    int nthreads = atoi(argv[2]);
    printf("------  # of threads = %d\n\n", nthreads);

    omp_set_num_threads(nthreads);

    int failures = 0;
    #pragma omp parallel for reduction(+:failures)
    for (int icell = 0; icell < ncells; icell++)
        if (!read_model(icell))
            failures++;

    printf("\n%d cell(s) failed\n", failures);
    return failures == 0 ? 0 : 1;
}
