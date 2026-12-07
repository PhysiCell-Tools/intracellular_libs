Tests of the libSBML and Clp packages, based on the dFBA addon of PhysiCell: `test_omp_sbml.cpp` reads
`Ecoli_core.xml` (the BiGG e_coli_core model) as `dFBAModel::readSBMLModel` does, and `test_omp_clp.cpp`
solves a small linear problem as `dFBAModel::initProblem` and `dFBAModel::optimize` do. Both run once per
cell, in an OpenMP loop.

```
# uncompress the libSBML package, then compile (with whatever version of gcc):
g++ -fopenmp -DLIBSBML_STATIC -I./libsbml/include test_omp_sbml.cpp ./libsbml/lib/libsbml-static.a ./libsbml/lib/libxml2.a ./libsbml/lib/libzlib.a ./libsbml/lib/libbz2.a -o test_omp_sbml

# uncompress the Clp package, then compile (add the -l flags of dependency_libs in lib/libClp.la and lib/libCoinUtils.la):
g++ -fopenmp -I./clp/include test_omp_clp.cpp ./clp/lib/libClp.a ./clp/lib/libCoinUtils.a -lz -o test_omp_clp
```

Try to run (with <num cells> <num threads>):
```
test_omp_sbml 4 2
test_omp_clp 4 2
```

The workflows in `.github/workflows` show the libraries to link on each platform.
