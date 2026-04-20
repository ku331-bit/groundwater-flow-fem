/*********************************************************************************
 *  CASE 3: Dirichlet boundary conditions on outer boundary, source term inside
 *          the inner part of the cylinder
 *********************************************************************************/

#ifdef HAVE_CONFIG_H
# include "config.h"
#endif
#include <iostream>
#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/exceptions.hh>
#include <dune/common/parametertreeparser.hh>
#include <dune/common/timer.hh>
#include <dune/geometry/quadraturerules.hh>
#include <dune/grid/uggrid.hh>
#include <dune/grid/io/file/gmshreader.hh>
#include <dune/grid/io/file/vtk/vtkwriter.hh>
#include <dune/istl/bvector.hh>
#include <dune/istl/bcrsmatrix.hh>
#include <dune/istl/io.hh>
#include <dune/istl/solvers.hh>
#include <dune/istl/preconditioners.hh>
#include <dune/istl/operators.hh>

#include "helpers.hh"

int main(int argc, char** argv)
{
  try{
    // initialize MPI
    Dune::MPIHelper& helper = Dune::MPIHelper::instance(argc, argv);

    // Read parameters from ini file
    Dune::ParameterTree ptree;
    Dune::ParameterTreeParser ptreeparser;
    ptreeparser.readINITree("case3.ini",ptree);
    ptreeparser.readOptions(argc, argv, ptree);

    // Load grid from gmsh file
    const int dim = 3; // define the dimension here!
    using Grid = Dune::UGGrid<dim>; // UGGrid can handle simplicial meshes in dim=2,3 
    Dune::GridFactory<Grid> factory;
    auto meshfilename = ptree.get<std::string>("grid.filename");
    Dune::GmshReader<Grid>::read(factory, meshfilename, true, false);
    std::shared_ptr<Grid> gridp(factory.createGrid());

    // refine and get grid view
    auto refinement = ptree.get<int>("grid.refinement");
    std::cout << "Refining grid... " << std::flush;
    gridp->globalRefine(refinement);
    auto gv = gridp->leafGridView(); // get finest grid level
    std::cout << "done. Created grid with " << gv.size(0) << " elements in " << dim << " dimensions" << std::endl;

    // Read problem parameters from ini file
    auto inner_radius = ptree.get<double>("problem.inner_radius");
    auto outer_radius = ptree.get<double>("problem.outer_radius");
    auto height = ptree.get<double>("problem.height");
    auto H0 = ptree.get<double>("problem.H0");
    auto Q = ptree.get<double>("problem.Q");
    const auto pi = Dune::MathematicalConstants<double>::pi();

    // Define some helper functions to identify the different boundary regions. All functions below
    // are supposed to return true or false; the parameter x is the center of a boundary face and the
    // functions determine for the whole face whether or not it is at the given part of the boundary.
    auto isAtTopOrBottom = [&](const auto &x) {
      const auto eps = 1e-8;
      return std::abs(x[2] - 0) < eps or std::abs(x[2] - height) < eps;
    };
    
    auto isAtInnerBoundary = [&](const auto &x) {
      if (isAtTopOrBottom(x)) return false;
      auto r = std::sqrt(x[0]*x[0] + x[1]*x[1]);
      return std::abs(r - inner_radius) < 1;
    };

    auto isAtOuterBoundary = [&](const auto &x) {
      if (isAtTopOrBottom(x)) return false;
      auto r = std::sqrt(x[0]*x[0] + x[1]*x[1]);
      return std::abs(r - outer_radius) < 1;
    };
    
    // TODO: Using the functions above, implement the correct Dirichlet boundary conditions
auto isDirichlet = [&](const auto& x) {
  return isAtOuterBoundary(x);
};

    
    // TODO: Define the source term here. It must be zero outside the "inner" cylinder.
    // Ensure that the integral over the source term equals Q.
auto f = [&](const Dune::FieldVector<double,3>& x) {
  auto r = std::sqrt(x[0]*x[0] + x[1]*x[1]);
  double inner_layer_thickness = 0.1;  
  double r_inner = inner_radius;
  double r_outer_layer = r_inner + inner_layer_thickness;
  
  if (r >= r_inner && r <= r_outer_layer) {
   
    double layer_area = pi * (r_outer_layer*r_outer_layer - r_inner*r_inner);
    double layer_volume = layer_area * height;
    return -Q / layer_volume;  
  }
  else {
    return 0.0;
  }
};
    // TODO: Define the function for Dirichlet boundary conditions. Here we again want to use the
    //       exact analytical solution as Dirichlet data.
auto g = [&](const Dune::FieldVector<double,3>& x) {
  const double r = std::sqrt(x[0]*x[0] + x[1]*x[1]);
  return H0 + Q / (2.0 * pi * height) * std::log(r);
};

    // Define the coefficient for the hydraulic conductivity
    auto k = [&](const auto &x) {
      return 1.;
    };

    // Define basis functions on the reference element
    auto psihat = [dim](int i, const auto& x) {
      if (i==0) {
        double sum=0.0;
        for (auto& v : x) sum += v;
        return 1.0 - sum;
      }
      else return x[i-1];
    };

    // Define gradient of the basis function on the reference element
    auto gradpsihat = [dim](int i) {
      Dune::FieldVector<double, dim> grad(0.0);
      if (i==0)
        for (auto& v : grad) v = -1.0;
      else grad[i-1] = 1.0;
      return grad;
    };

    // Get index information; local to global map
    auto& indexset = gv.indexSet(); // provides a numbering of grid entities
    int n = indexset.size(dim);     // number of degrees of freedom in our system

    // first loop: create sparse matrix & determine Dirichlet degrees of freedom
    Dune::Timer timer;
    timer.reset();
    using MatrixEntry = Dune::FieldMatrix<double, 1, 1>;
    using Matrix = Dune::BCRSMatrix<MatrixEntry>;
    Matrix A(n,n,pow(3, dim), 0.05, Matrix::implicit);
    std::map<std::size_t,Dune::FieldVector<double,dim>> dirichlet_vertices;
    for (const auto& e : elements(gv)) // iterate over all elements in the grid
    {
      // all dofs of this element are coupled
      for (int ihat=0; ihat<dim+1; ihat++)
        for (int jhat=0; jhat<dim+1; jhat++)
          A.entry(indexset.subIndex(e,ihat,dim),indexset.subIndex(e,jhat,dim)) = 0.0;
      
      // check for boundary faces and find Dirchlet dofs and their position
      auto refel = Dune::referenceElement<Grid::ctype,Grid::dimension>(e.geometry().type());
      for (const auto& I : intersections(gv,e))
        if (I.boundary() && isDirichlet(I.geometry().center()))
        {
          auto k = I.indexInInside();
          
          for (int ihat=0; ihat<dim; ihat++)
          {
            auto localvertexnumber = refel.subEntity(k,1,ihat,dim);
            auto i = indexset.subIndex(e,localvertexnumber,dim); // index of a Dirchlet node

            auto x = e.geometry().corner(localvertexnumber);
            dirichlet_vertices[i] = x;
          }
        }
    }
    auto stats = A.compress(); // build internal data structure of sparse matrix
    auto time_setup = timer.elapsed();
    std::cout << "created " << A.N() << "x" << A.M() << " matrix with " << A.nonzeroes() << " nonzero elements" << std::endl;
    int count=0;
    std::cout << "found " << dirichlet_vertices.size() << " Dirichlet degrees of freedom" << std::endl;

    // create right hand side vector
    using VectorEntry = Dune::FieldVector<double,1>;
    using Vector = Dune::BlockVector<VectorEntry>;
    Vector b(n);
    b = 0;

    // assemble loop
    timer.reset();
    Dune::FieldVector<double,dim> center(1.0/(dim+1)); // center of mass in reference element
    Dune::FieldVector<double,dim> Ghat[dim+1]; // gradients of basis functions on reference element
    for (int i=0; i<=dim; i++) Ghat[i] = gradpsihat(i); // can all be precomputed at center 
    for (const auto& e : elements(gv)) // iterate over all elements in the grid
    {      
      // allocate local stiffness matrix and vector
      Dune::FieldMatrix<double,dim+1,dim+1> Alocal;
      Dune::FieldVector<double,dim+1> blocal;

      // collect data
      auto geo = e.geometry();
      Dune::FieldMatrix<double,dim,dim>  jac = geo.jacobianInverseTransposed(center);
      Dune::FieldVector<double,dim> G[dim+1]; // gradients on transformed element
      for (int i=0; i<=dim; i++) jac.mv(Ghat[i],G[i]);
      auto detJ = geo.integrationElement(center); // determinant of transformation

      auto kval = k(geo.center());
      
      // contribution to stiffness matrix with lowest order quadrature
      auto refel = Dune::referenceElement<Grid::ctype,Grid::dimension>(e.geometry().type());
      for (int ihat=0; ihat<dim+1; ihat++)
        for (int jhat=0; jhat<dim+1; jhat++)
          Alocal[ihat][jhat] = kval * (G[jhat] * G[ihat]) * detJ * refel.volume(); // scalar product of transformed gradients
                                                                                     // (we're using a midpoint rule here so refel.volume() is the quadrature weight)

      // contribution to right hand side
      using Quadrature = Dune::QuadratureRules<Grid::ctype,Grid::dimension>;
      const auto& quadrature = Quadrature::rule(geo.type(),4);
      for (int ihat=0; ihat<dim+1; ihat++) blocal[ihat] = 0.0; // zero out for accumulation
      for (const auto& qp : quadrature)
        for (int ihat=0; ihat<dim+1; ihat++)
          blocal[ihat] += f(geo.global(qp.position()))*psihat(ihat,qp.position())*qp.weight()*detJ;

      // accumulate to global stiffness matrix
      for (int ihat=0; ihat<dim+1; ihat++)
        for (int jhat=0; jhat<dim+1; jhat++)
          A[indexset.subIndex(e,ihat,dim)][indexset.subIndex(e,jhat,dim)] += Alocal[ihat][jhat];

      // accumulate to load vector
      for (int ihat=0; ihat<dim+1; ihat++)
        b[indexset.subIndex(e,ihat,dim)] += blocal[ihat];
    }

    // modifications for Dirichlet boundary conditions
    for (auto const& entry : dirichlet_vertices)
      {
        b[entry.first] = g(entry.second);
        for (auto coliter = A[entry.first].begin(); coliter != A[entry.first].end(); ++coliter)
          *coliter = (coliter.index()==entry.first) ? 1.0 : 0.0;
      }
    auto time_assemble = timer.elapsed();

    // now solve the linear system
    timer.reset();
    Dune::MatrixAdapter<Matrix, Vector, Vector> op(A);
    Dune::SeqILU<Matrix, Vector, Vector> prec(A, 1.8);
    const double reduction = 1e-10;
    const int max_iterations = 5000;
    const int verbose = 2;
    Dune::CGSolver<Vector> solver(op, prec, reduction, max_iterations, verbose);
    Dune::InverseOperatorResult result;
    Vector x(n);
    x = 0;
    for (auto const& entry : dirichlet_vertices) 
      x[entry.first] = b[entry.first]; // initialize correctly on Dirichlet boundary
    solver.apply(x, b, result);
    auto time_solve = timer.elapsed();

    // report time
    std::cout << "TIMING" 
              << " setup=" << time_setup
              << " assemble=" << time_assemble
              << " solve=" << time_solve
              << std::endl;

    // TODO: This function can be used to skip certain regions in the computations of the errors.
    //       Modify this function so that the region in the inner cylinder is not included in the
    //       error calculations below.
const auto should_skip = [&](const auto &e) {
  auto center = e.geometry().center();
  auto r = std::sqrt(center[0]*center[0] + center[1]*center[1]);

  return r <= (inner_radius + 0.1);
};

    // TODO: Implement the gradient of the exact solution (that should be implemented in the function g) here
    //       which is needed in the computation of the H1 error.
const auto gradg = [&](const Dune::FieldVector<double,3> &x) {
  const double r = std::sqrt(x[0]*x[0] + x[1]*x[1]);
  if (r < 1e-12) {
    Dune::FieldVector<double, 3> grad;
    grad[0] = grad[1] = grad[2] = 0.0;
    return grad;
  }
  
  const double dgdr = Q / (2.0 * pi * height * r);
  
  Dune::FieldVector<double, 3> grad;
  grad[0] = dgdr * x[0] / r;
  grad[1] = dgdr * x[1] / r;
  grad[2] = 0.0;
  
  return grad;
};
    
    std::cout << "L2 error: " << L2_error(gv, g, x, psihat, should_skip) << std::endl;
    std::cout << "H1 error: " << H1_error(gv, g, gradg, x, psihat, gradpsihat, should_skip) << std::endl;
    
    // output solution
    Dune::VTKWriter<decltype(gv)> vtkwriter(gv, Dune::VTK::conforming); // a class to write vtk files
    vtkwriter.addVertexData(x, "solution"); // append a value for each vertex

    std::vector<double> error(indexset.size(dim), 0);
    std::vector<double> exact(indexset.size(dim), 0);
    for (auto &v : vertices(gv)) {
      auto xc = v.geometry().center();
      auto r = std::sqrt(xc[0]*xc[0] + xc[1]*xc[1]);
      if (r > inner_radius)
        error[indexset.index(v)] = std::abs(x[indexset.index(v)] - g(xc));
      exact[indexset.index(v)] = g(xc);
    }
    vtkwriter.addVertexData(error, "error");
    vtkwriter.addVertexData(exact, "exact");
    
    vtkwriter.write("output_case3"); // write the file

    return 0;
  }
  catch (Dune::Exception &e){
    std::cerr << "Dune reported error: " << e << std::endl;
  }
  catch (...){
    std::cerr << "Unknown exception thrown!" << std::endl;
  }
}
