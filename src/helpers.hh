#pragma once

/* This function computes the L2 error between the given exact solution and a finite element solution.

   Parameters:
   - gv                The grid view on which the finite element solution lives
   - exact_solution    The exact solution that is assumed to be a function that allows point evaluation
   - fe_solution       The finite element solution (usually a Dune::BlockVector<Dune::FieldVector>>)
   - psihat            The P1 basis functions (assumed to be functors that accept the index of the basis
                       function as the first argument and a coordinate within the reference element as
                       the second argument)
   - should_skip       A functor that accepts an element and returns true if the given element should be
                       excluded from the error computation

   Returns:  The L2 error
 */
template <class GridView, class ExactSolution, class FESolution, class BasisFunction, class ShouldSkipElement>
double L2_error(const GridView &gv, const ExactSolution &exact_solution, const FESolution &fe_solution, const BasisFunction &psihat, const ShouldSkipElement &should_skip) {
  auto& indexset = gv.indexSet();
  const auto dim = GridView::dimension;
  
  double error_squared = 0.0;
  
  for (const auto& e : elements(gv)) {
    if (should_skip(e)) continue;
    
    auto geo = e.geometry();
    
    // Use quadrature rule for integration
    using Quadrature = Dune::QuadratureRules<typename GridView::ctype, GridView::dimension>;
    const auto& quadrature = Quadrature::rule(geo.type(), 4);
    
    for (const auto& qp : quadrature) {
      // Global coordinate of quadrature point
      auto global_coord = geo.global(qp.position());
      
      // Exact solution at this point
      auto u_exact = exact_solution(global_coord);
      
      // Finite element solution at this point
      double u_fe = 0.0;
      for (size_t i = 0; i <= dim; i++) {
        auto coeff = fe_solution[indexset.subIndex(e, i, dim)][0];
        u_fe += coeff * psihat(i, qp.position());
      }
      
      // Squared difference
      auto diff = u_exact - u_fe;
      error_squared += diff * diff * qp.weight() * geo.integrationElement(qp.position());
    }
  }
  
  return std::sqrt(error_squared);
}

/* This function computes the H1 error between the given exact solution and a finite element solution.

   Parameters:
   - gv                The grid view on which the finite element solution lives
   - exact_solution    The exact solution that is assumed to be a function that allows point evaluation
   - exact_gradient    The exact solution that is assumed to be a function that allows point evaluation
   - fe_solution       The finite element solution (usually a Dune::BlockVector<Dune::FieldVector<double, 1>>)
   - psihat            The P1 basis functions (assumed to be functors that accept the index of the basis
                       function as the first argument and a coordinate within the reference element as
                       the second argument)
   - gradpsihat        The gradient of the P1 basis functions (a functor that accepts one argument, namely the
                       basis function index because the gradients are constant)
   - should_skip       A functor that accepts an element and returns true if the given element should be
                       excluded from the error computation

   Returns:  The H1 error
 */
template <class GridView, class ExactSolution, class ExactGradient, class FESolution, class BasisFunction, class GradBasisFunction, class ShouldSkipElement>
double H1_error(const GridView &gv, const ExactSolution &exact_solution, const ExactGradient &exact_gradient, const FESolution &fe_solution, const BasisFunction &psihat, const GradBasisFunction &gradpsihat, const ShouldSkipElement &should_skip) {
  auto& indexset = gv.indexSet();
  const auto dim = GridView::dimension;
  
  double error_squared = 0.0;
  
  // Precompute gradients on reference element
  Dune::FieldVector<double,dim> Ghat[dim+1];
  for (int i = 0; i <= dim; i++) {
    Ghat[i] = gradpsihat(i);
  }
  
  for (const auto& e : elements(gv)) {
    if (should_skip(e)) continue;
    
    auto geo = e.geometry();
    
    // Use quadrature rule for integration
    using Quadrature = Dune::QuadratureRules<typename GridView::ctype, GridView::dimension>;
    const auto& quadrature = Quadrature::rule(geo.type(), 4);
    
    for (const auto& qp : quadrature) {
      // Global coordinate of quadrature point
      auto global_coord = geo.global(qp.position());
      
      // Exact solution and gradient at this point
      auto u_exact = exact_solution(global_coord);
      auto grad_u_exact = exact_gradient(global_coord);
      
      // Finite element solution at this point
      double u_fe = 0.0;
      for (size_t i = 0; i <= dim; i++) {
        auto coeff = fe_solution[indexset.subIndex(e, i, dim)][0];
        u_fe += coeff * psihat(i, qp.position());
      }
      
      // Finite element gradient at this point
      Dune::FieldMatrix<double,dim,dim> jac = geo.jacobianInverseTransposed(qp.position());
      Dune::FieldVector<double,dim> G[dim+1]; // gradients on transformed element
      for (int i = 0; i <= dim; i++) {
        jac.mv(Ghat[i], G[i]);
      }
      
      Dune::FieldVector<double,dim> grad_u_fe;
      grad_u_fe = 0.0;
      for (size_t i = 0; i <= dim; i++) {
        auto coeff = fe_solution[indexset.subIndex(e, i, dim)][0];
        grad_u_fe.axpy(coeff, G[i]);
      }
      
      // L2 part: |u_exact - u_fe|^2
      auto u_diff = u_exact - u_fe;
      double l2_part = u_diff * u_diff;
      
      // H1 part: |grad_u_exact - grad_u_fe|^2
      auto grad_diff = grad_u_exact - grad_u_fe;
      double h1_part = grad_diff * grad_diff;
      
      // Add to total error
      error_squared += (l2_part + h1_part) * qp.weight() * geo.integrationElement(qp.position());
    }
  }
  
  return std::sqrt(error_squared);
}

/* This function computes the flux of a finite element solution across a given boundary of the grid.

   Parameters:
   - gv                The grid view on which the finite element solution lives
   - u                 The finite element solution
   - gradpsihat        The gradient of the P1 basis functions (a functor that accepts one argument, namely the
                       basis function index because the gradients are constant)
   - include_boundary  A functor that should accept a global coordinate (which is always the center of a face)
                       and should return true if the given face should be included in the computation of the flux

   Returns: The flux over the given boundary
*/
template <class GridView, class FESolution, class GradPsiHat, class IncludeBoundary>
double flux(const GridView &gv, const FESolution &u, const GradPsiHat &gradpsihat, const IncludeBoundary &include_boundary) {
  auto& indexset = gv.indexSet();
  const auto dim = GridView::dimension;

  double flux_sum = 0;

  Dune::FieldVector<double,dim> Ghat[dim+1]; // gradients of basis functions on reference element
  for (int i=0; i<=dim; i++) Ghat[i] = gradpsihat(i); // can all be precomputed at center 
  
  for (const auto &e : elements(gv)) {
    auto geo = e.geometry();
    
    for (const auto &is : intersections(gv, e)) {
      // Only continue the loop if we're at the boundary...
      if (!is.boundary())
        continue;

      // ... and if we're at the correct boundary (as specified by the callee)
      if (not include_boundary(is.geometry().center()))
        continue;
      
      auto face_geo_type = is.type();
      auto quad_rule = Dune::QuadratureRules<double, dim-1>::rule(face_geo_type, 4);

      for (auto qp : quad_rule) {
        // The quadrature rule is defined for integrating over the face, but we need the
        // coordinates of the quadrature points in local coordinates of the whole element
        auto local = is.geometryInInside().global(qp.position());

        // Compute the gradients of the basis functions on the given elements
        Dune::FieldMatrix<double, dim, dim> jac = geo.jacobianInverseTransposed(local);
        Dune::FieldVector<double, dim> G[dim+1];    // gradients on transformed element
        for (int i=0; i<=dim; i++) jac.mv(Ghat[i], G[i]);

        // Compute the gradient of u on the given element
        Dune::FieldVector<double,dim> gradu;
        gradu = 0;
        for (size_t i=0; i<=dim; i++) {
          auto coeff = u[indexset.subIndex(e, i, dim)][0];
          gradu.axpy(coeff, G[i]);
        }

        // Finally, integrate the gradient of u in normal direction of the current face
        flux_sum += (is.integrationOuterNormal(qp.position()) * gradu) * qp.weight();
      }
    }
  }

  return flux_sum;
}

/* This function computes the area of a triangle spanned by the three given points */
template <typename Vec>
double triangle_area(const Vec& a, const Vec& b, const Vec &c) {
  const auto cross_prod = [](const Vec&x, const Vec &y) {
    return Vec{
      x[1] * y[2] - x[2] * y[1],
      x[2] * y[0] - x[0] * y[2],
      x[0] * y[1] - x[1] * y[0]
    };
  };

  auto AB = b - a;
  auto AC = c - a;
  auto cp = cross_prod(AB, AC);
  return 0.5 * cp.two_norm();
}