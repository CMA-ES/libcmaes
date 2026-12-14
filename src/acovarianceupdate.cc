/**
 * CMA-ES, Covariance Matrix Adaptation Evolution Strategy
 * Copyright (c) 2014 Inria
 * Author: Emmanuel Benazera <emmanuel.benazera@lri.fr>
 *
 * This file is part of libcmaes.
 *
 * libcmaes is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * libcmaes is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with libcmaes.  If not, see <http://www.gnu.org/licenses/>.
 */

#include <libcmaes/acovarianceupdate.h>
#include <iostream>

namespace libcmaes
{
  namespace
  {
    void mirror_lower(dMat &matrix)
    {
      for (Eigen::Index j = 1; j < matrix.cols(); ++j)
        matrix.col(j).head(j) = matrix.row(j).head(j).transpose();
    }
  }

  template <class TGenoPheno>
  void ACovarianceUpdate::update(const CMAParameters<TGenoPheno> &parameters,
				 Eigen::EigenMultivariateNormal<double> &esolver,
				 CMASolutions &solutions)
  {
    // compute mean, Eq. (2)
    dVec xmean = dVec::Zero(parameters._dim);
    for (int i=0;i<parameters._mu;i++)
      xmean += parameters._weights[i] * (solutions._candidates.at(i).get_x_dvec_ref() - solutions._xmean);
    xmean *= parameters._cm;
    xmean += solutions._xmean;
  
    const double inv_sigma = 1.0 / solutions._sigma;
    const dVec diffxmean = (inv_sigma / parameters._cm) * (xmean - solutions._xmean);
    const auto &eigen = esolver._eigenSolver;
    dVec inverse_roots;
    if (parameters._sep)
      solutions._sepcsqinv = solutions._sepcov.cwiseInverse().cwiseSqrt();
    else
      {
        inverse_roots = eigen.eigenvalues().cwiseSqrt().cwiseInverse();
        if (solutions._updated_eigen)
          {
            const dMat factor = eigen.eigenvectors() * inverse_roots.cwiseSqrt().asDiagonal();
            solutions._csqinv.setZero(parameters._dim, parameters._dim);
            solutions._csqinv.selfadjointView<Eigen::Lower>().rankUpdate(factor);
            mirror_lower(solutions._csqinv);
          }
      }
    
    // update psigma, Eq. (3)
    if (!parameters._sep)
      solutions._psigma = (1.0-parameters._csigma)*solutions._psigma
	+ parameters._fact_ps * solutions._csqinv * diffxmean;
    else solutions._psigma = (1.0-parameters._csigma)*solutions._psigma
	   + parameters._fact_ps * solutions._sepcsqinv.cwiseProduct(diffxmean);
    double norm_ps = solutions._psigma.norm();

    // update pc, Eq. (4-5)
    solutions._hsig = 0;
    double val_for_hsig = sqrt(1.0-pow(1.0-parameters._csigma,2.0*(solutions._niter+1)))*(1.4+2.0/(parameters._dim+1-parameters._fixed_p.size()))*parameters._chi;
    if (norm_ps < val_for_hsig)
      solutions._hsig = 1; //TODO: simplify equation instead.
    solutions._pc = (1.0-parameters._cc) * solutions._pc + solutions._hsig * parameters._fact_pc * diffxmean;
    
    const double minus_limit = parameters._alphaminusmin * (1.0 - parameters._cmu) * (1.0 - parameters._lambdamintarget);
    const double minus_rate = (1.0 - parameters._cmu) * parameters._alphacov / 8.0
      * (parameters._muw / (pow(parameters._dim + 2.0, 1.5) + 2.0 * parameters._muw));
    if (!parameters._sep)
      {
        const dVec weight_roots = inv_sigma * parameters._weights.cwiseSqrt();
        dMat negative(parameters._dim, parameters._mu);
        for (int i = 0; i < parameters._mu; ++i)
          negative.col(i) = weight_roots[i] * (solutions._candidates.at(parameters._lambda - i - 1).get_x_dvec_ref()
                                               - solutions._xmean);
        
        // Whitening in the covariance eigenbasis preserves the Gram spectrum.
        dMat projected = eigen.eigenvectors().transpose() * negative;
        projected.array().colwise() *= inverse_roots.array();
        const Eigen::Index gram_dim = std::min(projected.rows(), projected.cols());
        dMat gram = dMat::Zero(gram_dim, gram_dim);
        if (projected.cols() <= projected.rows())
          gram.selfadjointView<Eigen::Lower>().rankUpdate(projected.transpose());
        else
          gram.selfadjointView<Eigen::Lower>().rankUpdate(projected);
        const Eigen::SelfAdjointEigenSolver<dMat> solver(gram, Eigen::EigenvaluesOnly);
        const double cminus = std::min(minus_limit / solver.eigenvalues().maxCoeff(), minus_rate);
    
        dMat positive(parameters._dim, parameters._mu + 1);
        const double plus_scale = std::sqrt(parameters._cmu + cminus * (1.0 - parameters._alphaminusold));
        for (int i = 0; i < parameters._mu; ++i)
          positive.col(i) = (plus_scale * weight_roots[i]) * (solutions._candidates.at(i).get_x_dvec_ref() - solutions._xmean);
        positive.col(parameters._mu) = std::sqrt(parameters._c1) * solutions._pc;

        solutions._cov.triangularView<Eigen::Lower>() *= 1.0 - parameters._c1 - parameters._cmu + cminus * parameters._alphaminusold;
        auto covariance = solutions._cov.selfadjointView<Eigen::Lower>();
        covariance.rankUpdate(positive);
        covariance.rankUpdate(negative, -cminus);
        mirror_lower(solutions._cov);
      }
    else
      {
        dVec cmuplus = dVec::Zero(parameters._dim);
        dVec cmuminus = dVec::Zero(parameters._dim);
        for (int i = 0; i < parameters._mu; ++i)
          {
            const dVec plus = solutions._candidates.at(i).get_x_dvec_ref() - solutions._xmean;
            const dVec minus = inv_sigma * (solutions._candidates.at(parameters._lambda - i - 1).get_x_dvec_ref() - solutions._xmean);
            cmuplus.array() += parameters._weights[i] * plus.array().square();
            cmuminus.array() += parameters._weights[i] * minus.array().square();
          }
        cmuplus *= inv_sigma * inv_sigma;
        const double cminus = std::min(minus_limit /
          (solutions._sepcsqinv.array().square() * cmuminus.array()).maxCoeff(), minus_rate);
        solutions._sepcov = (1.0 - parameters._c1 - parameters._cmu + cminus * parameters._alphaminusold) * solutions._sepcov
          + parameters._c1 * solutions._pc.array().square().matrix()
          + (parameters._cmu + cminus * (1.0 - parameters._alphaminusold)) * cmuplus - cminus * cmuminus;
      }
    
    // sigma update, Eq. (9)
    if (parameters._tpa < 2)
      solutions._sigma *= std::min(parameters._deltamaxsigma,exp((parameters._csigma / parameters._dsigma) * (norm_ps / parameters._chi - 1.0)));
    else if (solutions._niter > 0)
      solutions._sigma *= std::exp(solutions._tpa_s / parameters._dsigma);
        
    // set mean.
    solutions._xmean_prev = solutions._xmean;
    solutions._xmean = xmean;
  }

  template CMAES_EXPORT void ACovarianceUpdate::update(const CMAParameters<GenoPheno<NoBoundStrategy> >&,Eigen::EigenMultivariateNormal<double>&,CMASolutions&);
  template CMAES_EXPORT void ACovarianceUpdate::update(const CMAParameters<GenoPheno<pwqBoundStrategy> >&,Eigen::EigenMultivariateNormal<double>&,CMASolutions&);
  template CMAES_EXPORT void ACovarianceUpdate::update(const CMAParameters<GenoPheno<NoBoundStrategy,linScalingStrategy> >&,Eigen::EigenMultivariateNormal<double>&,CMASolutions&);
  template CMAES_EXPORT void ACovarianceUpdate::update(const CMAParameters<GenoPheno<pwqBoundStrategy,linScalingStrategy> >&,Eigen::EigenMultivariateNormal<double>&,CMASolutions&);
}
