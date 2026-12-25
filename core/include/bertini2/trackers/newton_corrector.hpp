//
//  newton_corrector.hpp
//  Xcode_b2
//
//  Created by Collins, James B. on 4/27/16.
//  Copyright (c) 2016 West Texas A&M University. All rights reserved.
//

#ifndef BERTINI_NEWTON_CORRECTOR_HPP
#define BERTINI_NEWTON_CORRECTOR_HPP

#include "bertini2/trackers/amp_criteria.hpp"
#include "bertini2/trackers/newton_iteration.hpp"
#include "bertini2/trackers/config.hpp"
#include "bertini2/system/system.hpp"
#include "bertini2/linalg/lu_solver.hpp"
#include "bertini2/linalg/frobenius_norm.hpp"


namespace bertini{
    namespace tracking{
        namespace correct{


            /**
             /class NewtonCorrector

             \brief A command class which performs a newton correction step.

             ## Purpose

             Stores information computed during implementation of the method.


             ## Use
             To perform a correction step, you must instantiate an object and call Correct:

             \code
             NewtonCorrect<Complex,Real> newton(sys)
             success_code = newton.Correct( ... )
             \endcode



             */

            class NewtonCorrector
            {
            public:


                /// \brief Construct a Newton corrector for a system, at the current default precision.
                NewtonCorrector(const System& S) : current_precision_(DefaultPrecision())
                {
                    ChangeSystem(S);
                }







                /**
                 \brief Sets the Newton configuration settings.

                 \param newton_settings A Newton struct holding configuration settings.

                 */

                void Settings(const NewtonConfig& newton_settings)
                {
                    newton_config_ = newton_settings;
                }





                /**
                 \brief Set the working precision, rounding every temporary to it.

                 \param new_precision The new precision.

                 */
                void Precision(unsigned new_precision)
                {
                    bertini::Precision(std::get< Vec<complex_mp> >(f_temp_), new_precision);
                    bertini::Precision(std::get< Vec<complex_mp> >(step_temp_), new_precision);
                    bertini::Precision(std::get< Mat<complex_mp> >(J_temp_), new_precision);
                    // the probe is re-derived from the stored copy, never rounded in place: a drop
                    // in precision would otherwise destroy digits that a later rise cannot restore
                    {
                        auto& probe = std::get< Vec<complex_mp> >(rand_temp_);
                        probe = probe_as_drawn_;
                        bertini::Precision(probe, new_precision);
                    }
                    bertini::Precision(std::get< Vec<complex_mp> >(solve_temp_), new_precision);
                    std::get< linalg::PartialPivLU<complex_mp> >(LU_).Precision(new_precision);

                    current_precision_ = new_precision;
                }


                /// \brief Get the corrector's current working precision.
                unsigned Precision() const
                {
                    return current_precision_;
                }

                /**
                 \brief Change the system(number of total functions) that the predictor uses.

                 \param S New system

                 */
                void ChangeSystem(const System& S)
                {
                    numTotalFunctions_ = static_cast<unsigned>(S.NumTotalFunctions());
                    numVariables_ = static_cast<unsigned>(S.NumVariables());
                    std::get< Mat<complex_dbl> >(J_temp_).resize(numTotalFunctions_, numVariables_);
                    std::get< Mat<complex_mp> >(J_temp_).resize(numTotalFunctions_, numVariables_);
                    std::get< Vec<complex_dbl> >(f_temp_).resize(numTotalFunctions_);
                    std::get< Vec<complex_mp> >(f_temp_).resize(numTotalFunctions_);
                    std::get< Vec<complex_dbl> >(step_temp_).resize(numTotalFunctions_);
                    std::get< Vec<complex_mp> >(step_temp_).resize(numTotalFunctions_);
                    std::get< Vec<complex_dbl> >(solve_temp_).resize(numVariables_);
                    std::get< Vec<complex_mp> >(solve_temp_).resize(numVariables_);
                    std::get< linalg::PartialPivLU<complex_dbl> >(LU_).ChangeSize(numVariables_);
                    std::get< linalg::PartialPivLU<complex_mp> >(LU_).ChangeSize(numVariables_);
                    RefreshRandomDirection();
                }

                /**
                 \brief (Re)draw the random probe direction used to estimate ||J^{-1}|| (the condition
                 number) from this thread's RNG engine.

                 The tracker calls this once at the start of a path track (see Tracker::TrackPath's
                 caller / the per-path reseed point), so the direction is held fixed for the ENTIRE
                 track of that point -- every Newton step and the endgame's sample-circle sub-tracks
                 -- and, given a per-path RNG reseed, is reproducible regardless of how paths were
                 distributed across workers.  It is NOT redrawn per Newton step or per TrackPath, which
                 would both perturb condition estimates and (in the endgame) churn the RNG mid-track.
                 */
                void RefreshRandomDirection()
                {
                    std::get< Vec<complex_dbl> >(rand_temp_) = RandomOfUnits<complex_dbl>(numVariables_);
                    probe_as_drawn_ = RandomOfUnits<complex_mp>(numVariables_);
                    std::get< Vec<complex_mp> >(rand_temp_) = probe_as_drawn_;
                }

                /**
                 \brief The condition-number probe direction as drawn (both precisions), so the tracker
                 can share the SAME per-path probe with the predictor -- making the predictor's and
                 corrector's ||J^{-1}|| estimates use one consistent direction.  The multiprecision
                 half is the stored copy, at the precision it was drawn at, not the working copy the
                 corrector holds at its current precision.  \see RefreshRandomDirection.
                 */
                std::tuple< Vec<complex_dbl>, Vec<complex_mp> > ConditionProbe() const
                {
                    return { std::get< Vec<complex_dbl> >(rand_temp_), probe_as_drawn_ };
                }






                /**
                 \brief Run Newton's method, optionally with adaptive multiple precision.

                 One method replaces the former fixed/AMP/out-param overloads.  When AMP_config is null
                 it is a plain fixed-precision Newton loop (convergence only).  When AMP_config is
                 non-null it additionally fills the step metadata (norm_delta_z, norm_J, norm_J_inverse,
                 condition_number_estimate) and enforces AMP criteria B and C, returning
                 HigherPrecisionNecessary on violation.

                 \param[out] next_space The computed next space point.
                 \param[out] meta Step metadata (corrector fields; only filled in the AMP path).
                 \param S The system we are tracking on.
                 \param current_space The base point for newton correcting.
                 \param current_time The current time value.
                 \param tracking_tolerance Iterate until the step is shorter than this.
                 \param min_num_newton_iterations Take at least this many steps (>= 1).
                 \param max_num_newton_iterations The maximum number of iterations.
                 \param AMP_config Adaptive-precision settings, or nullptr for fixed precision.
                 */
                template <typename ComplexT>
                SuccessCode Correct(Vec<ComplexT> & next_space,
                                       StepMetadata & meta,
                                       System const& S,
                                       Vec<ComplexT> const& current_space,
                                       ComplexT const& current_time,
                                       NumErrorT const& tracking_tolerance,
                                       unsigned min_num_newton_iterations,
                                       unsigned max_num_newton_iterations,
                                       AdaptiveMultiplePrecisionConfig const* AMP_config = nullptr)
                {
                    #ifndef BERTINI_DISABLE_ASSERTS
                    assert(max_num_newton_iterations >= min_num_newton_iterations && "max number newton iterations must be at least the min.");
                    #endif

                    Vec<ComplexT>& step_ref = std::get< Vec<ComplexT> >(step_temp_);

                    next_space = current_space;
                    auto const compute_step = [&](Vec<ComplexT>& step, Vec<ComplexT> const& x)
                    {
                        S.SetAndReset<ComplexT>(x, current_time);
                        return SquareNewtonStep(step, std::get< Vec<ComplexT> >(f_temp_),
                                                std::get< Mat<ComplexT> >(J_temp_),
                                                std::get< linalg::PartialPivLU<ComplexT> >(LU_), S);
                    };

                    // No AMP configuration (fixed precision, and refinement at a fixed time): a
                    // convergence-only loop, no Jacobian norms / probe / criteria.  The step's size
                    // is kept, since it is the one norm already computed and callers report it.
                    if (AMP_config == nullptr)
                        return IterateNewton(next_space, step_ref, max_num_newton_iterations, compute_step,
                            [&](unsigned ii, Vec<ComplexT> const& step, Vec<ComplexT> const&) -> std::optional<SuccessCode>
                            {
                                meta.norm_delta_z = NumErrorT(step.template lpNorm<Eigen::Infinity>());
                                if ( (meta.norm_delta_z < tracking_tolerance) && (ii >= (min_num_newton_iterations-1)) )
                                    return SuccessCode::Success;
                                return std::nullopt;
                            });

                    // Adaptive precision: fill metadata + enforce AMP criteria B and C.
                    return IterateNewton(next_space, step_ref, max_num_newton_iterations, compute_step,
                        [&](unsigned ii, Vec<ComplexT> const& step, Vec<ComplexT> const& x) -> std::optional<SuccessCode>
                        {
                            meta.norm_delta_z = NumErrorT(step.template lpNorm<Eigen::Infinity>());
                            linalg::FrobeniusNorm<ComplexT>& norm_ref = std::get< linalg::FrobeniusNorm<ComplexT> >(norm_);
                            meta.norm_J = norm_ref(std::get< Mat<ComplexT> >(J_temp_));
                            {
                                // Reuse the FIXED probe vector generated once at setup (do NOT regenerate
                                // per call): a fresh random probe direction every Newton step occasionally
                                // produced an inflated ||J^{-1}|| estimate -> spurious HigherPrecisionNecessary
                                // -> precision escalation/grind.  A single fixed direction also makes the
                                // condition estimates comparable across steps and keeps tracking deterministic.
                                Vec<ComplexT>& rand_ref = std::get< Vec<ComplexT> >(rand_temp_);
                                Vec<ComplexT>& solve_ref = std::get< Vec<ComplexT> >(solve_temp_);
                                // reuse the step's factorization
                                std::get< linalg::PartialPivLU<ComplexT> >(LU_).Solve(rand_ref, solve_ref);
                                meta.norm_J_inverse = norm_ref(solve_ref);
                            }
                            meta.condition_number_estimate = NumErrorT(meta.norm_J*meta.norm_J_inverse);

                            if ( (meta.norm_delta_z < tracking_tolerance) && (ii >= (min_num_newton_iterations-1)) )
                                return SuccessCode::Success;

                            if (!amp::CriterionB<ComplexT>(meta.norm_J, meta.norm_J_inverse, max_num_newton_iterations - ii, tracking_tolerance, meta.norm_delta_z, *AMP_config))
                                return SuccessCode::HigherPrecisionNecessary;

                            if (!amp::CriterionC<ComplexT>(meta.norm_J_inverse, x, tracking_tolerance, *AMP_config))
                                return SuccessCode::HigherPrecisionNecessary;
                            return std::nullopt;
                        });
                }


            private:

                ///////////////////////////
                //
                // Private Data Members
                //
                ////////////////////

                unsigned numTotalFunctions_; // Number of total functions for the current system
                unsigned numVariables_;  // Number of variables for the current system

                std::tuple< Vec<complex_dbl>, Vec<complex_mp> > f_temp_;
                std::tuple< Vec<complex_dbl>, Vec<complex_mp> > step_temp_;
                std::tuple< Mat<complex_dbl>, Mat<complex_mp> > J_temp_;
                std::tuple< Vec<complex_dbl>, Vec<complex_mp> > rand_temp_;  // reused scratch: random RHS for norm_J_inverse
                Vec<complex_mp> probe_as_drawn_;  ///< the probe direction at the precision it was drawn at; rand_temp_'s multiprecision half is this at the working precision
                std::tuple< Vec<complex_dbl>, Vec<complex_mp> > solve_temp_; // reused scratch: LU solve result

                std::tuple< linalg::PartialPivLU<complex_dbl>, linalg::PartialPivLU<complex_mp> > LU_;
                mutable std::tuple< linalg::FrobeniusNorm<complex_dbl>, linalg::FrobeniusNorm<complex_mp> > norm_; ///< Takes the norms of J and of the probe solve.

                unsigned current_precision_;

                NewtonConfig newton_config_; // Hold the settings of the Newton iteration


            }; //re: class NewtonCorrector

        } //re: namespace correct
    }// re: namespace tracking
}// re: namespace bertini

#endif
