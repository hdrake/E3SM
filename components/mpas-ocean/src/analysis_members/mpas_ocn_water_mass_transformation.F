! Copyright (c) 2013,  Los Alamos National Security, LLC (LANS)
! and the University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.io/license.html
!
!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
!
!  ocn_water_mass_transformation
!
!> \brief MPAS ocean analysis mode member: water_mass_transformation
!> \author Henri Drake
!> \date   December 2026
!> \details
!>  Water mass transformation budgets in temperature, salinity and
!>  sigma2 classes, from the active tracer budget terms.  For tracer lam
!>  and bin b, summed over the global ocean and averaged over the output
!>  interval,
!>
!>     census = processes + mass source + remainder
!>
!>  census       rate of change of the sum of m*<clip(lam,b) - ref_b>, with
!>               m the layer mass and ref_b the lower edge of the bin
!>               (upper edge for the open-ended first bin)
!>  process p    sum of m*<q_p where lam is in b>, with q_p the rate of
!>               change of lam due to p
!>  mass source  the census formula applied to the water added by surface
!>               fluxes and frazil
!>  remainder    numerical mixing and time step error
!>
!>  Redi isopycnal mixing is split by the model: its vertical (K33) term is
!>  solved with vertical mixing and so is in VertMix, the rest is in HorMix.
!>  VertMixRedi is that part of VertMix (not a further process), so
!>
!>     isopycnal mixing = HorMix + VertMixRedi   (without del2 or del4
!>                                                mixing of tracers)
!>     diapycnal mixing = VertMix - VertMixRedi + NonLocal
!>
!>  < > is the mean over a layer.  By default lam and all q_p vary
!>  linearly inside a layer, with slopes from the same linear operator.
!>  It keeps layer means, and its weights (restingThickness) are fixed in
!>  time, so binned tendencies are the rate of change of the census.  For
!>  the same reason the slopes are not limited.
!>
!>  Optionally (config_AM_waterMassTransformation_gridded_*) the same budget
!>  is also kept for every cell, and the mass and census carried through
!>  every edge by horizontal advection, binned, so that budgets of any set of
!>  cells can be formed afterwards:
!>
!>     census = processes + mass source - census carried out + remainder
!>
!>  On an edge the tracer of a layer varies as in the upwind cell, shifted so
!>  that its mean is the value the advection scheme carried.  Heat, salt and
!>  mass carried through each edge are then those of the model.
!
!-----------------------------------------------------------------------

module ocn_water_mass_transformation

   use mpas_derived_types
   use mpas_pool_routines
   use mpas_dmpar
   use mpas_timekeeping
   use mpas_stream_manager
   use mpas_log
   use mpas_timer

   use ocn_constants
   use ocn_config
   use ocn_mesh
   use ocn_diagnostics_variables
   use ocn_equation_of_state_linear
   use ocn_equation_of_state_jm
   use ocn_equation_of_state_wright
!$ use omp_lib

   implicit none
   private
   save

   !--------------------------------------------------------------------
   !
   ! Public member functions
   !
   !--------------------------------------------------------------------

   public :: ocn_init_water_mass_transformation, &
             ocn_precompute_water_mass_transformation, &
             ocn_compute_water_mass_transformation, &
             ocn_restart_water_mass_transformation, &
             ocn_finalize_water_mass_transformation

   !--------------------------------------------------------------------
   !
   ! Private module variables
   !
   !--------------------------------------------------------------------

   ! tracers that define the classes
   integer, parameter :: nClasses = 3, iTemp = 1, iSalt = 2, iSigma2 = 3
   character (len=11), parameter :: className(nClasses) = &
      (/ 'Temperature', 'Salinity   ', 'Sigma2     ' /)

   ! binned sums (nWmtSums in the Registry)
   integer, parameter :: nSums = 14, &
      sMass = 1,        &! mass
      sMassTracer = 2,  &! mass * tracer
      sSource = 3,      &! mass source
      sSourceTracer = 4,&! mass source * tracer
      sProcess = 4       ! processes follow, in the order below

   integer, parameter :: nProcesses = 10, &
      pHorAdv = 1, pVertAdv = 2, pHorMix = 3, pVertMix = 4, pNonLocal = 5, &
      pSurface = 6, pUndiluted = 7, pShortWave = 8, pFrazil = 9, &
      pVertMixRedi = 10  ! the part of pVertMix due to Redi isopycnal mixing

   ! output terms: the processes, then these
   integer, parameter :: nTerms = 13, tSource = 11, tCensus = 12, tRemainder = 13
   character (len=20), parameter :: termName(nTerms) = &
      (/ 'HorAdvection        ', 'VertAdvection       ', 'HorMix              ', &
         'VertMix             ', 'NonLocal            ', 'SurfaceFlux         ', &
         'SurfaceFluxUndiluted', 'ShortWave           ', 'Frazil              ', &
         'VertMixRedi         ', 'MassSource          ', 'Census              ', &
         'Remainder           ' /)

   ! the processes that change water masses, whose sum enters the remainder
   ! binned sums on edges (nWmtEdgeSums in the Registry)
   integer, parameter :: nEdgeSums = 2, eMass = 1, eMassTracer = 2

   integer, parameter :: nPhysical = 6
   integer, parameter :: physical(nPhysical) = &
      (/ pHorMix, pVertMix, pNonLocal, pSurface, pShortWave, pFrazil /)

   ! pressure to which sigma2 is referenced
   real (kind=RKIND), parameter :: sigma2PressureBar = 200.0_RKIND

   logical :: classOn(nClasses)       ! budgets to compute
   logical :: griddedOn(nClasses)     ! budgets of every cell and edge too
   integer :: nBins(nClasses)         ! number of finite bins
   integer :: bufferStart(nClasses+1) ! first element of each class in buffers
   logical :: linearProfile           ! linear profiles, or layer means
   logical :: nonLocalOn, thickFluxOn, subglacialOn

!***********************************************************************

contains

!***********************************************************************
!
!  routine ocn_init_water_mass_transformation
!
!> \brief   Initialize MPAS-Ocean analysis member
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  Checks that every process that changes temperature, salinity or layer
!>  thickness has a budget term, and sets the bin edges.
!
!-----------------------------------------------------------------------

   subroutine ocn_init_water_mass_transformation(domain, err)!{{{

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: err !< Output: error flag

      type (mpas_pool_type), pointer :: amPool
      real (kind=RKIND), dimension(:), pointer :: edges
      real (kind=RKIND), pointer :: seconds
      logical :: restarted
      integer :: iClass

      err = 0

      if (.not. config_compute_active_tracer_budgets) &
         call stop_run('config_compute_active_tracer_budgets = .true.')
      if (config_AM_waterMassTransformation_compute_interval /= 'dt') &
         call stop_run("config_AM_waterMassTransformation_compute_interval = 'dt'")
      if (config_AM_waterMassTransformation_output_stream == 'none') &
         call stop_run('an output stream')
      if (config_AM_waterMassTransformation_compute_on_startup .or. &
          config_AM_waterMassTransformation_write_on_startup) &
         call stop_run('compute_on_startup = .false. and write_on_startup = .false.')

      ! processes without a budget term would appear as numerical mixing
      if (config_use_activeTracers_interior_restoring) &
         call stop_run('config_use_activeTracers_interior_restoring = .false., because interior ' // &
                       'restoring has no tracer budget term')
      if (config_use_activeTracers_exponential_decay .or. config_use_activeTracers_idealAge_forcing .or. &
          config_use_activeTracers_ttd_forcing) &
         call stop_run('no exponential decay, ideal age or TTD forcing of active tracers')
      if (config_use_tidal_forcing) &
         call stop_run('config_use_tidal_forcing = .false., because it changes layer thickness directly')
      ! remapping changes h and tracers after the budget terms are normalized
      if (trim(config_vert_advection_method) /= 'flux-form') &
         call stop_run("config_vert_advection_method = 'flux-form'")

      ! The only integrators tested.  'split_implicit' also fills the budget
      ! terms; RK4 and the local time-stepping schemes do not.
      select case (trim(config_time_integrator))
      case ('split_explicit', 'split_explicit_ab2')
      case default
         call stop_run("config_time_integrator = 'split_explicit' or 'split_explicit_ab2'")
      end select

      if (.not. MPAS_stream_mgr_stream_exists(domain % streamManager, &
                                              config_AM_waterMassTransformation_output_stream)) &
         call stop_run('an existing output stream, not '//trim(config_AM_waterMassTransformation_output_stream))

      select case (trim(config_AM_waterMassTransformation_binning))
      case ('plm')
         linearProfile = .true.
      case ('layer_mean')
         linearProfile = .false.
      case default
         call stop_run("config_AM_waterMassTransformation_binning = 'plm' or 'layer_mean'")
      end select

      classOn(iTemp)   = config_AM_waterMassTransformation_temperature
      classOn(iSalt)   = config_AM_waterMassTransformation_salinity
      classOn(iSigma2) = config_AM_waterMassTransformation_sigma2
#ifdef MPAS_OPENACC
      if (classOn(iSigma2)) call stop_run('config_AM_waterMassTransformation_sigma2 = .false. in OpenACC builds')
#endif
      griddedOn(iTemp)   = classOn(iTemp)   .and. config_AM_waterMassTransformation_gridded_temperature
      griddedOn(iSalt)   = classOn(iSalt)   .and. config_AM_waterMassTransformation_gridded_salinity
      griddedOn(iSigma2) = classOn(iSigma2) .and. config_AM_waterMassTransformation_gridded_sigma2
      ! only the monotonic scheme keeps the tracer carried through each edge
      if (any(griddedOn) .and. trim(config_flux_limiter) /= 'monotonic') &
         call stop_run("config_flux_limiter = 'monotonic' for gridded output")

      nonLocalOn   = config_use_cvmix_kpp .and. .not. config_cvmix_kpp_nonlocal_with_implicit_mix
      thickFluxOn  = .not. config_disable_thick_sflux
      subglacialOn = trim(config_subglacial_runoff_mode) == 'data'

      nBins(iTemp)   = config_AM_waterMassTransformation_nTemperatureBins
      nBins(iSalt)   = config_AM_waterMassTransformation_nSalinityBins
      nBins(iSigma2) = config_AM_waterMassTransformation_nSigma2Bins
      if (any(nBins < 1)) call stop_run('at least one bin')
      bufferStart(1) = 1
      do iClass = 1, nClasses
         bufferStart(iClass+1) = bufferStart(iClass) + nSums * (nBins(iClass) + 2)
      end do

      call mpas_pool_get_subpool(domain % blocklist % structs, 'waterMassTransformationAM', amPool)

      ! The restart stream is read before this.  wmtIntervalSeconds is
      ! negative unless a restart of this member was read.
      call mpas_pool_get_array(amPool, 'wmtIntervalSeconds', seconds)
      restarted = seconds >= 0.0_RKIND
      if (config_do_restart .and. .not. restarted) &
         call mpas_log_write('Analysis member waterMassTransformation: no restart of this member ' // &
                             'was read; its budgets start at the first time step.', MPAS_LOG_WARN)

      call mpas_pool_get_array(amPool, 'wmtTemperatureEdges', edges)
      call set_edges(domain % dminfo, className(iTemp), restarted, &
                     config_AM_waterMassTransformation_edges_file_Temperature, &
                     config_AM_waterMassTransformation_minTemperature, &
                     config_AM_waterMassTransformation_maxTemperature, edges)
      call mpas_pool_get_array(amPool, 'wmtSalinityEdges', edges)
      call set_edges(domain % dminfo, className(iSalt), restarted, &
                     config_AM_waterMassTransformation_edges_file_Salinity, &
                     config_AM_waterMassTransformation_minSalinity, &
                     config_AM_waterMassTransformation_maxSalinity, edges)
      call mpas_pool_get_array(amPool, 'wmtSigma2Edges', edges)
      call set_edges(domain % dminfo, className(iSigma2), restarted, &
                     config_AM_waterMassTransformation_edges_file_Sigma2, &
                     config_AM_waterMassTransformation_minSigma2, &
                     config_AM_waterMassTransformation_maxSigma2, edges)

   end subroutine ocn_init_water_mass_transformation!}}}

!***********************************************************************
!
!  routine ocn_precompute_water_mass_transformation
!
!> \brief   Start a new averaging interval, if one is due
!> \author  Henri Drake
!> \date    December 2026
!
!-----------------------------------------------------------------------

   subroutine ocn_precompute_water_mass_transformation(domain, timeLevel, err)!{{{

      type (domain_type), intent(inout) :: domain
      integer, intent(in) :: timeLevel
      integer, intent(out) :: err !< Output: error flag

      type (mpas_pool_type), pointer :: amPool
      integer, pointer :: newInterval
      real (kind=RKIND), pointer :: seconds
      real (kind=RKIND), dimension(:), pointer :: edges
      real (kind=RKIND), dimension(:,:), pointer :: censusStart
      real (kind=RKIND), dimension(:,:,:), pointer :: sums
      real (kind=RKIND), dimension(:), allocatable :: step
      integer :: iClass

      err = 0

      call mpas_pool_get_subpool(domain % blocklist % structs, 'waterMassTransformationAM', amPool)
      call mpas_pool_get_array(amPool, 'wmtNewInterval', newInterval)
      if (newInterval /= 1) return

      call mpas_pool_get_array(amPool, 'wmtIntervalSeconds', seconds)
      seconds = 0.0_RKIND

      do iClass = 1, nClasses
         if (.not. griddedOn(iClass)) cycle
         call mpas_pool_get_array(amPool, 'wmt'//trim(className(iClass))//'CellSums', sums)
         sums(:,:,:) = 0.0_RKIND
         call mpas_pool_get_array(amPool, 'wmt'//trim(className(iClass))//'EdgeSums', sums)
         sums(:,:,:) = 0.0_RKIND
      end do

      ! also sets the census of each cell at the start
      allocate(step(bufferStart(nClasses+1) - 1))
      call bin_step(domain, timeLevel, .false., 0.0_RKIND, 1, step)

      do iClass = 1, nClasses
         call mpas_pool_get_array(amPool, 'wmt'//trim(className(iClass))//'Sums', sums)
         sums(:,:,:) = 0.0_RKIND
         if (.not. classOn(iClass)) cycle
         call mpas_pool_get_array(amPool, 'wmt'//trim(className(iClass))//'Edges', edges)
         call mpas_pool_get_array(amPool, 'wmt'//trim(className(iClass))//'CensusStart', censusStart)
         call census(nSums, nBins(iClass), edges, step(bufferStart(iClass)), sMass, sMassTracer, censusStart(:,1))
      end do
      deallocate(step)

      newInterval = 0

   end subroutine ocn_precompute_water_mass_transformation!}}}

!***********************************************************************
!
!  routine ocn_compute_water_mass_transformation
!
!> \brief   Compute MPAS-Ocean analysis member
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  Adds the time step just taken to the interval.  If output is due,
!>  computes the interval means and ends the interval.
!
!-----------------------------------------------------------------------

   subroutine ocn_compute_water_mass_transformation(domain, timeLevel, err)!{{{

      type (domain_type), intent(inout) :: domain
      integer, intent(in) :: timeLevel
      integer, intent(out) :: err !< Output: error flag

      type (mpas_pool_type), pointer :: amPool
      type (mpas_timeinterval_type) :: timeStep
      integer, pointer :: newInterval, indexTerm
      real (kind=RKIND), pointer :: seconds
      real (kind=RKIND), dimension(:), pointer :: edges
      real (kind=RKIND), dimension(:,:), pointer :: censusStart, censusEnd, mass
      real (kind=RKIND), dimension(:,:,:), pointer :: sums, terms
      real (kind=RKIND), dimension(:), allocatable :: step
      real (kind=RKIND), dimension(:,:), allocatable :: mean
      real (kind=RKIND) :: dt
      integer :: iClass, iBin, iSum, iTerm, n
      character (len=StrKIND) :: prefix
      logical :: outputDue

      err = 0

      call mpas_pool_get_subpool(domain % blocklist % structs, 'waterMassTransformationAM', amPool)
      call mpas_pool_get_array(amPool, 'wmtNewInterval', newInterval)
      call mpas_pool_get_array(amPool, 'wmtIntervalSeconds', seconds)

      timeStep = mpas_get_clock_timestep(domain % clock, err)
      if (err /= 0) call stop_run('the time step from the clock')
      call mpas_get_timeInterval(timeStep, dt=dt)

      outputDue = mpas_stream_mgr_ringing_alarms(domain % streamManager, &
                     streamID=config_AM_waterMassTransformation_output_stream, &
                     direction=MPAS_STREAM_OUTPUT, ierr=err)
      if (err /= 0) call stop_run('the alarm of its output stream')
      seconds = seconds + dt

      ! also adds the step to the sums of each cell and edge, and at the end
      ! of the interval sets the census of each cell at the end
      allocate(step(bufferStart(nClasses+1) - 1))
      if (outputDue) then
         call bin_step(domain, timeLevel, .true., dt, 2, step)
      else
         call bin_step(domain, timeLevel, .true., dt, 0, step)
      end if

      do iClass = 1, nClasses
         if (.not. classOn(iClass)) cycle
         prefix = 'wmt'//trim(className(iClass))
         call mpas_pool_get_array(amPool, trim(prefix)//'Sums', sums)

         n = bufferStart(iClass)
         do iBin = 1, nBins(iClass) + 2
            do iSum = 1, nSums
               sums(iSum,iBin,1) = sums(iSum,iBin,1) + dt * step(n)
               n = n + 1
            end do
         end do

         if (.not. outputDue) cycle

         call mpas_pool_get_array(amPool, trim(prefix)//'Edges', edges)
         call mpas_pool_get_array(amPool, trim(prefix)//'CensusStart', censusStart)
         call mpas_pool_get_array(amPool, trim(prefix)//'CensusEnd', censusEnd)
         call mpas_pool_get_array(amPool, trim(prefix)//'Mass', mass)
         call mpas_pool_get_array(amPool, trim(prefix)//'Terms', terms)

         ! this step ended at the end of the interval
         call census(nSums, nBins(iClass), edges, step(bufferStart(iClass)), sMass, sMassTracer, censusEnd(:,1))
         mass(:,1) = sums(sMass,:,1) / seconds

         allocate(mean(nBins(iClass) + 2, nTerms))
         do iTerm = 1, nProcesses
            mean(:,iTerm) = sums(sProcess+iTerm,:,1) / seconds
         end do
         call census(nSums, nBins(iClass), edges, sums(:,:,1), sSource, sSourceTracer, mean(:,tSource))
         mean(:,tSource) = mean(:,tSource) / seconds
         mean(:,tCensus) = (censusEnd(:,1) - censusStart(:,1)) / seconds
         mean(:,tRemainder) = mean(:,tCensus) - mean(:,tSource)
         do iTerm = 1, nPhysical
            mean(:,tRemainder) = mean(:,tRemainder) - mean(:,physical(iTerm))
         end do
         do iTerm = 1, nTerms
            call mpas_pool_get_dimension(amPool, 'index_'//trim(prefix)//trim(termName(iTerm)), indexTerm)
            terms(indexTerm,:,1) = mean(:,iTerm)
         end do
         deallocate(mean)

         if (griddedOn(iClass)) call gridded_means(amPool, iClass, seconds)
      end do
      deallocate(step)

      if (outputDue) newInterval = 1

   end subroutine ocn_compute_water_mass_transformation!}}}

!***********************************************************************
!
!  routine ocn_restart_water_mass_transformation
!
!> \brief   Save restart for MPAS-Ocean analysis member
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  Nothing to do: the restart variables are complete after every step.
!
!-----------------------------------------------------------------------

   subroutine ocn_restart_water_mass_transformation(domain, err)!{{{

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: err !< Output: error flag

      err = 0

   end subroutine ocn_restart_water_mass_transformation!}}}

!***********************************************************************
!
!  routine ocn_finalize_water_mass_transformation
!
!> \brief   Finalize MPAS-Ocean analysis member
!> \author  Henri Drake
!> \date    December 2026
!
!-----------------------------------------------------------------------

   subroutine ocn_finalize_water_mass_transformation(domain, err)!{{{

      type (domain_type), intent(inout) :: domain
      integer, intent(out) :: err !< Output: error flag

      err = 0

   end subroutine ocn_finalize_water_mass_transformation!}}}

!***********************************************************************
!
!  routine bin_step
!
!> \brief   Bin the state, and optionally the budget terms, of one step
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  Returns sums over all ranks, as (nSums, nBins+2) for each class in turn.
!>  MPAS-Ocean stores budget tendencies per unit of end-of-step thickness,
!>  so the state must be the one at the end of the step.
!
!-----------------------------------------------------------------------

   subroutine bin_step(domain, timeLevel, withTendencies, dtSum, cellCensus, step)!{{{

      type (domain_type), intent(inout) :: domain
      integer, intent(in) :: timeLevel
      logical, intent(in) :: withTendencies
      real (kind=RKIND), intent(in) :: dtSum  !< Input: weight of the step in the cell and edge sums
      integer, intent(in) :: cellCensus       !< Input: census of each cell: 0 none, 1 start, 2 end
      real (kind=RKIND), dimension(:), intent(out) :: step

      type (mpas_pool_type), pointer :: amPool, statePool, tracersPool, forcingPool, verticalMeshPool
      real (kind=RKIND), dimension(:,:,:), pointer :: activeTracers
      real (kind=RKIND), dimension(:,:), pointer :: layerThickness, restingThickness, &
         fractionAbsorbed, fractionAbsorbedRunoff, fractionAbsorbedSubglacialRunoff, &
         frazilThickness, frazilTemperature, frazilSalinity
      real (kind=RKIND), dimension(:), pointer :: surfaceThicknessFlux, surfaceThicknessFluxRunoff, &
         surfaceThicknessFluxSubglacialRunoff, edgesT, edgesS, edges2
      integer, pointer :: indexT, indexS
      real (kind=RKIND), dimension(:,:,:), pointer :: cellSumsT, cellSumsS, cellSums2, &
         edgeSumsT, edgeSumsS, edgeSums2
      real (kind=RKIND), dimension(:,:), pointer :: cellCensusT, cellCensusS, cellCensus2
      real (kind=RKIND), dimension(:,:), allocatable :: colT, colS, col2

      real (kind=RKIND), dimension(:,:), allocatable :: sigma2, dRhodT, dRhodS
      real (kind=RKIND), dimension(:), allocatable :: local
      real (kind=RKIND), dimension(:,:), allocatable :: perThread
      real (kind=RKIND), dimension(nVertLevels) :: mass, source, frazil
      real (kind=RKIND), dimension(nProcesses,nVertLevels) :: qT, qS, q2
      real (kind=RKIND) :: invH
      logical :: frazilOn
      integer :: iCell, k, kMin, kMax, nBuffer, nProc, nThreads, iThread, nSigma2, binLow, binHigh
      logical :: edgesDue

      nBuffer = bufferStart(nClasses+1) - 1
      nProc = 0
      if (withTendencies) nProc = nProcesses
      frazilOn = config_use_frazil_ice_formation

      call mpas_pool_get_subpool(domain % blocklist % structs, 'waterMassTransformationAM', amPool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'state', statePool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'forcing', forcingPool)
      call mpas_pool_get_subpool(domain % blocklist % structs, 'verticalMesh', verticalMeshPool)
      call mpas_pool_get_subpool(statePool, 'tracers', tracersPool)

      call mpas_pool_get_array(amPool, 'wmtTemperatureEdges', edgesT)
      call mpas_pool_get_array(amPool, 'wmtSalinityEdges', edgesS)
      call mpas_pool_get_array(amPool, 'wmtSigma2Edges', edges2)
      call mpas_pool_get_array(statePool, 'layerThickness', layerThickness, timeLevel)
      call mpas_pool_get_array(tracersPool, 'activeTracers', activeTracers, timeLevel)
      call mpas_pool_get_dimension(tracersPool, 'index_temperature', indexT)
      call mpas_pool_get_dimension(tracersPool, 'index_salinity', indexS)
      call mpas_pool_get_array(verticalMeshPool, 'restingThickness', restingThickness)

      if (withTendencies) then
         call mpas_pool_get_array(forcingPool, 'surfaceThicknessFlux', surfaceThicknessFlux)
         call mpas_pool_get_array(forcingPool, 'surfaceThicknessFluxRunoff', surfaceThicknessFluxRunoff)
         call mpas_pool_get_array(forcingPool, 'fractionAbsorbed', fractionAbsorbed)
         call mpas_pool_get_array(forcingPool, 'fractionAbsorbedRunoff', fractionAbsorbedRunoff)
         if (subglacialOn) then
            call mpas_pool_get_array(forcingPool, 'surfaceThicknessFluxSubglacialRunoff', &
                                     surfaceThicknessFluxSubglacialRunoff)
            call mpas_pool_get_array(forcingPool, 'fractionAbsorbedSubglacialRunoff', &
                                     fractionAbsorbedSubglacialRunoff)
         end if
         if (frazilOn) then
            call mpas_pool_get_array(forcingPool, 'frazilLayerThicknessTendency', frazilThickness)
            call mpas_pool_get_array(forcingPool, 'frazilTemperatureTendency', frazilTemperature)
            call mpas_pool_get_array(forcingPool, 'frazilSalinityTendency', frazilSalinity)
         end if
      end if

      nullify(cellSumsT, cellSumsS, cellSums2, edgeSumsT, edgeSumsS, edgeSums2, &
              cellCensusT, cellCensusS, cellCensus2)
      ! binned transports through edges are added with the tendencies
      edgesDue = withTendencies .and. any(griddedOn)
      if (griddedOn(iTemp)) call get_gridded(amPool, iTemp, cellCensus, cellSumsT, cellCensusT, edgeSumsT)
      if (griddedOn(iSalt)) call get_gridded(amPool, iSalt, cellCensus, cellSumsS, cellCensusS, edgeSumsS)
      if (griddedOn(iSigma2)) call get_gridded(amPool, iSigma2, cellCensus, cellSums2, cellCensus2, edgeSums2)

      if (classOn(iSigma2)) then
         ! on edges, sigma2 is needed in the upwind cell, which may be a halo cell
         nSigma2 = nCellsOwned
         if (edgesDue .and. griddedOn(iSigma2)) nSigma2 = nCellsHalo(1)
         allocate(sigma2(nVertLevels,nSigma2), dRhodT(nVertLevels,nSigma2), &
                  dRhodS(nVertLevels,nSigma2))
         call compute_sigma2(nSigma2, activeTracers, indexT, indexS, sigma2, dRhodT, dRhodS)
      end if

      ! One buffer per thread, added in thread order afterwards: with a static
      ! schedule the result does not change from run to run (but does with
      ! the number of threads).
      nThreads = 1
      !$ nThreads = omp_get_max_threads()
      allocate(local(nBuffer), perThread(nBuffer, 0:nThreads-1))
      perThread(:,:) = 0.0_RKIND

      !$omp parallel private(iThread, colT, colS, col2)
      iThread = 0
      !$ iThread = omp_get_thread_num()
      ! column buffers, kept zero outside the bins of the column at hand
      if (griddedOn(iTemp))   allocate(colT(nSums, 0:nBins(iTemp)+1))
      if (griddedOn(iSalt))   allocate(colS(nSums, 0:nBins(iSalt)+1))
      if (griddedOn(iSigma2)) allocate(col2(nSums, 0:nBins(iSigma2)+1))
      if (allocated(colT)) colT(:,:) = 0.0_RKIND
      if (allocated(colS)) colS(:,:) = 0.0_RKIND
      if (allocated(col2)) col2(:,:) = 0.0_RKIND
      !$omp do schedule(static) &
      !$omp    private(k, kMin, kMax, mass, source, frazil, qT, qS, q2, invH, binLow, binHigh)
      do iCell = 1, nCellsOwned
         kMin = minLevelCell(iCell)
         kMax = maxLevelCell(iCell)
         if (kMax < kMin) cycle

         source(:) = 0.0_RKIND
         frazil(:) = 0.0_RKIND
         do k = kMin, kMax
            mass(k) = rho_sw * areaCell(iCell) * layerThickness(k,iCell)
         end do

         if (withTendencies) then

            ! thickness added to each layer, as in ocn_thick_surface_flux_tend
            if (thickFluxOn) then
               call add_absorbed(kMin, kMax, surfaceThicknessFlux(iCell), fractionAbsorbed(:,iCell), source)
               call add_absorbed(kMin, kMax, surfaceThicknessFluxRunoff(iCell), &
                                 fractionAbsorbedRunoff(:,iCell), source)
               if (subglacialOn) &
                  call add_absorbed(kMin, kMax, surfaceThicknessFluxSubglacialRunoff(iCell), &
                                    fractionAbsorbedSubglacialRunoff(:,iCell), source)
            end if

            qT(:,:) = 0.0_RKIND
            qS(:,:) = 0.0_RKIND
            do k = kMin, kMax
               invH = 1.0_RKIND / layerThickness(k,iCell)
               qT(pHorAdv,k)    = activeTracerHorizontalAdvectionTendency(indexT,k,iCell)
               qS(pHorAdv,k)    = activeTracerHorizontalAdvectionTendency(indexS,k,iCell)
               qT(pVertAdv,k)   = activeTracerVerticalAdvectionTendency(indexT,k,iCell)
               qS(pVertAdv,k)   = activeTracerVerticalAdvectionTendency(indexS,k,iCell)
               qT(pHorMix,k)    = activeTracerHorMixTendency(indexT,k,iCell)
               qS(pHorMix,k)    = activeTracerHorMixTendency(indexS,k,iCell)
               qT(pVertMix,k)   = activeTracerVertMixTendency(indexT,k,iCell)
               qS(pVertMix,k)   = activeTracerVertMixTendency(indexS,k,iCell)
               qT(pVertMixRedi,k) = activeTracerVertMixRediTendency(indexT,k,iCell)
               qS(pVertMixRedi,k) = activeTracerVertMixRediTendency(indexS,k,iCell)
               qT(pUndiluted,k) = activeTracerSurfaceFluxTendency(indexT,k,iCell)
               qS(pUndiluted,k) = activeTracerSurfaceFluxTendency(indexS,k,iCell)
               ! Budget tendencies are of thickness times tracer, per unit of
               ! end-of-step thickness.  Added water also dilutes the layer.
               ! The end-of-step tracer is used here and in the mass source, so
               ! that the two add up to the tendency exactly in any sum over
               ! bins (heat and salt are conserved to round-off); per bin this
               ! leaves an error of order dt in the remainder.
               qT(pSurface,k)   = qT(pUndiluted,k) - activeTracers(indexT,k,iCell) * source(k) * invH
               qS(pSurface,k)   = qS(pUndiluted,k) - activeTracers(indexS,k,iCell) * source(k) * invH
               qT(pShortWave,k) = temperatureShortWaveTendency(k,iCell)
            end do
            if (nonLocalOn) then
               do k = kMin, kMax
                  qT(pNonLocal,k) = activeTracerNonLocalTendency(indexT,k,iCell)
                  qS(pNonLocal,k) = activeTracerNonLocalTendency(indexS,k,iCell)
               end do
            end if
            if (frazilOn) then
               ! these are already weighted by thickness
               do k = kMin, kMax
                  invH = 1.0_RKIND / layerThickness(k,iCell)
                  frazil(k) = frazilThickness(k,iCell)
                  qT(pFrazil,k) = (frazilTemperature(k,iCell) - activeTracers(indexT,k,iCell) * frazil(k)) * invH
                  qS(pFrazil,k) = (frazilSalinity(k,iCell) - activeTracers(indexS,k,iCell) * frazil(k)) * invH
               end do
            end if
            do k = kMin, kMax
               source(k) = rho_sw * areaCell(iCell) * (source(k) + frazil(k))
            end do
         end if

         ! With gridded output each column is binned on its own first, so
         ! that its sums can be kept too.
         if (griddedOn(iTemp)) then
            call bin_column(kMin, kMax, activeTracers(indexT,:,iCell), restingThickness(:,iCell), mass, source, &
                            nProc, qT, nBins(iTemp), edgesT, colT, binLow, binHigh)
            call add_cell(nBins(iTemp), edgesT, colT, binLow, binHigh, dtSum, cellCensus, &
                          perThread(bufferStart(iTemp),iThread), cellSumsT(:,:,iCell), cellCensusT(:,iCell))
         else if (classOn(iTemp)) then
            call bin_column(kMin, kMax, activeTracers(indexT,:,iCell), restingThickness(:,iCell), mass, source, &
                            nProc, qT, nBins(iTemp), edgesT, perThread(bufferStart(iTemp),iThread))
         end if
         if (griddedOn(iSalt)) then
            call bin_column(kMin, kMax, activeTracers(indexS,:,iCell), restingThickness(:,iCell), mass, source, &
                            nProc, qS, nBins(iSalt), edgesS, colS, binLow, binHigh)
            call add_cell(nBins(iSalt), edgesS, colS, binLow, binHigh, dtSum, cellCensus, &
                          perThread(bufferStart(iSalt),iThread), cellSumsS(:,:,iCell), cellCensusS(:,iCell))
         else if (classOn(iSalt)) then
            call bin_column(kMin, kMax, activeTracers(indexS,:,iCell), restingThickness(:,iCell), mass, source, &
                            nProc, qS, nBins(iSalt), edgesS, perThread(bufferStart(iSalt),iThread))
         end if
         if (classOn(iSigma2)) then
            if (withTendencies) then
               do k = kMin, kMax
                  q2(:,k) = dRhodT(k,iCell) * qT(:,k) + dRhodS(k,iCell) * qS(:,k)
               end do
            end if
            if (griddedOn(iSigma2)) then
               call bin_column(kMin, kMax, sigma2(:,iCell), restingThickness(:,iCell), mass, source, &
                               nProc, q2, nBins(iSigma2), edges2, col2, binLow, binHigh)
               call add_cell(nBins(iSigma2), edges2, col2, binLow, binHigh, dtSum, cellCensus, &
                             perThread(bufferStart(iSigma2),iThread), cellSums2(:,:,iCell), cellCensus2(:,iCell))
            else
               call bin_column(kMin, kMax, sigma2(:,iCell), restingThickness(:,iCell), mass, source, &
                               nProc, q2, nBins(iSigma2), edges2, perThread(bufferStart(iSigma2),iThread))
            end if
         end if
      end do
      !$omp end do
      if (allocated(colT)) deallocate(colT)
      if (allocated(colS)) deallocate(colS)
      if (allocated(col2)) deallocate(col2)
      !$omp end parallel

      if (edgesDue) then
         if (.not. allocated(sigma2)) allocate(sigma2(1,1), dRhodT(1,1), dRhodS(1,1))
         call mpas_timer_start('wmt_edges')
         call bin_edges(activeTracers, indexT, indexS, restingThickness, sigma2, dRhodT, dRhodS, &
                        edgesT, edgesS, edges2, dtSum, edgeSumsT, edgeSumsS, edgeSums2)
         call mpas_timer_stop('wmt_edges')
      end if

      local(:) = perThread(:,0)
      do iThread = 1, nThreads - 1
         local(:) = local(:) + perThread(:,iThread)
      end do
      deallocate(perThread)
      call mpas_dmpar_sum_real_array(domain % dminfo, nBuffer, local, step)

      deallocate(local)
      if (allocated(sigma2)) deallocate(sigma2, dRhodT, dRhodS)

   end subroutine bin_step!}}}

!***********************************************************************
!
!  routine bin_column
!
!> \brief   Add one column to the binned sums
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  With s from 0 at the top to 1 at the bottom of layer k, the tracer and
!>  each tendency are x_k + slope_k*(s - 1/2), with
!>
!>    slope_k = w_k*(x_{k+1} - x_{k-1})/(w_{k-1}/2 + w_k + w_{k+1}/2)
!>
!>  and one-sided slopes in the first and last layers.  The layer is cut
!>  where the tracer crosses bin edges and each piece goes to its bin.
!
!-----------------------------------------------------------------------

   subroutine bin_column(kMin, kMax, tracer, weight, mass, source, nProc, q, n, edges, sums, binLow, binHigh)!{{{

      integer, intent(in) :: kMin, kMax          !< Input: active layers
      real (kind=RKIND), dimension(:), intent(in) :: &
         tracer,    &!< Input: tracer that defines the bins
         weight,    &!< Input: weights for slopes, fixed in time
         mass,      &!< Input: layer mass
         source      !< Input: mass added to the layer per unit time
      integer, intent(in) :: nProc               !< Input: number of tendencies to bin
      real (kind=RKIND), dimension(nProcesses,nVertLevels), intent(in) :: q !< Input: tracer tendencies
      integer, intent(in) :: n                   !< Input: number of finite bins
      real (kind=RKIND), dimension(n+1), intent(in) :: edges
      real (kind=RKIND), dimension(nSums,0:n+1), intent(inout) :: sums
      integer, intent(out), optional :: binLow, binHigh !< Output: range of bins added to

      real (kind=RKIND), dimension(nProcesses) :: q0, q1
      real (kind=RKIND) :: factor, c0, c1, sFrom, sTo, sEnd, s0, s1, part0, part1, value
      integer :: k, kUp, kDn, iBin, iFirst, iLast, p

      do k = kMin, kMax
         kUp = max(k - 1, kMin)
         kDn = min(k + 1, kMax)
         factor = slope_factor(kMin, kMax, k, weight)

         c1 = factor * (tracer(kDn) - tracer(kUp))
         c0 = tracer(k) - 0.5_RKIND * c1
         do p = 1, nProc
            q1(p) = factor * (q(p,kDn) - q(p,kUp))
            q0(p) = q(p,k) - 0.5_RKIND * q1(p)
         end do

         iFirst = find_bin(n, edges, min(c0, c0 + c1))
         iLast  = find_bin(n, edges, max(c0, c0 + c1))
         if (present(binLow)) then
            if (k == kMin) then
               binLow = iFirst
               binHigh = iLast
            end if
            binLow = min(binLow, iFirst)
            binHigh = max(binHigh, iLast)
         end if

         ! go through the bins in increasing order, so from the bottom of
         ! the layer upward if the tracer decreases with depth
         if (c1 >= 0.0_RKIND) then
            sFrom = 0.0_RKIND
            sEnd  = 1.0_RKIND
         else
            sFrom = 1.0_RKIND
            sEnd  = 0.0_RKIND
         end if
         do iBin = iFirst, iLast
            sTo = sEnd
            if (iBin < iLast) sTo = min(max((edges(iBin+1) - c0) / c1, 0.0_RKIND), 1.0_RKIND)
            s0 = min(sFrom, sTo)
            s1 = max(sFrom, sTo)
            part0 = s1 - s0
            part1 = 0.5_RKIND * (s1 - s0) * (s1 + s0)
            value = c0 * part0 + c1 * part1
            sums(sMass,iBin)         = sums(sMass,iBin)         + mass(k) * part0
            sums(sMassTracer,iBin)   = sums(sMassTracer,iBin)   + mass(k) * value
            sums(sSource,iBin)       = sums(sSource,iBin)       + source(k) * part0
            sums(sSourceTracer,iBin) = sums(sSourceTracer,iBin) + source(k) * value
            do p = 1, nProc
               sums(sProcess+p,iBin) = sums(sProcess+p,iBin) + mass(k) * (q0(p) * part0 + q1(p) * part1)
            end do
            sFrom = sTo
         end do
      end do

   end subroutine bin_column!}}}

!***********************************************************************
!
!  function slope_factor
!
!> \brief   Slope of layer k per difference between its neighbours
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  w_k/(w_{k-1}/2 + w_k + w_{k+1}/2), one-sided in the first and last
!>  layers, and zero for layer means.
!
!-----------------------------------------------------------------------

   real (kind=RKIND) function slope_factor(kMin, kMax, k, weight)!{{{

      integer, intent(in) :: kMin, kMax, k
      real (kind=RKIND), dimension(:), intent(in) :: weight

      real (kind=RKIND) :: distance
      integer :: kUp, kDn

      kUp = max(k - 1, kMin)
      kDn = min(k + 1, kMax)
      slope_factor = 0.0_RKIND
      if (linearProfile) then
         distance = 0.0_RKIND
         if (kUp < k) distance = distance + 0.5_RKIND * (weight(k) + weight(kUp))
         if (kDn > k) distance = distance + 0.5_RKIND * (weight(k) + weight(kDn))
         if (distance > 0.0_RKIND) slope_factor = weight(k) / distance
      end if

   end function slope_factor!}}}

!***********************************************************************
!
!  routine get_gridded
!
!> \brief   Pointers to the sums of each cell and edge of one class
!> \author  Henri Drake
!> \date    December 2026
!
!-----------------------------------------------------------------------

   subroutine get_gridded(amPool, iClass, cellCensus, cellSums, censusCell, edgeSums)!{{{

      type (mpas_pool_type), pointer :: amPool
      integer, intent(in) :: iClass, cellCensus
      real (kind=RKIND), dimension(:,:,:), pointer :: cellSums, edgeSums
      real (kind=RKIND), dimension(:,:), pointer :: censusCell

      character (len=StrKIND) :: prefix

      prefix = 'wmt'//trim(className(iClass))
      call mpas_pool_get_array(amPool, trim(prefix)//'CellSums', cellSums)
      call mpas_pool_get_array(amPool, trim(prefix)//'EdgeSums', edgeSums)
      ! written only when asked for; otherwise any array of the right shape
      if (cellCensus == 2) then
         call mpas_pool_get_array(amPool, trim(prefix)//'CellCensusEnd', censusCell)
      else
         call mpas_pool_get_array(amPool, trim(prefix)//'CellCensusStart', censusCell)
      end if

   end subroutine get_gridded!}}}

!***********************************************************************
!
!  routine add_cell
!
!> \brief   Add the sums of one column to the totals and to its own sums
!> \author  Henri Drake
!> \date    December 2026
!
!-----------------------------------------------------------------------

   subroutine add_cell(n, edges, column, binLow, binHigh, dtSum, cellCensus, sums, cellSums, censusCell)!{{{

      integer, intent(in) :: n
      real (kind=RKIND), dimension(n+1), intent(in) :: edges
      real (kind=RKIND), dimension(nSums,0:n+1), intent(inout) :: column !< Input: zero outside binLow:binHigh; Output: zero
      integer, intent(in) :: binLow, binHigh
      real (kind=RKIND), intent(in) :: dtSum
      integer, intent(in) :: cellCensus
      real (kind=RKIND), dimension(nSums,0:n+1), intent(inout) :: sums, cellSums
      real (kind=RKIND), dimension(0:n+1), intent(inout) :: censusCell

      integer :: i

      do i = binLow, binHigh
         sums(:,i) = sums(:,i) + column(:,i)
      end do
      if (dtSum > 0.0_RKIND) then
         do i = binLow, binHigh
            cellSums(:,i) = cellSums(:,i) + dtSum * column(:,i)
         end do
      end if
      if (cellCensus > 0) call census(nSums, n, edges, column, sMass, sMassTracer, censusCell)
      do i = binLow, binHigh
         column(:,i) = 0.0_RKIND
      end do

   end subroutine add_cell!}}}

!***********************************************************************
!
!  routine bin_edges
!
!> \brief   Add the binned transports through the edges of one step
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  For each layer of each owned edge, the mass carried through it in the
!>  last thickness tendency of the step, and that mass times the tracer, by
!>  bin.  The tracer of the layer varies as in the upwind cell (as in
!>  bin_column), shifted so that its mean is what the advection scheme
!>  carried: tracer transport over thickness transport.  For sigma2 the
!>  shift is that of temperature and salinity times the derivatives of
!>  sigma2 in the upwind cell.
!
!-----------------------------------------------------------------------

   subroutine bin_edges(activeTracers, indexT, indexS, restingThickness, sigma2, dRhodT, dRhodS, &
                        edgesT, edgesS, edges2, dtSum, edgeSumsT, edgeSumsS, edgeSums2)!{{{

      real (kind=RKIND), dimension(:,:,:), intent(in) :: activeTracers
      integer, intent(in) :: indexT, indexS
      real (kind=RKIND), dimension(:,:), intent(in) :: restingThickness, sigma2, dRhodT, dRhodS
      real (kind=RKIND), dimension(:), intent(in) :: edgesT, edgesS, edges2
      real (kind=RKIND), intent(in) :: dtSum
      real (kind=RKIND), dimension(:,:,:), pointer :: edgeSumsT, edgeSumsS, edgeSums2

      real (kind=RKIND) :: flux, weight, factor, shiftT, shiftS, c0, c1
      integer, dimension(:,:), allocatable :: hintT, hintS, hint2
      integer :: iCell, iEdge, k, up, kMin, kMax, kUp, kDn, nCells

      ! Bin of each layer of each cell that can be upwind of an owned edge, as
      ! a starting point: the shifted profile on an edge is mostly nearby.
      nCells = nCellsHalo(1)
      if (griddedOn(iTemp))   allocate(hintT(nVertLevels,nCells))
      if (griddedOn(iSalt))   allocate(hintS(nVertLevels,nCells))
      if (griddedOn(iSigma2)) allocate(hint2(nVertLevels,nCells))
      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCells
         do k = minLevelCell(iCell), maxLevelCell(iCell)
            if (griddedOn(iTemp)) hintT(k,iCell) = find_bin(nBins(iTemp), edgesT, activeTracers(indexT,k,iCell))
            if (griddedOn(iSalt)) hintS(k,iCell) = find_bin(nBins(iSalt), edgesS, activeTracers(indexS,k,iCell))
            if (griddedOn(iSigma2)) hint2(k,iCell) = find_bin(nBins(iSigma2), edges2, sigma2(k,iCell))
         end do
      end do
      !$omp end do
      !$omp end parallel

      !$omp parallel
      !$omp do schedule(runtime) &
      !$omp    private(k, flux, weight, factor, shiftT, shiftS, c0, c1, up, kMin, kMax, kUp, kDn)
      do iEdge = 1, nEdgesOwned
         do k = minLevelEdgeBot(iEdge), maxLevelEdgeTop(iEdge)
            flux = layerThicknessHorizontalFlux(k,iEdge) * dvEdge(iEdge)
            if (flux == 0.0_RKIND) cycle
            if (flux > 0.0_RKIND) then
               up = cellsOnEdge(1,iEdge)
            else
               up = cellsOnEdge(2,iEdge)
            end if
            kMin = minLevelCell(up)
            kMax = maxLevelCell(up)
            kUp = max(k - 1, kMin)
            kDn = min(k + 1, kMax)
            factor = slope_factor(kMin, kMax, k, restingThickness(:,up))
            weight = dtSum * rho_sw * flux

            ! value carried minus the mean of the upwind profile
            shiftT = activeTracerHorizontalAdvectionEdgeTransport(indexT,k,iEdge) * dvEdge(iEdge) / flux &
                   - activeTracers(indexT,k,up)
            shiftS = activeTracerHorizontalAdvectionEdgeTransport(indexS,k,iEdge) * dvEdge(iEdge) / flux &
                   - activeTracers(indexS,k,up)

            if (griddedOn(iTemp)) then
               c1 = factor * (activeTracers(indexT,kDn,up) - activeTracers(indexT,kUp,up))
               c0 = activeTracers(indexT,k,up) + shiftT - 0.5_RKIND * c1
               call bin_segment(c0, c1, weight, nBins(iTemp), edgesT, hintT(k,up), edgeSumsT(:,:,iEdge))
            end if
            if (griddedOn(iSalt)) then
               c1 = factor * (activeTracers(indexS,kDn,up) - activeTracers(indexS,kUp,up))
               c0 = activeTracers(indexS,k,up) + shiftS - 0.5_RKIND * c1
               call bin_segment(c0, c1, weight, nBins(iSalt), edgesS, hintS(k,up), edgeSumsS(:,:,iEdge))
            end if
            if (griddedOn(iSigma2)) then
               c1 = factor * (sigma2(kDn,up) - sigma2(kUp,up))
               c0 = sigma2(k,up) + dRhodT(k,up) * shiftT + dRhodS(k,up) * shiftS - 0.5_RKIND * c1
               call bin_segment(c0, c1, weight, nBins(iSigma2), edges2, hint2(k,up), edgeSums2(:,:,iEdge))
            end if
         end do
      end do
      !$omp end do
      !$omp end parallel

      if (allocated(hintT)) deallocate(hintT)
      if (allocated(hintS)) deallocate(hintS)
      if (allocated(hint2)) deallocate(hint2)

   end subroutine bin_edges!}}}

!***********************************************************************
!
!  routine bin_segment
!
!> \brief   Add weight times the mass fraction and mean of c0 + c1*s by bin
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  As in bin_column, for one linear profile on s from 0 to 1.
!
!-----------------------------------------------------------------------

   subroutine bin_segment(c0, c1, weight, n, edges, hint, sums)!{{{

      real (kind=RKIND), intent(in) :: c0, c1, weight
      integer, intent(in) :: n
      real (kind=RKIND), dimension(n+1), intent(in) :: edges
      integer, intent(in) :: hint      !< Input: a bin near the profile
      real (kind=RKIND), dimension(nEdgeSums,0:n+1), intent(inout) :: sums

      real (kind=RKIND) :: sFrom, sTo, sEnd, s0, s1, part0, part1
      integer :: iBin, iFirst, iLast

      iFirst = find_bin_near(n, edges, min(c0, c0 + c1), hint)
      iLast  = find_bin_near(n, edges, max(c0, c0 + c1), iFirst)
      if (c1 >= 0.0_RKIND) then
         sFrom = 0.0_RKIND
         sEnd  = 1.0_RKIND
      else
         sFrom = 1.0_RKIND
         sEnd  = 0.0_RKIND
      end if
      do iBin = iFirst, iLast
         sTo = sEnd
         if (iBin < iLast) sTo = min(max((edges(iBin+1) - c0) / c1, 0.0_RKIND), 1.0_RKIND)
         s0 = min(sFrom, sTo)
         s1 = max(sFrom, sTo)
         part0 = s1 - s0
         part1 = 0.5_RKIND * (s1 - s0) * (s1 + s0)
         sums(eMass,iBin)       = sums(eMass,iBin)       + weight * part0
         sums(eMassTracer,iBin) = sums(eMassTracer,iBin) + weight * (c0 * part0 + c1 * part1)
         sFrom = sTo
      end do

   end subroutine bin_segment!}}}

!***********************************************************************
!
!  routine gridded_means
!
!> \brief   Interval means of the budget of every cell and edge
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  As for the global budget, cell by cell.  The census at the end was set
!>  by bin_step.
!
!-----------------------------------------------------------------------

   subroutine gridded_means(amPool, iClass, seconds)!{{{

      type (mpas_pool_type), pointer :: amPool
      integer, intent(in) :: iClass
      real (kind=RKIND), intent(in) :: seconds

      real (kind=RKIND), dimension(:), pointer :: edges
      real (kind=RKIND), dimension(:,:), pointer :: censusStart, censusEnd, mass, massTransport, censusTransport
      real (kind=RKIND), dimension(:,:,:), pointer :: cellSums, edgeSums, terms
      real (kind=RKIND), dimension(:), allocatable :: mean
      integer, dimension(nTerms) :: indexTerm
      integer, pointer :: indexPointer
      integer :: n, iCell, iEdge, iTerm, iProc
      character (len=StrKIND) :: prefix

      n = nBins(iClass)
      prefix = 'wmt'//trim(className(iClass))
      call mpas_pool_get_array(amPool, trim(prefix)//'Edges', edges)
      call mpas_pool_get_array(amPool, trim(prefix)//'CellSums', cellSums)
      call mpas_pool_get_array(amPool, trim(prefix)//'CellCensusStart', censusStart)
      call mpas_pool_get_array(amPool, trim(prefix)//'CellCensusEnd', censusEnd)
      call mpas_pool_get_array(amPool, trim(prefix)//'CellMass', mass)
      call mpas_pool_get_array(amPool, trim(prefix)//'CellTerms', terms)
      call mpas_pool_get_array(amPool, trim(prefix)//'EdgeSums', edgeSums)
      call mpas_pool_get_array(amPool, trim(prefix)//'EdgeMassTransport', massTransport)
      call mpas_pool_get_array(amPool, trim(prefix)//'EdgeCensusTransport', censusTransport)
      do iTerm = 1, nTerms
         call mpas_pool_get_dimension(amPool, 'index_'//trim(prefix)//'Cell'//trim(termName(iTerm)), indexPointer)
         indexTerm(iTerm) = indexPointer
      end do

      !$omp parallel private(mean)
      allocate(mean(0:n+1))
      !$omp do schedule(runtime) private(iTerm, iProc)
      do iCell = 1, nCellsOwned
         mass(:,iCell) = cellSums(sMass,:,iCell) / seconds
         do iProc = 1, nProcesses
            terms(indexTerm(iProc),:,iCell) = cellSums(sProcess+iProc,:,iCell) / seconds
         end do
         call census(nSums, n, edges, cellSums(:,:,iCell), sSource, sSourceTracer, mean)
         terms(indexTerm(tSource),:,iCell) = mean(:) / seconds
         terms(indexTerm(tCensus),:,iCell) = (censusEnd(:,iCell) - censusStart(:,iCell)) / seconds
         mean(:) = terms(indexTerm(tCensus),:,iCell) - terms(indexTerm(tSource),:,iCell)
         do iTerm = 1, nPhysical
            mean(:) = mean(:) - terms(indexTerm(physical(iTerm)),:,iCell)
         end do
         terms(indexTerm(tRemainder),:,iCell) = mean(:)
      end do
      !$omp end do
      !$omp do schedule(runtime)
      do iEdge = 1, nEdgesOwned
         massTransport(:,iEdge) = edgeSums(eMass,:,iEdge) / seconds
         call census(nEdgeSums, n, edges, edgeSums(:,:,iEdge), eMass, eMassTracer, mean)
         censusTransport(:,iEdge) = mean(:) / seconds
      end do
      !$omp end do
      deallocate(mean)
      !$omp end parallel

   end subroutine gridded_means!}}}

!***********************************************************************
!
!  function find_bin
!
!> \brief   Number of edges at or below x, by bisection
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  0 is the open-ended bin below the first edge, n+1 the one above the
!>  last.  Bin i holds edges(i) <= x < edges(i+1).
!
!-----------------------------------------------------------------------

   integer function find_bin(n, edges, x)!{{{

      integer, intent(in) :: n
      real (kind=RKIND), dimension(n+1), intent(in) :: edges
      real (kind=RKIND), intent(in) :: x

      integer :: high, middle

      find_bin = 0
      high = n + 2
      do while (high - find_bin > 1)
         middle = (find_bin + high) / 2
         if (edges(middle) <= x) then
            find_bin = middle
         else
            high = middle
         end if
      end do

   end function find_bin!}}}

!***********************************************************************
!
!  function find_bin_near
!
!> \brief   As find_bin, searching outward from a given bin
!> \author  Henri Drake
!> \date    December 2026
!
!-----------------------------------------------------------------------

   integer function find_bin_near(n, edges, x, start)!{{{

      integer, intent(in) :: n, start
      real (kind=RKIND), dimension(n+1), intent(in) :: edges
      real (kind=RKIND), intent(in) :: x

      find_bin_near = start
      do while (find_bin_near > 0)
         if (edges(find_bin_near) <= x) exit
         find_bin_near = find_bin_near - 1
      end do
      do while (find_bin_near <= n)
         if (edges(find_bin_near+1) > x) exit
         find_bin_near = find_bin_near + 1
      end do

   end function find_bin_near!}}}

!***********************************************************************
!
!  routine census
!
!> \brief   Sum of m*(clip(tracer,bin) - reference) from binned sums
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  A bin gets the tracer in excess of its lower edge from the water inside
!>  it, and its full width from all water in the bins above.  The first bin
!>  is open-ended below, and holds the (negative) distance to its upper edge.
!
!-----------------------------------------------------------------------

   subroutine census(nS, n, edges, sums, iMass, iMassTracer, c)!{{{

      integer, intent(in) :: nS                  !< Input: number of sums per bin
      integer, intent(in) :: n                   !< Input: number of finite bins
      real (kind=RKIND), dimension(n+1), intent(in) :: edges
      real (kind=RKIND), dimension(nS,0:n+1), intent(in) :: sums
      integer, intent(in) :: iMass, iMassTracer  !< Input: which sums to use
      real (kind=RKIND), dimension(0:n+1), intent(out) :: c

      real (kind=RKIND) :: massAbove
      integer :: i

      c(n+1) = sums(iMassTracer,n+1) - edges(n+1) * sums(iMass,n+1)
      massAbove = sums(iMass,n+1)
      do i = n, 1, -1
         c(i) = sums(iMassTracer,i) - edges(i) * sums(iMass,i) + (edges(i+1) - edges(i)) * massAbove
         massAbove = massAbove + sums(iMass,i)
      end do
      c(0) = sums(iMassTracer,0) - edges(1) * sums(iMass,0)

   end subroutine census!}}}

!***********************************************************************
!
!  routine add_absorbed
!
!> \brief   Distribute a surface thickness flux over a column
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  As in ocn_thick_surface_flux_tend, what is not absorbed on the way
!>  down goes in the bottom layer.
!
!-----------------------------------------------------------------------

   subroutine add_absorbed(kMin, kMax, flux, fraction, source)!{{{

      integer, intent(in) :: kMin, kMax
      real (kind=RKIND), intent(in) :: flux
      real (kind=RKIND), dimension(:), intent(in) :: fraction
      real (kind=RKIND), dimension(:), intent(inout) :: source

      real (kind=RKIND) :: remaining
      integer :: k

      remaining = 1.0_RKIND
      do k = kMin, kMax
         remaining = remaining - fraction(k)
         source(k) = source(k) + flux * fraction(k)
      end do
      if (remaining > 0.0_RKIND) source(kMax) = source(kMax) + remaining * flux

   end subroutine add_absorbed!}}}

!***********************************************************************
!
!  routine compute_sigma2
!
!> \brief   Potential density referenced to 2000 dbar and its derivatives
!> \author  Henri Drake
!> \date    December 2026
!> \details
!>  Uses the model's own equation of state.  Its routines take a depth, not
!>  a pressure, so they are given the depth where they find 2000 dbar.
!
!-----------------------------------------------------------------------

   subroutine compute_sigma2(nCompute, activeTracers, indexT, indexS, sigma2, dRhodT, dRhodS)!{{{

      integer, intent(in) :: nCompute    !< Input: number of cells, from the first
      real (kind=RKIND), dimension(:,:,:), intent(in) :: activeTracers
      integer, intent(in) :: indexT, indexS
      real (kind=RKIND), dimension(:,:), intent(out) :: &
         sigma2,  &!< Output: potential density minus 1000 kg/m^3
         dRhodT,  &!< Output: its derivative with temperature
         dRhodS    !< Output: its derivative with salinity

      real (kind=RKIND), dimension(:,:), allocatable :: zRef, surfaceValue
      real (kind=RKIND) :: depth, pressure, slope, tMin, tMax, sMin, sMax
      integer :: i, iCell, k, err

      allocate(zRef(nVertLevels,nCompute), surfaceValue(size(activeTracers,1),nCompute))
      surfaceValue(:,:) = 0.0_RKIND ! used only for surface displacement

      ! Range in which the routines use T and S: outside it they use the
      ! nearest bound, so density does not change there.  Copies of the private
      ! ocnEqStateTmin/Tmax/Smin/Smax of each EOS module; keep them in step.
      tMin = -huge(1.0_RKIND)
      tMax =  huge(1.0_RKIND)
      sMin = -huge(1.0_RKIND)
      sMax =  huge(1.0_RKIND)
      select case (trim(config_eos_type))
      case ('linear')
         call ocn_equation_of_state_linear_density(nVertLevels, nCompute, 0, 'relative', &
                  indexT, indexS, activeTracers, sigma2, err, dRhodT, dRhodS, surfaceValue)
      case ('jm')
         ! Invert the pressure formula of ocn_equation_of_state_jm_density
         ! (mpas_ocn_equation_of_state_jm.F); keep these coefficients in step.
         depth = 10.0_RKIND * sigma2PressureBar
         do i = 1, 20
            pressure = 0.059808_RKIND * (exp(-0.025_RKIND*depth) - 1.0_RKIND) &
                     + 0.100766_RKIND * depth + 2.28405e-7_RKIND * depth**2
            slope = -0.025_RKIND * 0.059808_RKIND * exp(-0.025_RKIND*depth) &
                     + 0.100766_RKIND + 2.0_RKIND * 2.28405e-7_RKIND * depth
            depth = depth - (pressure - sigma2PressureBar) / slope
         end do
         zRef(:,:) = -depth
         tMin = -2.0_RKIND
         tMax = 40.0_RKIND
         sMin =  0.0_RKIND
         sMax = 42.0_RKIND
         call ocn_equation_of_state_jm_density(nVertLevels, nCompute, 0, 'relative', &
                  indexT, indexS, activeTracers, zRef, minLevelCell, maxLevelCell, sigma2, err, &
                  dRhodT, dRhodS, surfaceValue)
      case ('wright')
         zRef(:,:) = -sigma2PressureBar * 1.0e5_RKIND / (rho_sw * gravity)
         tMin = -3.0_RKIND
         tMax = 30.0_RKIND
         sMin = 28.0_RKIND
         sMax = 38.0_RKIND
         call ocn_equation_of_state_wright_density(nVertLevels, nCompute, 0, 'relative', &
                  indexT, indexS, activeTracers, zRef, maxLevelCell, sigma2, err, &
                  dRhodT, dRhodS, surfaceValue)
      case default
         call stop_run("config_eos_type = 'linear', 'jm' or 'wright' for sigma2")
      end select

      ! From expansion coefficients to derivatives.  Where T or S is out of
      ! range, the derivative of the density actually computed is zero, and
      ! tendencies must use it to match the change of the binned census.
      !$omp parallel
      !$omp do schedule(runtime) private(k)
      do iCell = 1, nCompute
         do k = 1, nVertLevels
            dRhodT(k,iCell) = -sigma2(k,iCell) * dRhodT(k,iCell)
            dRhodS(k,iCell) =  sigma2(k,iCell) * dRhodS(k,iCell)
            if (activeTracers(indexT,k,iCell) < tMin .or. activeTracers(indexT,k,iCell) > tMax) &
               dRhodT(k,iCell) = 0.0_RKIND
            if (activeTracers(indexS,k,iCell) < sMin .or. activeTracers(indexS,k,iCell) > sMax) &
               dRhodS(k,iCell) = 0.0_RKIND
            sigma2(k,iCell) =  sigma2(k,iCell) - 1000.0_RKIND
         end do
      end do
      !$omp end do
      !$omp end parallel

      deallocate(zRef, surfaceValue)

   end subroutine compute_sigma2!}}}

!***********************************************************************
!
!  routine set_edges
!
!> \brief   Set bin edges, evenly spaced or from a text file
!> \author  Henri Drake
!> \date    December 2026
!
!-----------------------------------------------------------------------

   subroutine set_edges(dminfo, name, restarted, fileName, low, high, edges)!{{{

      type (dm_info), intent(in) :: dminfo
      character (len=*), intent(in) :: name, fileName
      logical, intent(in) :: restarted   !< Input: edges hold those read from a restart
      real (kind=RKIND), intent(in) :: low, high
      real (kind=RKIND), dimension(:), intent(inout) :: edges

      real (kind=RKIND), dimension(:), allocatable :: values, previous
      integer :: i, n, fileUnit, status

      n = size(edges)
      allocate(previous(n))
      previous(:) = edges(:)
      if (trim(fileName) == 'none' .or. len_trim(fileName) == 0) then
         do i = 1, n
            edges(i) = low + (high - low) * real(i-1, RKIND) / real(n-1, RKIND)
         end do
      else
         ! read one value too many, to notice a file with too many edges
         allocate(values(n+1))
         status = 0
         if (dminfo % my_proc_id == IO_NODE) then
            open(newunit=fileUnit, file=trim(fileName), status='old', action='read', iostat=status)
            if (status == 0) then
               read(fileUnit, *, iostat=status) values(1:n)
               if (status == 0) then
                  rewind(fileUnit)
                  read(fileUnit, *, iostat=status) values(1:n+1)
                  if (status == 0) then
                     status = 1  ! too many
                  else
                     status = 0
                  end if
               end if
               close(fileUnit)
            end if
         end if
         call mpas_dmpar_bcast_int(dminfo, status)
         if (status /= 0) call stop_run('a readable file with exactly n'//trim(name)//'Bins + 1 edges: '//trim(fileName))
         call mpas_dmpar_bcast_reals(dminfo, n, values)
         edges(1:n) = values(1:n)
         deallocate(values)
      end if

      do i = 2, n
         if (edges(i) <= edges(i-1)) call stop_run('increasing '//trim(name)//' bin edges')
      end do

      ! Sums from a restart are only valid with the same bins.  Allow for the
      ! last bits (another compiler or flags), then keep the restart's edges.
      if (restarted) then
         if (any(abs(edges(:) - previous(:)) > 1.0e-10_RKIND * (abs(edges(n) - edges(1)) + abs(edges(:))))) &
            call stop_run('the '//trim(name)//' bin edges of its restart file')
         edges(:) = previous(:)
      end if
      deallocate(previous)

   end subroutine set_edges!}}}

!***********************************************************************
!
!  routine stop_run
!
!> \brief   Stop the model with a message about what this member needs
!> \author  Henri Drake
!> \date    December 2026
!
!-----------------------------------------------------------------------

   subroutine stop_run(need)!{{{

      character (len=*), intent(in) :: need

      call mpas_log_write('Analysis member waterMassTransformation needs '//need, MPAS_LOG_CRIT)

   end subroutine stop_run!}}}

end module ocn_water_mass_transformation

! vim: foldmethod=marker
