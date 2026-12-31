module swishe
   !-----------------------------------------------------------------------
   ! Suppressed (or enhanced) Wind-Induced Surface Heat Exchange (SWISHE).
   !
   ! Conditionally modifies the surface latent heat, sensible heat and water
   ! vapor fluxes in cam_in, following the rule in CM2.5
   ! src/coupler/surface_flux.F90 (Rios et al.).
   !
   ! A column is triggered when the weighted sum of the tests
   !    |relative vorticity(850)| >= threshold_vort850
   !    RH(500/700/850)           >= threshold_rh500/700/850
   ! reaches weight_sum.  In triggered ocean columns the fluxes are multiplied
   ! by U_eff/U, where U is the 10 m wind speed (U10).
   !
   ! The fluxes are changed in CAM only, so the ocean does not see the change.
   ! Use with prescribed SST.  Implemented for the FV dycore, which supplies
   ! the vorticity (see dynamics/fv/dp_coupling.F90).
   !-----------------------------------------------------------------------

   use shr_kind_mod,     only: r8 => shr_kind_r8, cl => shr_kind_cl
   use ppgrid,           only: pcols, pver, begchunk, endchunk
   use camsrfexch,       only: cam_in_t
   use physics_types,    only: physics_state
   use cam_abortutils,   only: endrun
   use cam_logfile,      only: iulog
   use spmd_utils,       only: masterproc

   implicit none
   private

   public :: swishe_readnl
   public :: swishe_init
   public :: swishe_run

   ! .true. if either flux modification switch is on
   logical, public, protected :: swishe_active = .false.

   ! Relative vorticity (1/s) at cell centers, filled by d_p_coupling
   real(r8), public, allocatable :: swishe_vort(:,:,:)  ! (pcols,pver,begchunk:endchunk)

   ! Namelist variables
   logical  :: modification_flux_q = .false.    ! modify latent heat and water vapor fluxes
   logical  :: modification_flux_t = .false.    ! modify sensible heat flux
   real(r8) :: modification_factor = 1.0_r8     ! <= 1 suppresses, > 1 enhances
   real(r8) :: threshold_vort850   = 1.e-4_r8   ! 1/s
   real(r8) :: threshold_rh500     = 60._r8     ! percent
   real(r8) :: threshold_rh700     = 70._r8     ! percent
   real(r8) :: threshold_rh850     = 75._r8     ! percent
   real(r8) :: weight_vort850      = 1.0_r8
   real(r8) :: weight_rh500        = 0.5_r8
   real(r8) :: weight_rh700        = 0.5_r8
   real(r8) :: weight_rh850        = 0.5_r8
   real(r8) :: weight_sum          = 2.5_r8
   real(r8) :: w_cddt              = 7.5_r8     ! m/s, start of wind cap
   real(r8) :: wcap_cddt           = 12.0_r8    ! m/s, start of linear decrease
   real(r8) :: w0_cddt             = 15.0_r8    ! m/s, wmin_ddt above this
   real(r8) :: wmin_ddt            = 0.0_r8     ! m/s
   logical  :: threshold_sst       = .false.    ! restrict to warm SST
   real(r8) :: sst_cddt            = 25.0_r8    ! degC, full modification above this
   real(r8) :: dsst_ddt            = 1.0_r8     ! K, width of SST taper below sst_cddt

   ! Minimum ocean fraction for a column to be modified
   real(r8), parameter :: min_ocnfrac = 0.5_r8

contains

!=========================================================================

subroutine swishe_readnl(nlfile)

   use namelist_utils, only: find_group_name
   use spmd_utils,     only: mpicom, mstrid=>masterprocid, mpi_logical, mpi_real8
   use phys_control,   only: cam_physpkg_is
   use dycore,         only: dycore_is

   character(len=*), intent(in) :: nlfile

   integer :: unitn, ierr
   character(len=*), parameter :: sub = 'swishe_readnl'

   namelist /swishe_nl/ modification_flux_q, modification_flux_t, modification_factor, &
        threshold_vort850, threshold_rh500, threshold_rh700, threshold_rh850,          &
        weight_vort850, weight_rh500, weight_rh700, weight_rh850, weight_sum,          &
        w_cddt, wcap_cddt, w0_cddt, wmin_ddt, threshold_sst, sst_cddt, dsst_ddt
   !----------------------------------------------------------------------

   if (masterproc) then
      open(newunit=unitn, file=trim(nlfile), status='old')
      call find_group_name(unitn, 'swishe_nl', status=ierr)
      if (ierr == 0) then
         read(unitn, swishe_nl, iostat=ierr)
         if (ierr /= 0) call endrun(sub//': ERROR reading namelist swishe_nl')
      end if
      close(unitn)
   end if

   call mpi_bcast(modification_flux_q, 1, mpi_logical, mstrid, mpicom, ierr)
   call mpi_bcast(modification_flux_t, 1, mpi_logical, mstrid, mpicom, ierr)
   call mpi_bcast(threshold_sst,       1, mpi_logical, mstrid, mpicom, ierr)
   call mpi_bcast(modification_factor, 1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(threshold_vort850,   1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(threshold_rh500,     1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(threshold_rh700,     1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(threshold_rh850,     1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(weight_vort850,      1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(weight_rh500,        1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(weight_rh700,        1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(weight_rh850,        1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(weight_sum,          1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(w_cddt,              1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(wcap_cddt,           1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(w0_cddt,             1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(wmin_ddt,            1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(sst_cddt,            1, mpi_real8,   mstrid, mpicom, ierr)
   call mpi_bcast(dsst_ddt,            1, mpi_real8,   mstrid, mpicom, ierr)

   swishe_active = modification_flux_q .or. modification_flux_t
   if (.not. swishe_active) return

   if (.not. dycore_is('LR')) call endrun(sub//': SWISHE requires the FV dycore')
   if (cam_physpkg_is('cam7')) call endrun(sub//': SWISHE is not implemented for cam7 physics')
   if (modification_factor < 0._r8) call endrun(sub//': modification_factor must be >= 0')
   if (wmin_ddt < 0._r8 .or. wmin_ddt > w_cddt .or. w_cddt > wcap_cddt .or. wcap_cddt > w0_cddt) then
      call endrun(sub//': need 0 <= wmin_ddt <= w_cddt <= wcap_cddt <= w0_cddt')
   end if

   if (masterproc) then
      write(iulog, swishe_nl)
   end if

end subroutine swishe_readnl

!=========================================================================

subroutine swishe_init()

   use cam_history, only: addfld, horiz_only

   integer :: ierr
   !----------------------------------------------------------------------

   if (.not. swishe_active) return

   allocate(swishe_vort(pcols,pver,begchunk:endchunk), stat=ierr)
   if (ierr /= 0) call endrun('swishe_init: failed to allocate swishe_vort')
   swishe_vort(:,:,:) = 0._r8

   call addfld('SWISHE_TRIG',    horiz_only, 'A', '1',       'SWISHE trigger conditions met over ocean')
   call addfld('SWFQ',           horiz_only, 'A', '1',       'SWISHE fractional reduction of moisture flux wind')
   call addfld('SWISHE_VORT850', horiz_only, 'A', '1/s',     'Relative vorticity at 850 hPa used by SWISHE')
   call addfld('SWISHE_RH500',   horiz_only, 'A', 'percent', 'Relative humidity at 500 hPa used by SWISHE')
   call addfld('SWISHE_RH700',   horiz_only, 'A', 'percent', 'Relative humidity at 700 hPa used by SWISHE')
   call addfld('SWISHE_RH850',   horiz_only, 'A', 'percent', 'Relative humidity at 850 hPa used by SWISHE')
   call addfld('LHFLX_ORIG',     horiz_only, 'A', 'W/m2',    'Surface latent heat flux before SWISHE')
   call addfld('SHFLX_ORIG',     horiz_only, 'A', 'W/m2',    'Surface sensible heat flux before SWISHE')
   call addfld('QFLX_ORIG',      horiz_only, 'A', 'kg/m2/s', 'Surface water flux before SWISHE')

end subroutine swishe_init

!=========================================================================

subroutine swishe_run(state, cam_in)

   use wv_saturation,    only: qsat
   use interpolate_data, only: vertinterp
   use cam_history,      only: outfld
   use physconst,        only: tmelt

   type(physics_state), intent(in)    :: state
   type(cam_in_t),      intent(inout) :: cam_in

   integer  :: i, k, ncol, lchnk
   real(r8) :: es(pcols), qs(pcols)
   real(r8) :: relhum(pcols,pver)
   real(r8) :: rh500(pcols), rh700(pcols), rh850(pcols), vort850(pcols)
   real(r8) :: trigger(pcols), swfq(pcols)
   real(r8) :: score, u10, ueff, ratio
   !----------------------------------------------------------------------

   if (.not. swishe_active) return

   lchnk = state%lchnk
   ncol  = state%ncol

   do k = 1, pver
      call qsat(state%t(1:ncol,k), state%pmid(1:ncol,k), es(1:ncol), qs(1:ncol), ncol)
      relhum(:ncol,k) = state%q(:ncol,k,1) / qs(:ncol) * 100._r8
   end do

   call vertinterp(ncol, pcols, pver, state%pmid, 50000._r8, relhum, rh500)
   call vertinterp(ncol, pcols, pver, state%pmid, 70000._r8, relhum, rh700)
   call vertinterp(ncol, pcols, pver, state%pmid, 85000._r8, relhum, rh850)
   call vertinterp(ncol, pcols, pver, state%pmid, 85000._r8, swishe_vort(:,:,lchnk), vort850)

   call outfld('LHFLX_ORIG', cam_in%lhf,       pcols, lchnk)
   call outfld('SHFLX_ORIG', cam_in%shf,       pcols, lchnk)
   call outfld('QFLX_ORIG',  cam_in%cflx(:,1), pcols, lchnk)

   trigger(:ncol) = 0._r8
   swfq(:ncol)    = 0._r8

   do i = 1, ncol
      score = 0._r8
      if (abs(vort850(i)) >= threshold_vort850) score = score + weight_vort850
      if (rh500(i) >= threshold_rh500)          score = score + weight_rh500
      if (rh700(i) >= threshold_rh700)          score = score + weight_rh700
      if (rh850(i) >= threshold_rh850)          score = score + weight_rh850

      if (score < weight_sum) cycle
      if (cam_in%ocnfrac(i) < min_ocnfrac) cycle

      trigger(i) = 1._r8

      u10 = cam_in%u10(i)
      if (u10 <= 0._r8) cycle

      ueff = effective_wind(u10)

      ! Taper toward the unmodified wind over cool SST
      if (threshold_sst) ueff = u10 + sst_weight(cam_in%sst(i) - tmelt) * (ueff - u10)

      ratio = ueff / u10

      if (modification_flux_q) then
         cam_in%lhf(i)    = ratio * cam_in%lhf(i)
         cam_in%cflx(i,1) = ratio * cam_in%cflx(i,1)
         swfq(i)          = 1._r8 - ratio
      end if
      if (modification_flux_t) then
         cam_in%shf(i) = ratio * cam_in%shf(i)
      end if
   end do

   call outfld('SWISHE_TRIG',    trigger, pcols, lchnk)
   call outfld('SWFQ',           swfq,    pcols, lchnk)
   call outfld('SWISHE_VORT850', vort850, pcols, lchnk)
   call outfld('SWISHE_RH500',   rh500,   pcols, lchnk)
   call outfld('SWISHE_RH700',   rh700,   pcols, lchnk)
   call outfld('SWISHE_RH850',   rh850,   pcols, lchnk)

end subroutine swishe_run

!=========================================================================

pure function effective_wind(u) result(ueff)

   ! Wind speed to be used in place of u in a triggered column

   real(r8), intent(in) :: u
   real(r8) :: ueff
   real(r8) :: ucap
   !----------------------------------------------------------------------

   if (modification_factor > 1._r8) then
      ! Enhancement applies only to strong winds
      ueff = u
      if (u > w0_cddt) ueff = modification_factor * u
      return
   end if

   ! Suppression: capped wind (the modification_factor = 0 limit)
   if (u > w0_cddt) then
      ucap = wmin_ddt
   else if (u > wcap_cddt) then
      ucap = w_cddt - (u - wcap_cddt)*(w_cddt - wmin_ddt)/(w0_cddt - wcap_cddt)
   else if (u > w_cddt) then
      ucap = w_cddt
   else
      ucap = u
   end if

   ! Equals ucap + modification_factor*(u - ucap), written so that a factor of 1
   ! returns u exactly
   ueff = u - (1._r8 - modification_factor)*(u - ucap)

end function effective_wind

!=========================================================================

pure function sst_weight(sst_c) result(alpha)

   ! 0 below sst_cddt - dsst_ddt, 1 above sst_cddt, linear in between

   real(r8), intent(in) :: sst_c   ! degC
   real(r8) :: alpha
   !----------------------------------------------------------------------

   if (sst_c >= sst_cddt) then
      alpha = 1._r8
   else if (sst_c <= sst_cddt - dsst_ddt) then
      alpha = 0._r8
   else
      alpha = (sst_c - sst_cddt + dsst_ddt)/dsst_ddt
   end if

end function sst_weight

!=========================================================================

end module swishe
