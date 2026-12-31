module vorticity_diag
   ! History field VORT: relative vorticity at FV cell centres, computed from
   ! the D-grid winds with the same stencil as sw_core.F90 (d_sw).

   use shr_kind_mod,     only: r8 => shr_kind_r8
   use dynamics_vars,    only: t_fvdycore_grid
   use cam_history,      only: addfld, outfld, hist_fld_active
   use shr_reprosum_mod, only: shr_reprosum_calc
#if defined( SPMD )
   use mod_comm,         only: mp_send3d, mp_recv3d
#endif

   implicit none
   private
   public :: vorticity_diag_init, vorticity_diag_write, vorticity_compute

contains

   subroutine vorticity_diag_init()
      call addfld('VORT', (/ 'lev' /), 'A', '1/s', 'Relative vorticity', &
                  gridname='fv_centers')
   end subroutine vorticity_diag_init

   subroutine vorticity_diag_write(grid, u, v)
      type(t_fvdycore_grid), intent(in) :: grid
      real(r8), intent(in) :: u(grid%ifirstxy:grid%ilastxy, grid%jfirstxy:grid%jlastxy, grid%km)
      real(r8), intent(in) :: v(grid%ifirstxy:grid%ilastxy, grid%jfirstxy:grid%jlastxy, grid%km)

      real(r8) :: vort(grid%ifirstxy:grid%ilastxy, grid%km, grid%jfirstxy:grid%jlastxy)
      integer :: j, nlon

      if (.not. hist_fld_active('VORT')) return

      call vorticity_compute(grid, u, v, vort)

      nlon = grid%ilastxy - grid%ifirstxy + 1
      do j = grid%jfirstxy, grid%jlastxy
         call outfld('VORT', vort(:,:,j), nlon, j)
      end do

   end subroutine vorticity_diag_write

   ! Must be called by all dynamics tasks (halo exchange and polar sums)
   subroutine vorticity_compute(grid, u, v, vort)
      type(t_fvdycore_grid), intent(in) :: grid
      real(r8), intent(in) :: u(grid%ifirstxy:grid%ilastxy, grid%jfirstxy:grid%jlastxy, grid%km)
      real(r8), intent(in) :: v(grid%ifirstxy:grid%ilastxy, grid%jfirstxy:grid%jlastxy, grid%km)
      real(r8), intent(out) :: vort(grid%ifirstxy:grid%ilastxy, grid%km, grid%jfirstxy:grid%jlastxy)

      real(r8) :: unorth(grid%ifirstxy:grid%ilastxy, grid%km)  ! u at jlastxy+1
      real(r8) :: veast(grid%jfirstxy:grid%jlastxy, grid%km)   ! v at ilastxy+1
      real(r8) :: ucos(grid%ifirstxy:grid%ilastxy, grid%km)
      real(r8) :: usum(grid%km)
      real(r8) :: un, ve

      integer :: i, j, k, im, jm, km, ifirst, ilast, jfirst, jlast, nlon
#if defined( SPMD )
      integer :: iam, npx, dest, src
#endif

      im = grid%im ; jm = grid%jm ; km = grid%km
      ifirst = grid%ifirstxy ; ilast = grid%ilastxy
      jfirst = grid%jfirstxy ; jlast = grid%jlastxy
      nlon = ilast - ifirst + 1

      unorth = 0._r8
      ! Periodic value; correct as it stands when a task holds all longitudes
      do k = 1, km
         do j = jfirst, jlast
            veast(j,k) = v(ifirst,j,k)
         end do
      end do

#if defined( SPMD )
      iam = grid%iam
      npx = grid%nprxy_x

      ! Northern halo row of u (same exchange as d2a3dikj)
      call mp_send3d(grid%commxy, iam-npx, iam+npx, im, jm, km,        &
                     ifirst, ilast, jfirst, jlast, 1, km,              &
                     ifirst, ilast, jfirst, jfirst, 1, km, u)
      call mp_recv3d(grid%commxy, iam+npx, im, jm, km,                 &
                     ifirst, ilast, jlast+1, jlast+1, 1, km,           &
                     ifirst, ilast, jlast+1, jlast+1, 1, km, unorth)

      ! Eastern halo column of v
      if (nlon /= im) then
         dest = grid%myidxy_y*npx + mod(iam+npx-1, npx)
         src  = grid%myidxy_y*npx + mod(iam+1, npx)
         call mp_send3d(grid%commxy, dest, src, im, jm, km,            &
                        ifirst, ilast, jfirst, jlast, 1, km,           &
                        ifirst, ifirst, jfirst, jlast, 1, km, v)
         call mp_recv3d(grid%commxy, src, im, jm, km,                  &
                        ilast+1, ilast+1, jfirst, jlast, 1, km,        &
                        ilast+1, ilast+1, jfirst, jlast, 1, km, veast)
      end if
#endif

      ! Interior cells
      do j = max(jfirst,2), min(jlast,jm-1)
         do k = 1, km
            do i = ifirst, ilast
               if (j < jlast) then
                  un = u(i,j+1,k)
               else
                  un = unorth(i,k)
               end if
               if (i < ilast) then
                  ve = v(i+1,j,k)
               else
                  ve = veast(j,k)
               end if
               vort(i,k,j) = (u(i,j,k)*grid%cose(j) - un*grid%cose(j+1))*grid%cy(j) &
                             + (ve - v(i,j,k))*grid%rdx(j)
            end do
         end do
      end do

      ! Polar caps: circulation around the cap divided by its area
      if (jfirst == 1) then
         do k = 1, km
            do i = ifirst, ilast
               ucos(i,k) = u(i,2,k)*grid%cose(2)
            end do
         end do
         call shr_reprosum_calc(ucos, usum, nlon, nlon, km, gbl_count=im, &
                                commid=grid%commxy_x)
         do k = 1, km
            vort(:,k,1) = -usum(k)*grid%rdy*grid%rcap
         end do
      end if

      if (jlast == jm) then
         do k = 1, km
            do i = ifirst, ilast
               ucos(i,k) = u(i,jm,k)*grid%cose(jm)
            end do
         end do
         call shr_reprosum_calc(ucos, usum, nlon, nlon, km, gbl_count=im, &
                                commid=grid%commxy_x)
         do k = 1, km
            vort(:,k,jm) = usum(k)*grid%rdy*grid%rcap
         end do
      end if

   end subroutine vorticity_compute

end module vorticity_diag
