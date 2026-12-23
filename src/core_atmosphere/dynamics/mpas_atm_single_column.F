! Copyright (c) 2026, The University Corporation for Atmospheric Research (UCAR).
!
! Unless noted otherwise source code is licensed under the BSD license.
! Additional copyright and license information can be found in the LICENSE file
! distributed with this code, or at http://mpas-dev.github.com/license.html
!
!==================================================================================================
 module mpas_atm_single_column
!==================================================================================================
! Keep every column of a doubly periodic planar domain the same, so that the domain acts as a
! single column.
!
! Identical columns with identical forcing should stay identical, but round-off makes them differ
! by one part in 10^15 or so after a single step. In a conditionally unstable atmosphere the
! dynamics amplifies those differences: with full physics over a 300-K ocean they reach 1 K within
! about 12 hours, after which the domain is resolving overturning between its cells and is no
! longer a single column.
!
! With config_single_column = .true., the prognostic fields are replaced by their horizontal means
! once per time step, after the dynamics and before the physics that follows it. All cells are
! given the same bits, so the physics cannot make them differ either. The mean vertical velocity is
! kept. It is not in general zero: heating a column expands it. Since the columns only ever differ
! by round-off, the averaging changes the solution by round-off, and leaves the horizontal means of
! mass, moisture, and momentum as they were.

 use mpas_kind_types, only : RKIND, StrKIND
 use mpas_derived_types, only : block_type, dm_info, mpas_pool_type, MPAS_LOG_ERR, MPAS_LOG_CRIT
 use mpas_pool_routines, only : mpas_pool_get_array, mpas_pool_get_config, mpas_pool_get_dimension, &
                                mpas_pool_get_subpool
 use mpas_dmpar, only : mpas_dmpar_sum_real_array, mpas_dmpar_max_real, mpas_dmpar_min_real
 use mpas_log, only : mpas_log_write

 implicit none

 private

 public :: single_column_check, &
           single_column_average, &
           single_column_average_winds

 contains


!==================================================================================================
 subroutine single_column_check(dminfo, block)
!==================================================================================================
! Stop if the domain cannot act as a single column: if it is not a doubly periodic plane, or if its
! columns differ to begin with, in which case averaging them would hide a mistake in the setup.
! Also stop if the options for the surface do not fit the kind of surface, since the model would
! otherwise run with a land temperature that never changes, or with a slab ocean that does nothing.

      implicit none

      type (dm_info), intent(in) :: dminfo
      type (block_type), intent(inout) :: block

      type (mpas_pool_type), pointer :: mesh, state, sfc_input
      logical, pointer :: on_a_sphere, is_periodic, config_apply_lbcs, config_slab_ocean
      character (len=StrKIND), pointer :: config_lsm_scheme, config_sfclayer_scheme
      integer, dimension(:), pointer :: landmask
      integer, pointer :: nCellsSolve, nVertLevels
      real (kind=RKIND), dimension(:,:), pointer :: theta_m, zgrid
      real (kind=RKIND) :: spread_theta, spread_z
      integer :: k

#ifdef MPAS_OPENACC
      call mpas_log_write('config_single_column is not supported in OpenACC builds.', messageType=MPAS_LOG_CRIT)
#endif

      call mpas_pool_get_subpool(block % structs, 'mesh', mesh)
      call mpas_pool_get_subpool(block % structs, 'state', state)
      call mpas_pool_get_config(mesh, 'on_a_sphere', on_a_sphere)
      call mpas_pool_get_config(mesh, 'is_periodic', is_periodic)
      call mpas_pool_get_config(block % configs, 'config_apply_lbcs', config_apply_lbcs)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(mesh, 'nVertLevels', nVertLevels)
      call mpas_pool_get_array(mesh, 'zgrid', zgrid)
      call mpas_pool_get_array(state, 'theta_m', theta_m, 1)

      if (on_a_sphere .or. .not. is_periodic .or. config_apply_lbcs) then
         call mpas_log_write('config_single_column requires a doubly periodic planar mesh.', &
                             messageType=MPAS_LOG_CRIT)
      end if

      spread_theta = 0.0_RKIND
      spread_z = 0.0_RKIND
      do k = 1, nVertLevels
         spread_theta = max(spread_theta, global_spread(dminfo, theta_m(k,1:nCellsSolve)))
         spread_z = max(spread_z, global_spread(dminfo, zgrid(k,1:nCellsSolve)))
      end do
      if (spread_theta > 1.0e-2_RKIND .or. spread_z > 1.0e-1_RKIND) then
         call mpas_log_write('config_single_column requires all columns to start out the same, but they differ', &
                             messageType=MPAS_LOG_ERR)
         call mpas_log_write('by up to $r K in theta_m and $r m in the heights of the levels.', &
                             realArgs=[spread_theta, spread_z], messageType=MPAS_LOG_CRIT)
      end if

#ifdef DO_PHYSICS
      call mpas_pool_get_subpool(block % structs, 'sfc_input', sfc_input)
      call mpas_pool_get_array(sfc_input, 'landmask', landmask)
      call mpas_pool_get_config(block % configs, 'config_lsm_scheme', config_lsm_scheme)
      call mpas_pool_get_config(block % configs, 'config_sfclayer_scheme', config_sfclayer_scheme)
      call mpas_pool_get_config(block % configs, 'config_slab_ocean', config_slab_ocean)

      if (any(landmask(1:nCellsSolve) == 1)) then
         if (config_slab_ocean) then
            call mpas_log_write('config_slab_ocean = .true. has no effect on a single column over land.', &
                                messageType=MPAS_LOG_CRIT)
         end if
         if (trim(config_lsm_scheme) == 'off' .and. trim(config_sfclayer_scheme) /= 'off') then
            call mpas_log_write('A single column over land requires a land surface scheme: set config_lsm_scheme', &
                                messageType=MPAS_LOG_ERR)
            call mpas_log_write('to sf_noah or sf_noahmp.', messageType=MPAS_LOG_CRIT)
         end if
      end if
#endif

      call mpas_log_write('Running as a single column: horizontal means replace the state in every time step.')

 end subroutine single_column_check


!==================================================================================================
 function global_spread(dminfo, field) result(spread)
!==================================================================================================
! Difference between the largest and smallest values of a field over all tasks.

      implicit none

      type (dm_info), intent(in) :: dminfo
      real (kind=RKIND), dimension(:), intent(in) :: field
      real (kind=RKIND) :: spread

      real (kind=RKIND) :: largest, smallest

      call mpas_dmpar_max_real(dminfo, maxval(field), largest)
      call mpas_dmpar_min_real(dminfo, minval(field), smallest)
      spread = largest - smallest

 end function global_spread


!==================================================================================================
 subroutine single_column_average(dminfo, block, timeLevel)
!==================================================================================================
! Replace the prognostic fields, and the fields derived from them that are carried between time
! steps or used by the physics, by their horizontal means. All owned and halo points are set.
!
! The mean of identical numbers can differ from them in the last bit, so a restart must not repeat
! this for the state that it reads, or it would not reproduce an uninterrupted run exactly.

      implicit none

      type (dm_info), intent(in) :: dminfo
      type (block_type), intent(inout) :: block
      integer, intent(in) :: timeLevel

      type (mpas_pool_type), pointer :: mesh, state, diag, tend_physics
      integer, pointer :: nCells, nEdges, nCellsSolve, nEdgesSolve
      real (kind=RKIND), dimension(:), pointer :: angleEdge
      real (kind=RKIND), dimension(:,:), pointer :: field
      real (kind=RKIND), dimension(:,:,:), pointer :: scalars

      integer :: i
      character (len=32), dimension(3), parameter :: state_fields = [ character(len=32) :: &
            'w', 'theta_m', 'rho_zz' ]
      character (len=32), dimension(5), parameter :: diag_fields = [ character(len=32) :: &
            'rw', 'rtheta_p', 'rho_p', 'exner', 'pressure_p' ]

      call mpas_pool_get_subpool(block % structs, 'mesh', mesh)
      call mpas_pool_get_subpool(block % structs, 'state', state)
      call mpas_pool_get_subpool(block % structs, 'diag', diag)

      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'nEdges', nEdges)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)
      call mpas_pool_get_dimension(mesh, 'nEdgesSolve', nEdgesSolve)
      call mpas_pool_get_array(mesh, 'angleEdge', angleEdge)

      do i = 1, size(state_fields)
         call mpas_pool_get_array(state, trim(state_fields(i)), field, timeLevel)
         call average_cells(dminfo, nCellsSolve, nCells, field)
      end do

      call mpas_pool_get_array(state, 'scalars', scalars, timeLevel)
      do i = 1, size(scalars, dim=1)
         call average_cells(dminfo, nCellsSolve, nCells, scalars(i,:,:))
      end do

      do i = 1, size(diag_fields)
         call mpas_pool_get_array(diag, trim(diag_fields(i)), field)
         call average_cells(dminfo, nCellsSolve, nCells, field)
      end do

#ifdef DO_PHYSICS
      ! The advective tendency that is passed to the convection schemes
      call mpas_pool_get_subpool(block % structs, 'tend_physics', tend_physics)
      nullify(field)
      call mpas_pool_get_array(tend_physics, 'rthdynten', field)
      if (associated(field)) call average_cells(dminfo, nCellsSolve, nCells, field)
#endif

      call mpas_pool_get_array(state, 'u', field, timeLevel)
      call average_edge_normals(dminfo, nEdgesSolve, nEdges, angleEdge, field)
      call mpas_pool_get_array(diag, 'ru', field)
      call average_edge_normals(dminfo, nEdgesSolve, nEdges, angleEdge, field)

 end subroutine single_column_average


!==================================================================================================
 subroutine single_column_average_winds(dminfo, block)
!==================================================================================================
! Replace the winds at cell centers by their horizontal means. They are reconstructed from the
! winds on edges with weights that differ between cells by round-off. This is to be called after
! every reconstruction, including the one at a restart.

      implicit none

      type (dm_info), intent(in) :: dminfo
      type (block_type), intent(inout) :: block

      type (mpas_pool_type), pointer :: mesh, diag
      integer, pointer :: nCells, nCellsSolve
      real (kind=RKIND), dimension(:,:), pointer :: field
      integer :: i
      character (len=32), dimension(5), parameter :: wind_fields = [ character(len=32) :: &
            'uReconstructX', 'uReconstructY', 'uReconstructZ', 'uReconstructZonal', 'uReconstructMeridional' ]

      call mpas_pool_get_subpool(block % structs, 'mesh', mesh)
      call mpas_pool_get_subpool(block % structs, 'diag', diag)
      call mpas_pool_get_dimension(mesh, 'nCells', nCells)
      call mpas_pool_get_dimension(mesh, 'nCellsSolve', nCellsSolve)

      do i = 1, size(wind_fields)
         call mpas_pool_get_array(diag, trim(wind_fields(i)), field)
         call average_cells(dminfo, nCellsSolve, nCells, field)
      end do

 end subroutine single_column_average_winds


!==================================================================================================
 subroutine average_cells(dminfo, nCellsSolve, nCells, field)
!==================================================================================================
! Set a field on cells to its horizontal mean, level by level. The mean is not weighted by area,
! because the cells of a mesh of regular hexagons have equal areas.

      implicit none

      type (dm_info), intent(in) :: dminfo
      integer, intent(in) :: nCellsSolve, nCells
      real (kind=RKIND), dimension(:,:), intent(inout) :: field

      real (kind=RKIND), dimension(size(field,1)+1) :: local, global
      integer :: iCell, nz

      nz = size(field,1)
      local(1:nz) = sum(field(:,1:nCellsSolve), dim=2)
      local(nz+1) = real(nCellsSolve, kind=RKIND)
      call mpas_dmpar_sum_real_array(dminfo, nz+1, local, global)

      do iCell = 1, nCells
         field(:,iCell) = global(1:nz) / global(nz+1)
      end do

 end subroutine average_cells


!==================================================================================================
 subroutine average_edge_normals(dminfo, nEdgesSolve, nEdges, angleEdge, field)
!==================================================================================================
! Set the edge-normal components of a vector field to those of one horizontally uniform vector per
! level: the least-squares fit, which for a mesh of regular hexagons is also the mean.

      implicit none

      type (dm_info), intent(in) :: dminfo
      integer, intent(in) :: nEdgesSolve, nEdges
      real (kind=RKIND), dimension(:), intent(in) :: angleEdge
      real (kind=RKIND), dimension(:,:), intent(inout) :: field

      real (kind=RKIND), dimension(2*size(field,1)+3) :: local, global
      real (kind=RKIND) :: c, s, cc, cs, ss, det
      integer :: iEdge, k, nz

      nz = size(field,1)
      local(:) = 0.0_RKIND
      do iEdge = 1, nEdgesSolve
         c = cos(angleEdge(iEdge))
         s = sin(angleEdge(iEdge))
         local(1:nz) = local(1:nz) + c * field(:,iEdge)
         local(nz+1:2*nz) = local(nz+1:2*nz) + s * field(:,iEdge)
         local(2*nz+1:2*nz+3) = local(2*nz+1:2*nz+3) + [ c*c, c*s, s*s ]
      end do
      call mpas_dmpar_sum_real_array(dminfo, 2*nz+3, local, global)

      cc = global(2*nz+1)
      cs = global(2*nz+2)
      ss = global(2*nz+3)
      det = cc * ss - cs * cs
      do iEdge = 1, nEdges
         c = cos(angleEdge(iEdge))
         s = sin(angleEdge(iEdge))
         do k = 1, nz
            field(k,iEdge) = (c * (ss * global(k) - cs * global(nz+k)) &
                              + s * (cc * global(nz+k) - cs * global(k))) / det
         end do
      end do

 end subroutine average_edge_normals

 end module mpas_atm_single_column
