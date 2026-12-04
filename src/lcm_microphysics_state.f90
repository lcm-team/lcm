!> Shared LCM microphysics state for physical-process history and diagnostics.
!!
!! Transported thermodynamic history is supplied by the host before process
!! calls. Raw process increments are diagnostic state with a separate reset
!! lifecycle. Working temperature and vapor retain changes between processes;
!! lcm_host_fields holds the input snapshot used at the start of each advance.
module lcm_microphysics_state
   use iso_fortran_env, only: real64
   use lcm_config_state, only: config_state
   use lcm_grid_state, only: grid_state
   use lcm_host_fields, only: host_fields
   use lcm_parameters, only: epsv, gravity, specific_heat_dry_air

   implicit none
   private

   public :: lcm_initialize_microphysics_state
   public :: lcm_set_thermodynamic_history
   public :: lcm_get_cell_mean_history
   public :: lcm_reset_condensation_diagnostics
   public :: lcm_add_condensation_diagnostics
   public :: breakup_number, breakup_number_profile
   public :: coalescence_mass, coal_prof, aut_prof, acc_prof
   public :: icebreak_number, icebrk_prof
   public :: aggregation_mass, agg_prof
   public :: shattering_number, ds_prof
   public :: tabs_LCM, qv_LCM, absolute_supersaturation, relative_supersaturation, last_temperature
   public :: lcm_prepare_microphysics_fields
   public :: cell_tabs_lcm, cell_absolute_temperature, qsatw_liquid, esatw_liquid

   real(real64), allocatable :: transported_temperature(:,:,:)
   real(real64), allocatable :: transported_pressure(:,:,:)
   real(real64), allocatable :: transported_qv(:,:,:)

   ! Shared working fields: seed once before processes, then retain their changes.
   real(real64), allocatable :: tabs_LCM(:,:,:), qv_LCM(:,:,:)
   real(real64), allocatable :: absolute_supersaturation(:,:,:), relative_supersaturation(:,:,:)
   real(real64), allocatable :: last_temperature(:,:,:)

   ! Raw per-step increments, retained for a future diagnostics/output reader.
   real(real64), allocatable :: condensation_mass(:,:,:)
   real(real64), allocatable :: evaporation_mass(:,:,:)
   real(real64), allocatable :: activation_weight(:,:,:)
   real(real64), allocatable :: deactivation_weight(:,:,:)
   ! Raw represented fragment numbers, before volume/timestep normalization.
   real(real64), allocatable :: breakup_number(:,:,:)
   real(real64), allocatable :: breakup_number_profile(:)
   ! Raw processed water masses, matching SAM's coalescence diagnostics.
   real(real64), allocatable :: coalescence_mass(:,:,:)
   real(real64), allocatable :: coal_prof(:), aut_prof(:), acc_prof(:)
   real(real64), allocatable :: icebreak_number(:,:,:), icebrk_prof(:)
   real(real64), allocatable :: aggregation_mass(:,:,:), agg_prof(:)
   real(real64), allocatable :: shattering_number(:,:,:), ds_prof(:)

contains

   !> Copy host tracers containing the transported previous state.
   !! Temperature is in K, pressure in Pa, and vapor in the same units as qv.
   !! Supply the advected history again before each advance.
   subroutine lcm_set_thermodynamic_history(temperature, pressure, qv)
      real(real64), intent(in) :: temperature(:,:,:), pressure(:,:,:), qv(:,:,:)
      integer :: local_shape(3)

      if (.not. grid_state%is_set) error stop 'LCM grid must be set before setting history'
      local_shape = [grid_state%grid%nx_local, grid_state%grid%ny_local, grid_state%grid%nz]
      if (any(shape(temperature) /= local_shape) .or. any(shape(pressure) /= local_shape) .or. &
          any(shape(qv) /= local_shape)) then
         error stop 'LCM thermodynamic history field shape does not match the grid'
      endif
      if (.not. allocated(transported_temperature)) allocate(transported_temperature, mold=temperature)
      transported_temperature = temperature
      if (.not. allocated(transported_pressure)) allocate(transported_pressure, mold=pressure)
      transported_pressure = pressure
      if (.not. allocated(transported_qv)) allocate(transported_qv, mold=qv)
      transported_qv = qv
   end subroutine lcm_set_thermodynamic_history

   !> Allocate process history and diagnostic accumulators during LCM init.
   subroutine lcm_initialize_microphysics_state()
      integer :: nx, ny, nz

      if (allocated(condensation_mass)) then
         error stop 'LCM microphysics state has already been initialized'
      endif

      nx = grid_state%grid%nx_local
      ny = grid_state%grid%ny_local
      nz = grid_state%grid%nz
      if (.not. config_state%switch_lem_micro .and. .not. allocated(transported_temperature)) then
         error stop 'LCM non-LEM microphysics requires transported thermodynamic history'
      endif
      allocate(condensation_mass(nx,ny,nz), evaporation_mass(nx,ny,nz), &
               activation_weight(nx,ny,nz), deactivation_weight(nx,ny,nz))
      allocate(breakup_number(nx,ny,nz), breakup_number_profile(nz))
      breakup_number = 0.0_real64
      breakup_number_profile = 0.0_real64
      allocate(coalescence_mass(nx,ny,nz), coal_prof(nz), aut_prof(nz), acc_prof(nz))
      coalescence_mass = 0.0_real64
      coal_prof = 0.0_real64
      aut_prof = 0.0_real64
      acc_prof = 0.0_real64
      allocate(icebreak_number(nx,ny,nz), icebrk_prof(nz))
      icebreak_number = 0.0_real64
      icebrk_prof = 0.0_real64
      allocate(aggregation_mass(nx,ny,nz), agg_prof(nz))
      aggregation_mass = 0.0_real64
      agg_prof = 0.0_real64
      allocate(shattering_number(nx,ny,nz), ds_prof(nz))
      shattering_number = 0.0_real64
      ds_prof = 0.0_real64
      allocate(tabs_LCM(nx,ny,nz), qv_LCM(nx,ny,nz), last_temperature(nx,ny,nz), &
               absolute_supersaturation(nx,ny,nz), relative_supersaturation(nx,ny,nz))
      call lcm_prepare_microphysics_fields()
      last_temperature = tabs_LCM
   end subroutine lcm_initialize_microphysics_state

   !> Begin an advance from host input; never refresh between physical processes.
   subroutine lcm_prepare_microphysics_fields()
      integer :: i, j, k
      real(real64) :: qsat

      if (.not. allocated(tabs_LCM)) error stop 'LCM microphysics state has not been initialized'
      qv_LCM = host_fields%qv%values
      do k = 1, size(tabs_LCM,3)
         tabs_LCM(:,:,k) = host_fields%static_energy%values(:,:,k) - cell_gamaz(k)
         do j = 1, size(tabs_LCM,2)
            do i = 1, size(tabs_LCM,1)
               qsat = qsatw_liquid(tabs_LCM(i,j,k), host_fields%pressure%values(1,1,k))
               absolute_supersaturation(i,j,k) = qv_LCM(i,j,k) - qsat
               relative_supersaturation(i,j,k) = absolute_supersaturation(i,j,k) / qsat
            enddo
         enddo
      enddo
   end subroutine lcm_prepare_microphysics_fields

   !> Return the host-supplied transported previous state for non-LEM growth.
   subroutine lcm_get_cell_mean_history(i, j, k, temperature, pressure, qv)
      integer, intent(in) :: i, j, k
      real(real64), intent(out) :: temperature, pressure, qv

      if (.not. allocated(transported_temperature)) then
         error stop 'LCM non-LEM microphysics requires transported thermodynamic history'
      endif
      temperature = transported_temperature(i,j,k)
      pressure = transported_pressure(i,j,k)
      qv = transported_qv(i,j,k)
   end subroutine lcm_get_cell_mean_history

   subroutine lcm_reset_condensation_diagnostics()
      if (.not. allocated(condensation_mass)) then
         error stop 'LCM microphysics diagnostics have not been allocated'
      endif
      condensation_mass = 0.0_real64
      evaporation_mass = 0.0_real64
      activation_weight = 0.0_real64
      deactivation_weight = 0.0_real64
   end subroutine lcm_reset_condensation_diagnostics

   subroutine lcm_add_condensation_diagnostics(i, j, k, condensation, &
                                                evaporation, activation, deactivation)
      integer, intent(in) :: i, j, k
      real(real64), intent(in) :: condensation, evaporation
      real(real64), intent(in) :: activation, deactivation

      if (.not. allocated(condensation_mass)) then
         error stop 'LCM microphysics diagnostics have not been allocated'
      endif
      if (i < 1 .or. i > size(condensation_mass,1) .or. &
          j < 1 .or. j > size(condensation_mass,2) .or. &
          k < 1 .or. k > size(condensation_mass,3)) then
         error stop 'LCM microphysics diagnostic index is outside the local grid'
      endif
      condensation_mass(i,j,k) = condensation_mass(i,j,k) + condensation
      evaporation_mass(i,j,k) = evaporation_mass(i,j,k) + evaporation
      activation_weight(i,j,k) = activation_weight(i,j,k) + activation
      deactivation_weight(i,j,k) = deactivation_weight(i,j,k) + deactivation
   end subroutine lcm_add_condensation_diagnostics

   real(real64) function cell_tabs_lcm(i, j, k) result(temperature)
      integer, intent(in) :: i
      integer, intent(in) :: j
      integer, intent(in) :: k

      if (allocated(tabs_LCM)) then
         temperature = tabs_LCM(i,j,k)
      else
         ! Temperature is also needed before microphysics state initialization.
         temperature = host_fields%static_energy%values(i,j,k) - cell_gamaz(k)
      endif
   end function cell_tabs_lcm

   real(real64) function cell_absolute_temperature(i, j, k, tabs_lcm) result(temperature)
      integer, intent(in) :: i
      integer, intent(in) :: j
      integer, intent(in) :: k
      real(real64), intent(in) :: tabs_lcm

      temperature = tabs_lcm + cell_gamaz(k)
   end function cell_absolute_temperature

   real(real64) function cell_gamaz(k) result(gamaz)
      integer, intent(in) :: k

      gamaz = gravity / specific_heat_dry_air * grid_state%grid%z_center(k)
   end function cell_gamaz

   real(real64) function qsatw_liquid(temperature, pressure) result(qsatw)
      real(real64), intent(in) :: temperature
      real(real64), intent(in) :: pressure

      real(real64) :: e

      e = esatw_liquid(temperature)
      qsatw = epsv * e / max(pressure - e, 1.0_real64)
   end function qsatw_liquid

   real(real64) function esatw_liquid(temperature) result(esatw)
      real(real64), intent(in) :: temperature

      esatw = 610.94_real64 * &
         exp(17.625_real64 * (temperature - 273.15_real64) / &
             max(temperature - 30.11_real64, 1.0_real64))
   end function esatw_liquid

end module lcm_microphysics_state
