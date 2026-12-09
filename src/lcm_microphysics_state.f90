!> Shared LCM microphysics state for physical-process history and diagnostics.
!!
!! Transported thermodynamic history is supplied by the host before process
!! calls. Raw process increments are diagnostic state with a separate reset
!! lifecycle. Working temperature and vapor retain changes between processes;
!! lcm_coupling populates these arrays from host input before process calls.
module lcm_microphysics_state
   use iso_fortran_env, only: real64
   use lcm_config_state, only: config_state
   use lcm_grid_state, only: grid_state

   implicit none
   private

   public :: lcm_initialize_microphysics_state
   public :: lcm_set_thermodynamic_history
   public :: lcm_get_cell_mean_history
   public :: lcm_reset_condensation_diagnostics
   public :: lcm_reset_microphysics_diagnostics
   public :: diagnostics_ready, diagnostic_step_count, diagnostic_elapsed_time
   public :: lcm_add_condensation_diagnostics
   public :: condensation_mass, evaporation_mass, activation_weight, deactivation_weight
   public :: breakup_number, breakup_number_profile
   public :: coalescence_mass, coal_prof, aut_prof, acc_prof
   public :: icebreak_number, icebrk_prof
   public :: aggregation_mass, agg_prof
   public :: shattering_number, ds_prof
   public :: d2_number, d2_prof
   public :: riming_mass, rime_splinter_number, rim_prof, frz_prof, rs_prof
   public :: liquid_sedimentation_flux, ice_sedimentation_flux
   public :: cold_sedimentation_flux, warm_sedimentation_flux, sfx_prof, precsfc, prec_xy
   public :: tabs_LCM, qv_LCM, absolute_supersaturation, relative_supersaturation, last_temperature

   real(real64), allocatable :: transported_temperature(:,:,:)
   real(real64), allocatable :: transported_pressure(:,:,:)
   real(real64), allocatable :: transported_qv(:,:,:)

   ! Shared working fields: seed once before processes, then retain their changes.
   real(real64), allocatable :: tabs_LCM(:,:,:), qv_LCM(:,:,:)
   real(real64), allocatable :: absolute_supersaturation(:,:,:), relative_supersaturation(:,:,:)
   real(real64), allocatable :: last_temperature(:,:,:)

   integer, protected, save :: diagnostic_step_count = 0
   real(real64), protected, save :: diagnostic_elapsed_time = 0.0_real64
   logical, protected, save :: diagnostics_ready = .false.
   logical, save :: previous_averaging = .false.
   integer, save :: previous_interval = 1

   ! Raw cell increments; retained across the averaging window when enabled.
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
   real(real64), allocatable :: d2_number(:,:,:), d2_prof(:)
   real(real64), allocatable :: riming_mass(:,:,:), rime_splinter_number(:,:,:)
   real(real64), allocatable :: rim_prof(:), frz_prof(:), rs_prof(:)

   ! SAM micro_field slots ipl, ipi, ipcold, ipwarm: raw mass times settling speed.
   real(real64), allocatable :: liquid_sedimentation_flux(:,:,:), ice_sedimentation_flux(:,:,:)
   real(real64), allocatable :: cold_sedimentation_flux(:,:,:), warm_sedimentation_flux(:,:,:)
   real(real64), allocatable :: sfx_prof(:), precsfc(:,:), prec_xy(:,:)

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
      allocate(d2_number(nx,ny,nz), d2_prof(nz))
      d2_number = 0.0_real64
      d2_prof = 0.0_real64
      allocate(riming_mass(nx,ny,nz), rime_splinter_number(nx,ny,nz), rim_prof(nz), frz_prof(nz), rs_prof(nz))
      riming_mass = 0.0_real64
      rime_splinter_number = 0.0_real64
      rim_prof = 0.0_real64
      frz_prof = 0.0_real64
      rs_prof = 0.0_real64
      allocate(liquid_sedimentation_flux(nx,ny,nz), ice_sedimentation_flux(nx,ny,nz), &
               cold_sedimentation_flux(nx,ny,nz), warm_sedimentation_flux(nx,ny,nz), &
               sfx_prof(nz), precsfc(nx,ny), prec_xy(nx,ny))
      liquid_sedimentation_flux = 0.0_real64
      ice_sedimentation_flux = 0.0_real64
      cold_sedimentation_flux = 0.0_real64
      warm_sedimentation_flux = 0.0_real64
      sfx_prof = 0.0_real64
      precsfc = 0.0_real64
      prec_xy = 0.0_real64
      allocate(tabs_LCM(nx,ny,nz), qv_LCM(nx,ny,nz), last_temperature(nx,ny,nz), &
               absolute_supersaturation(nx,ny,nz), relative_supersaturation(nx,ny,nz))
   end subroutine lcm_initialize_microphysics_state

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

   !> Start a physics step, retaining cell budgets until their interval ends.
   subroutine lcm_reset_microphysics_diagnostics(time_step)
      real(real64), intent(in) :: time_step
      logical :: new_interval

      if (time_step <= 0.0_real64) error stop 'LCM diagnostic timestep must be positive'
      new_interval = .not. config_state%avg_micro_flag .or. diagnostic_step_count == 0 .or. &
         diagnostics_ready .or. (config_state%avg_micro_flag .neqv. previous_averaging) .or. &
         config_state%nsave3D_mod /= previous_interval
      if (new_interval) then
         call lcm_reset_condensation_diagnostics()
         breakup_number = 0.0_real64
         coalescence_mass = 0.0_real64
         icebreak_number = 0.0_real64
         aggregation_mass = 0.0_real64
         shattering_number = 0.0_real64
         d2_number = 0.0_real64
         riming_mass = 0.0_real64
         rime_splinter_number = 0.0_real64
         liquid_sedimentation_flux = 0.0_real64
         ice_sedimentation_flux = 0.0_real64
         cold_sedimentation_flux = 0.0_real64
         warm_sedimentation_flux = 0.0_real64
         diagnostic_step_count = 0
         diagnostic_elapsed_time = 0.0_real64
      endif

      ! SAM's vertical profiles always describe the current timestep.
      breakup_number_profile = 0.0_real64
      coal_prof = 0.0_real64
      aut_prof = 0.0_real64
      acc_prof = 0.0_real64
      icebrk_prof = 0.0_real64
      agg_prof = 0.0_real64
      ds_prof = 0.0_real64
      d2_prof = 0.0_real64
      rim_prof = 0.0_real64
      frz_prof = 0.0_real64
      rs_prof = 0.0_real64
      sfx_prof = 0.0_real64
      precsfc = 0.0_real64
      prec_xy = 0.0_real64

      diagnostic_step_count = diagnostic_step_count + 1
      diagnostic_elapsed_time = diagnostic_elapsed_time + time_step
      diagnostics_ready = .not. config_state%avg_micro_flag .or. &
         diagnostic_step_count == config_state%nsave3D_mod
      previous_averaging = config_state%avg_micro_flag
      previous_interval = config_state%nsave3D_mod
   end subroutine lcm_reset_microphysics_diagnostics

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

end module lcm_microphysics_state
