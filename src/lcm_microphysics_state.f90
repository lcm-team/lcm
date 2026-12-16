!> Shared LCM microphysics state for physical-process history and diagnostics.
!!
!! Transported thermodynamic history is supplied by the host before process
!! calls. Raw process increments are diagnostic state with a separate reset
!! lifecycle. Working temperature and vapor retain changes between processes;
!! lcm_coupling populates these arrays from host input before process calls.
!! Arrays and metadata are owned by lcm_fields; this module manages their lifecycle.
module lcm_microphysics_state
   use iso_fortran_env, only: real64
   use lcm_fields, only: fields, lcm_set_field, lcm_allocate_field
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

   integer, protected, save :: diagnostic_step_count = 0
   real(real64), protected, save :: diagnostic_elapsed_time = 0.0_real64
   logical, protected, save :: diagnostics_ready = .false.
   logical, save :: previous_averaging = .false.
   integer, save :: previous_interval = 1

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
      call lcm_set_field(fields%transported_temperature, temperature)
      call lcm_set_field(fields%transported_pressure, pressure)
      call lcm_set_field(fields%transported_qv, qv)
   end subroutine lcm_set_thermodynamic_history

   !> Allocate process history and diagnostic accumulators during LCM init.
   subroutine lcm_initialize_microphysics_state()
      if (allocated(fields%condensation_mass%values)) then
         error stop 'LCM microphysics state has already been initialized'
      endif
      if (.not. config_state%switch_lem_micro .and. .not. allocated(fields%transported_temperature%values)) then
         error stop 'LCM non-LEM microphysics requires transported thermodynamic history'
      endif
      call lcm_allocate_field(fields%condensation_mass)
      call lcm_allocate_field(fields%evaporation_mass)
      call lcm_allocate_field(fields%activation_weight)
      call lcm_allocate_field(fields%deactivation_weight)
      call lcm_allocate_field(fields%tabs_LCM)
      call lcm_allocate_field(fields%qv_LCM)
      call lcm_allocate_field(fields%last_temperature)
      call lcm_allocate_field(fields%absolute_supersaturation)
      call lcm_allocate_field(fields%relative_supersaturation)
      call lcm_allocate_field(fields%breakup_number, initial_value=0.0_real64)
      call lcm_allocate_field(fields%coalescence_mass, initial_value=0.0_real64)
      call lcm_allocate_field(fields%icebreak_number, initial_value=0.0_real64)
      call lcm_allocate_field(fields%aggregation_mass, initial_value=0.0_real64)
      call lcm_allocate_field(fields%shattering_number, initial_value=0.0_real64)
      call lcm_allocate_field(fields%d2_number, initial_value=0.0_real64)
      call lcm_allocate_field(fields%riming_mass, initial_value=0.0_real64)
      call lcm_allocate_field(fields%rime_splinter_number, initial_value=0.0_real64)
      call lcm_allocate_field(fields%breakup_number_profile, initial_value=0.0_real64)
      call lcm_allocate_field(fields%coal_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%aut_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%acc_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%icebrk_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%agg_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%ds_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%d2_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%rim_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%frz_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%rs_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%liquid_sedimentation_flux, initial_value=0.0_real64)
      call lcm_allocate_field(fields%ice_sedimentation_flux, initial_value=0.0_real64)
      call lcm_allocate_field(fields%cold_sedimentation_flux, initial_value=0.0_real64)
      call lcm_allocate_field(fields%warm_sedimentation_flux, initial_value=0.0_real64)
      call lcm_allocate_field(fields%sfx_prof, initial_value=0.0_real64)
      call lcm_allocate_field(fields%precsfc, initial_value=0.0_real64)
      call lcm_allocate_field(fields%prec_xy, initial_value=0.0_real64)
      call lcm_reset_condensation_diagnostics()
   end subroutine lcm_initialize_microphysics_state

   !> Return the host-supplied transported previous state for non-LEM growth.
   subroutine lcm_get_cell_mean_history(i, j, k, temperature, pressure, qv)
      integer, intent(in) :: i, j, k
      real(real64), intent(out) :: temperature, pressure, qv

      if (.not. allocated(fields%transported_temperature%values)) then
         error stop 'LCM non-LEM microphysics requires transported thermodynamic history'
      endif
      temperature = fields%transported_temperature%values(i,j,k)
      pressure = fields%transported_pressure%values(i,j,k)
      qv = fields%transported_qv%values(i,j,k)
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
         fields%breakup_number%values = 0.0_real64
         fields%coalescence_mass%values = 0.0_real64
         fields%icebreak_number%values = 0.0_real64
         fields%aggregation_mass%values = 0.0_real64
         fields%shattering_number%values = 0.0_real64
         fields%d2_number%values = 0.0_real64
         fields%riming_mass%values = 0.0_real64
         fields%rime_splinter_number%values = 0.0_real64
         fields%liquid_sedimentation_flux%values = 0.0_real64
         fields%ice_sedimentation_flux%values = 0.0_real64
         fields%cold_sedimentation_flux%values = 0.0_real64
         fields%warm_sedimentation_flux%values = 0.0_real64
         diagnostic_step_count = 0
         diagnostic_elapsed_time = 0.0_real64
      endif

      ! SAM's vertical profiles always describe the current timestep.
      fields%breakup_number_profile%values(1,1,:) = 0.0_real64
      fields%coal_prof%values(1,1,:) = 0.0_real64
      fields%aut_prof%values(1,1,:) = 0.0_real64
      fields%acc_prof%values(1,1,:) = 0.0_real64
      fields%icebrk_prof%values(1,1,:) = 0.0_real64
      fields%agg_prof%values(1,1,:) = 0.0_real64
      fields%ds_prof%values(1,1,:) = 0.0_real64
      fields%d2_prof%values(1,1,:) = 0.0_real64
      fields%rim_prof%values(1,1,:) = 0.0_real64
      fields%frz_prof%values(1,1,:) = 0.0_real64
      fields%rs_prof%values(1,1,:) = 0.0_real64

      ! Sedimentation profile and bottom-layer diagnostics also describe one step.
      fields%sfx_prof%values = 0.0_real64
      fields%precsfc%values = 0.0_real64
      fields%prec_xy%values = 0.0_real64

      diagnostic_step_count = diagnostic_step_count + 1
      diagnostic_elapsed_time = diagnostic_elapsed_time + time_step
      diagnostics_ready = .not. config_state%avg_micro_flag .or. &
         diagnostic_step_count == config_state%nsave3D_mod
      previous_averaging = config_state%avg_micro_flag
      previous_interval = config_state%nsave3D_mod
   end subroutine lcm_reset_microphysics_diagnostics

   subroutine lcm_reset_condensation_diagnostics()
      if (.not. allocated(fields%condensation_mass%values)) then
         error stop 'LCM microphysics diagnostics have not been allocated'
      endif
      fields%condensation_mass%values = 0.0_real64
      fields%evaporation_mass%values = 0.0_real64
      fields%activation_weight%values = 0.0_real64
      fields%deactivation_weight%values = 0.0_real64
   end subroutine lcm_reset_condensation_diagnostics

   subroutine lcm_add_condensation_diagnostics(i, j, k, condensation, &
                                                evaporation, activation, deactivation)
      integer, intent(in) :: i, j, k
      real(real64), intent(in) :: condensation, evaporation
      real(real64), intent(in) :: activation, deactivation

      if (.not. allocated(fields%condensation_mass%values)) then
         error stop 'LCM microphysics diagnostics have not been allocated'
      endif
      if (i < 1 .or. i > size(fields%condensation_mass%values,1) .or. &
          j < 1 .or. j > size(fields%condensation_mass%values,2) .or. &
          k < 1 .or. k > size(fields%condensation_mass%values,3)) then
         error stop 'LCM microphysics diagnostic index is outside the local grid'
      endif
      fields%condensation_mass%values(i,j,k) = fields%condensation_mass%values(i,j,k) + condensation
      fields%evaporation_mass%values(i,j,k) = fields%evaporation_mass%values(i,j,k) + evaporation
      fields%activation_weight%values(i,j,k) = fields%activation_weight%values(i,j,k) + activation
      fields%deactivation_weight%values(i,j,k) = fields%deactivation_weight%values(i,j,k) + deactivation
   end subroutine lcm_add_condensation_diagnostics

end module lcm_microphysics_state
