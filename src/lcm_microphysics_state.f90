!> Shared LCM microphysics state for physical-process history and diagnostics.
!!
!! Transported thermodynamic history is supplied by the host before process
!! calls. Raw process increments are diagnostic state with a separate reset
!! lifecycle. All field arrays and their metadata are owned by lcm_fields;
!! this module manages the history and diagnostic lifecycle.
module lcm_microphysics_state
   use iso_fortran_env, only: real64
   use lcm_fields, only: fields, lcm_set_field
   use lcm_config_state, only: config_state
   use lcm_grid_state, only: grid_state

   implicit none
   private

   public :: lcm_initialize_microphysics_state
   public :: lcm_set_thermodynamic_history
   public :: lcm_get_cell_mean_history
   public :: lcm_reset_condensation_diagnostics
   public :: lcm_add_condensation_diagnostics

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
      integer :: nx, ny, nz

      if (allocated(fields%condensation_mass%values)) then
         error stop 'LCM microphysics state has already been initialized'
      endif

      nx = grid_state%grid%nx_local
      ny = grid_state%grid%ny_local
      nz = grid_state%grid%nz
      if (.not. config_state%switch_lem_micro .and. .not. allocated(fields%transported_temperature%values)) then
         error stop 'LCM non-LEM microphysics requires transported thermodynamic history'
      endif
      allocate(fields%condensation_mass%values(nx,ny,nz), fields%evaporation_mass%values(nx,ny,nz), &
               fields%activation_weight%values(nx,ny,nz), fields%deactivation_weight%values(nx,ny,nz))
      allocate(fields%tabs_LCM%values(nx,ny,nz), fields%qv_LCM%values(nx,ny,nz), &
               fields%absolute_supersaturation%values(nx,ny,nz), fields%relative_supersaturation%values(nx,ny,nz), &
               fields%last_temperature%values(nx,ny,nz))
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
