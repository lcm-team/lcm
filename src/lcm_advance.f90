!> Public advance facade for host-driven LCM advancement.
module lcm_advance_mod
   use iso_fortran_env, only: real64
   use lcm_config_state, only: config_is_set, config_state
   use lcm_diffusional_growth, only: micro_condensation_cell
   use lcm_collision, only: micro_collision
   use lcm_sedi, only: micro_terminal_velocity
   use lcm_grid_state, only: grid_state
   use lcm_coupling, only: lcm_couple_from_host
   use lcm_exchange_directions, only: lcm_exchange_x_phase, &
                                      lcm_exchange_y_phase
   use lcm_initialization_state, only: lcm_is_initialized
   use lcm_microphysics_state, only: lcm_reset_microphysics_diagnostics
   use lcm_parallel_state, only: parallel_state
   use lcm_particle_boundaries, only: lcm_apply_particle_boundaries
   use lcm_particle_exchange, only: lcm_exchange_particle_phase
   use lcm_particle_state, only: cell_particles, lcm_prepare_particle_migration, &
                                 lcm_prepare_particle_velocities, &
                                 lcm_refine_particle_velocities, &
                                 lcm_update_particle_positions
   use lcm_particle_source, only: lcm_apply_particle_sources

   use lcm_sgs_mixing, only: mix_cell, lcm_validate_lem_environment
   implicit none

   private

   public :: lcm_advance

   integer, save :: current_lcm_step = 0
   logical, save :: current_lcm_step_is_initialized = .false.

contains

   subroutine lcm_advance(time_step)
      real(real64), intent(in) :: time_step

      call validate_step_state(time_step)
      if(config_state%switch_lem_micro.and.config_state%switch_ice)error stop 'LEM SGS supports warm liquid only'
      if(config_state%switch_lem_micro)call lcm_validate_lem_environment()
      call initialize_lcm_step_counter()
      call run_lcm_advance_sequence(time_step)
      current_lcm_step = current_lcm_step + 1
   end subroutine lcm_advance

   subroutine run_lcm_advance_sequence(time_step)
      real(real64), intent(in) :: time_step

      call lcm_reset_microphysics_diagnostics(time_step)
      call lcm_couple_from_host()
      call advance_lcm_particles(time_step)
      call apply_lcm_particle_boundaries()
      call prepare_lcm_particle_migration()
      call exchange_lcm_particles()
      call lcm_apply_particle_sources(time_step, current_lcm_step)
      call apply_lcm_microphysics(time_step)
   end subroutine run_lcm_advance_sequence

   subroutine initialize_lcm_step_counter()
      if (.not. current_lcm_step_is_initialized) then
         current_lcm_step = config_state%nstep_lcm_init
         current_lcm_step_is_initialized = .true.
      endif
   end subroutine initialize_lcm_step_counter

   subroutine validate_step_state(time_step)
      real(real64), intent(in) :: time_step

      if (time_step <= 0.0_real64) then
         error stop 'LCM time_step must be positive'
      endif

      if (.not. config_is_set) then
         error stop 'LCM config must be set before lcm_advance'
      endif

      if (.not. grid_state%is_set) then
         error stop 'LCM grid must be set before lcm_advance'
      endif

      if (.not. lcm_is_initialized) then
         error stop 'LCM must be initialized before lcm_advance'
      endif
   end subroutine validate_step_state

   subroutine advance_lcm_particles(time_step)
      real(real64), intent(in) :: time_step
      integer :: i, j, k

      if (config_state%switch_sedimentation .and. &
          current_lcm_step >= config_state%start_sedimentation) then
         do k = 1, grid_state%grid%nz
            do j = 1, grid_state%grid%ny_local
               do i = 1, grid_state%grid%nx_local
                  if (cell_particles(i,j,k)%count == 0) cycle
                  call micro_terminal_velocity(i, j, k)
               enddo
            enddo
         enddo
      endif

      call lcm_prepare_particle_velocities()
      call lcm_refine_particle_velocities(time_step)
      call lcm_update_particle_positions(time_step, current_lcm_step)
   end subroutine advance_lcm_particles

   subroutine apply_lcm_particle_boundaries()
      call lcm_apply_particle_boundaries()
   end subroutine apply_lcm_particle_boundaries

   subroutine prepare_lcm_particle_migration()
      call lcm_prepare_particle_migration()
   end subroutine prepare_lcm_particle_migration

   subroutine apply_lcm_microphysics(time_step)
      real(real64), intent(in) :: time_step
      integer :: i, j, k

      if (config_state%switch_ice) then
         error stop 'LCM condensation: SAM ice-growth/freezing branches are not yet ported'
      endif

      do k = 1, grid_state%grid%nz
         do j = 1, grid_state%grid%ny_local
            do i = 1, grid_state%grid%nx_local
               if (cell_particles(i,j,k)%count == 0) cycle
               if (config_state%switch_lem_micro) call mix_cell(i, j, k, time_step)
               call micro_condensation_cell(i, j, k, time_step, current_lcm_step)
               if (config_state%switch_collection .and. &
                   current_lcm_step >= config_state%start_collection) then
                  call micro_collision(i, j, k, time_step)
               endif
            enddo
         enddo
      enddo
   end subroutine apply_lcm_microphysics

   subroutine exchange_lcm_particles()
      ! Migration preparation has already completed local moves and populated
      ! directional buffers. These phases now perform transport and insertion.
      if (.not. parallel_state%is_set) return

      call lcm_exchange_particle_phase(lcm_exchange_x_phase)
      call lcm_exchange_particle_phase(lcm_exchange_y_phase)
   end subroutine exchange_lcm_particles

end module lcm_advance_mod
