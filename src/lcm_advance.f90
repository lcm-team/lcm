!> Public advance facade for host-driven LCM advancement.
module lcm_advance_mod
   use iso_fortran_env, only: real64
   use mpi_f08, only: MPI_Wtime, MPI_Barrier

   use lcm_config_state, only: config_is_set, config_state
   use lcm_diffusional_growth, only: lcm_apply_diffusional_growth
   use lcm_grid_state, only: grid_state
   use lcm_exchange_directions, only: lcm_exchange_x_phase, &
                                      lcm_exchange_y_phase
   use lcm_initialization_state, only: lcm_is_initialized
   use lcm_parallel_state, only: parallel_state
   use lcm_particle_boundaries, only: lcm_apply_particle_boundaries
   use lcm_particle_exchange, only: lcm_exchange_particle_phase
   use lcm_particle_state, only: lcm_prepare_particle_migration, &
                                 lcm_prepare_particle_velocities, &
                                 lcm_refine_particle_velocities, &
                                 lcm_update_particle_positions
   use lcm_particle_source, only: lcm_apply_particle_sources
   use lcm_output, only: lcm_write_global_3d_fields
   use lcm_test_patterns, only: lcm_set_qv_test_pattern

   use lcm_sgs_mixing, only: lcm_apply_sgs_mixing,lcm_validate_lem_environment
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

      call advance_lcm_particles(time_step)
      call apply_lcm_particle_boundaries()
      call prepare_lcm_particle_migration()
      call exchange_lcm_particles()
      call lcm_apply_particle_sources(time_step, current_lcm_step)
      if(config_state%switch_lem_micro)call lcm_apply_sgs_mixing(time_step)
      call apply_lcm_microphysics(time_step)
      call output_lcm_fields(time_step)
      call prepare_lcm_feedback()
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

      call lcm_apply_diffusional_growth(time_step, current_lcm_step)
   end subroutine apply_lcm_microphysics

   subroutine output_lcm_fields(time_step)
      real(real64), intent(in) :: time_step
      real(real64)             :: start_time, end_time

      !> when lcm_step 5 reached, set test pattern and output global fields
      if (current_lcm_step == 5) then
         call lcm_set_qv_test_pattern('smiley')

         call MPI_Barrier(parallel_state%global%communicator)
         start_time = MPI_Wtime()

         call lcm_write_global_3d_fields(current_lcm_step, time_step)

         call MPI_Barrier(parallel_state%global%communicator)
         end_time = MPI_Wtime()
         if (parallel_state%global%rank == 0) then
            print *, 'finished writing global 3d fields in', end_time - start_time, 's'
         endif

         stop 'reached the end of writing test'
      endif
   end subroutine output_lcm_fields

   subroutine exchange_lcm_particles()
      ! Migration preparation has already completed local moves and populated
      ! directional buffers. These phases now perform transport and insertion.
      if (.not. parallel_state%is_set) return

      call lcm_exchange_particle_phase(lcm_exchange_x_phase)
      call lcm_exchange_particle_phase(lcm_exchange_y_phase)
   end subroutine exchange_lcm_particles

   subroutine prepare_lcm_feedback()
      ! Future feedback/tendency preparation step for the host model.
   end subroutine prepare_lcm_feedback

end module lcm_advance_mod
