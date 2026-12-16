!> Standalone LCM initialization lifecycle.
!!
!! Hosts may call lcm_configure_runtime after config and grid have been supplied. Hosts
!! call lcm_initialize after atmospheric fields have also been supplied. The
!! timestep path may then assume LCM-owned storage exists.
module lcm_initialization_state
   use iso_fortran_env, only: int64, real32
   use lcm_config_state, only: config_is_set, config_state
   use lcm_fields, only: fields, lcm_generate_list_fields
   use lcm_microphysics_state, only: lcm_initialize_microphysics_state
   use lcm_coupling, only: lcm_couple_from_host
   use lcm_grid_state, only: grid_state
   use lcm_particle_state, only: lcm_allocate_particle_cells, &
                                 lcm_initialize_computational_particles
   use lcm_types, only : timer_tic_ifc, timer_toc_ifc, &
                         lcm_timer_tic, lcm_timer_toc

   implicit none

   private

   public :: lcm_configure_runtime
   public :: lcm_initialize
   public :: lcm_runtime_is_configured
   public :: lcm_is_initialized
   public :: lcm_initial_particle_count_local
   public :: lcm_initial_particle_count_global
   public :: lcm_initialization_mode
   public :: lcm_pass_timer_routines

   logical, protected, save :: lcm_runtime_is_configured = .false.
   logical, protected, save :: lcm_is_initialized = .false.
   integer(int64), protected, save :: lcm_initial_particle_count_local = 0_int64
   integer(int64), protected, save :: lcm_initial_particle_count_global = 0_int64
   character(len=16), protected, save :: lcm_initialization_mode = "not_initialized"

contains

   subroutine lcm_configure_runtime()
      if (lcm_is_initialized) then
         error stop "LCM has already been initialized"
      endif
      if (lcm_runtime_is_configured) return

      call validate_runtime_configuration_inputs()

      lcm_runtime_is_configured = .true.
   end subroutine lcm_configure_runtime

   subroutine lcm_initialize()
      if (lcm_is_initialized) then
         error stop "LCM has already been initialized"
      endif

      if (.not. lcm_runtime_is_configured) then
         call lcm_configure_runtime()
      endif
      call validate_initialization_fields()
      call lcm_generate_list_fields()
      call lcm_initialize_microphysics_state()
      call lcm_couple_from_host()
      fields%last_temperature%values = fields%tabs_LCM%values

      if (config_state%start_from_restart) then
         call initialize_lcm_from_restart()
      else
         call initialize_lcm_from_config()
      endif

      lcm_is_initialized = .true.
   end subroutine lcm_initialize

   subroutine initialize_lcm_from_config()
      call initialize_particle_count_state()
      call lcm_allocate_particle_cells( &
         initial_capacity_per_cell=config_state%np_xy, &
         initial_capacity_vertical_levels=config_state%nzl)
      call lcm_initialize_computational_particles()

      ! SAM-LCM micro_set also initialized grid-helper geometry. In standalone
      ! LCM that responsibility belongs to lcm_set_grid.
      lcm_initialization_mode = "fresh"
   end subroutine initialize_lcm_from_config

   subroutine initialize_lcm_from_restart()
      lcm_initialization_mode = "restart"
      error stop "LCM restart initialization is not implemented"
   end subroutine initialize_lcm_from_restart

   subroutine validate_runtime_configuration_inputs()
      if (.not. config_is_set) then
         error stop "LCM config must be set before lcm_configure_runtime"
      endif

      if (.not. grid_state%is_set) then
         error stop "LCM grid must be set before lcm_configure_runtime"
      endif

      if (config_state%nzl > grid_state%grid%nz) then
         error stop "LCM nzl must not exceed the vertical grid size"
      endif

      if (config_state%out3d_fast%dt < 0.0_real32) then
         error stop "LCM out3d_fast%dt is negative"
      endif
      if (config_state%out3d_slow%dt < 0.0_real32) then
         error stop "LCM out3d_slow%dt is negative"
      endif
      if (config_state%out2d_fast%dt < 0.0_real32) then
         error stop "LCM out2d_fast%dt is negative"
      endif
      if (config_state%out2d_slow%dt < 0.0_real32) then
         error stop "LCM out2d_slow%dt is negative"
      endif
      if (config_state%out3d_slow%dt < config_state%out3d_fast%dt) then
         error stop "LCM out3d_slow%dt is smaller than out3d_fast%dt"
      endif
      if (config_state%out2d_slow%dt < config_state%out2d_fast%dt) then
         error stop "LCM out2d_slow%dt is smaller than out2d_fast%dt"
      endif
      if (trim(config_state%out3d_fast%filename_type) /= 'hms') then
         if (trim(config_state%out3d_fast%filename_type) /= 'sec') then
            error stop "LCM out3d_fast%filename_type is unknown: " &
                        // trim(config_state%out3d_fast%filename_type)
         endif
      endif
      if (trim(config_state%out3d_slow%filename_type) /= 'hms') then
         if (trim(config_state%out3d_slow%filename_type) /= 'sec') then
            error stop "LCM out3d_slow%filename_type is unknown: " &
                        // trim(config_state%out3d_slow%filename_type)
         endif
      endif
      if (trim(config_state%out2d_fast%filename_type) /= 'hms') then
         if (trim(config_state%out2d_fast%filename_type) /= 'sec') then
            error stop "LCM out2d_fast%filename_type is unknown: " &
                        // trim(config_state%out2d_fast%filename_type)
         endif
      endif
      if (trim(config_state%out2d_slow%filename_type) /= 'hms') then
         if (trim(config_state%out2d_slow%filename_type) /= 'sec') then
            error stop "LCM out2d_slow%filename_type is unknown: " &
                        // trim(config_state%out2d_slow%filename_type)
         endif
      endif
   end subroutine validate_runtime_configuration_inputs

   subroutine validate_initialization_fields()
      call require_supplied_field(allocated(fields%u%values), "u")
      call require_supplied_field(allocated(fields%v%values), "v")
      call require_supplied_field(allocated(fields%w%values), "w")
      call require_supplied_field(allocated(fields%static_energy_host%values), &
                                  "static_energy")
      call require_supplied_field(allocated(fields%qv_host%values), "qv")
      call require_supplied_field(allocated(fields%pressure%values), "pressure")
      call require_supplied_field(allocated(fields%density%values), "density")
   end subroutine validate_initialization_fields

   subroutine require_supplied_field(is_supplied, field_name)
      logical, intent(in) :: is_supplied
      character(len=*), intent(in) :: field_name

      if (.not. is_supplied) then
         error stop "LCM required field " // field_name // &
                    " must be supplied before lcm_initialize"
      endif
   end subroutine require_supplied_field

   subroutine initialize_particle_count_state()
      integer :: initialization_levels

      initialization_levels = min(config_state%nzl, grid_state%grid%nz)

      lcm_initial_particle_count_local = &
         int(grid_state%grid%nx_local, int64) * &
         int(grid_state%grid%ny_local, int64) * &
         int(initialization_levels, int64) * &
         int(config_state%np_xy, int64)

      lcm_initial_particle_count_global = &
         int(grid_state%grid%nx_global, int64) * &
         int(grid_state%grid%ny_global, int64) * &
         int(initialization_levels, int64) * &
         int(config_state%np_xy, int64)
   end subroutine initialize_particle_count_state

   subroutine lcm_pass_timer_routines(host_timer_tic, host_timer_toc)
      procedure(timer_tic_ifc) :: host_timer_tic
      procedure(timer_toc_ifc) :: host_timer_toc
      lcm_timer_tic => host_timer_tic
      lcm_timer_toc => host_timer_toc
   end subroutine

end module lcm_initialization_state
