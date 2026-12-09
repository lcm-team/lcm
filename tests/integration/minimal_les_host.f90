!> Minimal host-model fixture for exercising the public LCM host interface.
!!
!! The arrays in this module represent host-owned LES fields. They are module
!! variables copied into LCM before initialization and transport.
module minimal_les_host
   use iso_fortran_env, only: real64
   use lcm_exchange_directions, only: lcm_exchange_x_phase, &
                                      lcm_exchange_y_phase
   use lcm_host_interface, only: host_fields, lcm_set_field, lcm_set_thermodynamic_history, &
                                 lcm_config_t, lcm_grid_t, lcm_init_config, &
                                 lcm_init_grid, lcm_initialize, &
                                 lcm_set_config, lcm_set_grid
   use lcm_parallel_state, only: parallel_state
   use lcm_particle_boundaries, only: lcm_apply_particle_boundaries
   use lcm_particle_exchange, only: lcm_exchange_particle_phase
   use lcm_particle_state, only: lcm_prepare_particle_migration, &
                                 lcm_prepare_particle_velocities, &
                                 lcm_refine_particle_velocities, &
                                 lcm_update_particle_positions

   use lcm_sgs_mixing,only:lcm_set_lem_environment
   implicit none

   private

   public :: minimal_host_config
   public :: minimal_host_grid
   public :: minimal_host_nx_local
   public :: minimal_host_ny_local
   public :: minimal_host_nz
   public :: minimal_host_nzl
   public :: minimal_host_np_xy
   public :: minimal_host_dx
   public :: minimal_host_dy
   public :: minimal_host_u
   public :: minimal_host_v
   public :: minimal_host_w
   public :: minimal_host_static_energy
   public :: minimal_host_temperature
   public :: minimal_host_qv
   public :: minimal_host_pressure
   public :: minimal_host_density
   public :: minimal_host_dz
   public :: minimal_host_z_center
   public :: minimal_host_z_face
   public :: setup_minimal_les_host
   public :: supply_minimal_host_fields
   public :: advance_minimal_les_transport

   integer, parameter :: minimal_host_nx_local = 2
   integer, parameter :: minimal_host_ny_local = 2
   integer, parameter :: minimal_host_nz = 2
   integer, parameter :: minimal_host_nzl = 1
   integer, parameter :: minimal_host_np_xy = 4
   real(real64), parameter :: minimal_host_dx = 50.0_real64
   real(real64), parameter :: minimal_host_dy = 50.0_real64

   real(real64) :: mix_D(2,2,2),mix_L(2,2,2),mix_qt(2,2,2),mix_hl(2,2,2),mix_Ts(2,2,2),mix_qs(2,2,2)
   type(lcm_config_t), save :: minimal_host_config
   type(lcm_grid_t), save :: minimal_host_grid

   real(real64), save :: minimal_host_u( &
      minimal_host_nx_local + 1, minimal_host_ny_local, minimal_host_nz)
   real(real64), save :: minimal_host_v( &
      minimal_host_nx_local, minimal_host_ny_local + 1, minimal_host_nz)
   real(real64), save :: minimal_host_w( &
      minimal_host_nx_local, minimal_host_ny_local, minimal_host_nz + 1)
   real(real64), save :: minimal_host_static_energy( &
      minimal_host_nx_local, minimal_host_ny_local, minimal_host_nz)
   real(real64), save :: minimal_host_temperature( &
      minimal_host_nx_local, minimal_host_ny_local, minimal_host_nz)
   real(real64), save :: minimal_host_qv( &
      minimal_host_nx_local, minimal_host_ny_local, minimal_host_nz)
   real(real64), save :: minimal_host_pressure(minimal_host_nz)
   real(real64), save :: minimal_host_density(minimal_host_nz)

   real(real64), save :: minimal_host_dz(minimal_host_nz)
   real(real64), save :: minimal_host_z_center(minimal_host_nz)
   real(real64), save :: minimal_host_z_face(minimal_host_nz + 1)

contains

   subroutine setup_minimal_les_host(case_name, use_internal_subdomain, &
                                     bottom_removal_radius)
      character(len=*), intent(in), optional :: case_name
      logical, intent(in), optional :: use_internal_subdomain
      real(real64), intent(in), optional :: bottom_removal_radius
      logical :: internal_subdomain

      call configure_minimal_host_config(case_name, bottom_removal_radius)
      internal_subdomain = .false.
      if (present(use_internal_subdomain)) then
         internal_subdomain = use_internal_subdomain
      endif
      call configure_minimal_host_grid(internal_subdomain)
      call configure_minimal_host_fields()
      mix_D=0;mix_L=1;mix_qt=minimal_host_qv;mix_hl=minimal_host_static_energy;mix_Ts=0;mix_qs=0
      call lcm_set_lem_environment(mix_D,mix_L,mix_qt,mix_hl,mix_Ts,mix_qs)

      call supply_minimal_host_fields()

      call lcm_initialize()
   end subroutine setup_minimal_les_host

   subroutine supply_minimal_host_fields()
      call lcm_set_field(host_fields%u, minimal_host_u)
      call lcm_set_field(host_fields%v, minimal_host_v)
      call lcm_set_field(host_fields%w, minimal_host_w)
      call lcm_set_field(host_fields%static_energy, minimal_host_static_energy)
      call lcm_set_field(host_fields%qv, minimal_host_qv)
      call lcm_set_field(host_fields%pressure, reshape(minimal_host_pressure, [1,1,size(minimal_host_pressure)]))
      call lcm_set_field(host_fields%reference_temperature, &
         reshape(minimal_host_temperature(1,1,:), [1,1,minimal_host_nz]))
      call lcm_set_field(host_fields%density, reshape(minimal_host_density, [1,1,size(minimal_host_density)]))
      call lcm_set_thermodynamic_history(minimal_host_temperature, &
         spread(spread(minimal_host_pressure, 1, minimal_host_ny_local), 1, minimal_host_nx_local), &
         minimal_host_qv)
   end subroutine supply_minimal_host_fields

   !> Run the particle transport stages used by integration fixtures,
   !> without entering sources or microphysics.
   subroutine advance_minimal_les_transport(time_step)
      real(real64), intent(in) :: time_step

      call supply_minimal_host_fields()
      call lcm_prepare_particle_velocities()
      call lcm_refine_particle_velocities(time_step)
      call lcm_update_particle_positions(time_step, &
         minimal_host_config%nstep_lcm_init)
      call lcm_apply_particle_boundaries()
      call lcm_prepare_particle_migration()

      if (parallel_state%is_set) then
         call lcm_exchange_particle_phase(lcm_exchange_x_phase)
         call lcm_exchange_particle_phase(lcm_exchange_y_phase)
      endif
   end subroutine advance_minimal_les_transport

   subroutine configure_minimal_host_config(case_name, bottom_removal_radius)
      character(len=*), intent(in), optional :: case_name
      real(real64), intent(in), optional :: bottom_removal_radius
      character(len=32) :: selected_case

      call lcm_init_config(minimal_host_config)

      minimal_host_config%np_xy = minimal_host_np_xy
      minimal_host_config%nzl = minimal_host_nzl
      minimal_host_config%init_aero = "bin"
      minimal_host_config%unit_aero = "1/kg"
      minimal_host_config%switch_ice = .false.
      minimal_host_config%n_aero = [100.0e6, 0.0, 0.0, 0.0]
      minimal_host_config%rm_aero = [0.04e-6, 0.0, 0.0, 0.0]
      minimal_host_config%sigma_aero = [1.4, 0.0, 0.0, 0.0]
      minimal_host_config%shares_aero = [1.0, 0.0, 0.0, 0.0]
      minimal_host_config%rho_aero = [2170.0, 0.0, 0.0, 0.0]
      if (present(bottom_removal_radius)) then
         minimal_host_config%bottom_removal_radius = bottom_removal_radius
      endif

      selected_case = "bin"
      if (present(case_name)) selected_case = case_name
      select case (trim(selected_case))
      case ("bin")
         minimal_host_config%init_aero = "bin"
      case ("USM")
         minimal_host_config%init_aero = "USM"
      case ("random")
         minimal_host_config%init_aero = "random"
      case ("bin_ice")
         minimal_host_config%init_aero = "bin"
         minimal_host_config%switch_ice = .true.
         minimal_host_config%frac_ice = 0.999999
         minimal_host_config%n_ice = [0.0, 0.0, 0.001e6, 0.0]
         minimal_host_config%rm_in = [1.0e-6, 0.2e-6, 1.0e-6, 0.0]
         minimal_host_config%sigma_in = [1.4, 1.4, 1.4, 0.0]
      case default
         error stop "unknown minimal LES host initialization case"
      end select

      call lcm_set_config(minimal_host_config)
   end subroutine configure_minimal_host_config

   subroutine configure_minimal_host_grid(use_internal_subdomain)
      logical, intent(in) :: use_internal_subdomain

      minimal_host_dz = [100.0_real64, 120.0_real64]
      minimal_host_z_face = [0.0_real64, 100.0_real64, 220.0_real64]
      minimal_host_z_center = [50.0_real64, 160.0_real64]

      if (use_internal_subdomain) then
         call lcm_init_grid(minimal_host_grid,                         &
                            minimal_host_nx_local, minimal_host_ny_local, &
                            minimal_host_nz,                           &
                            6, 6, 3, 4, 3, 4,                          &
                            minimal_host_dx, minimal_host_dy,          &
                            minimal_host_z_center, minimal_host_z_face,&
                            minimal_host_dz,                           &
                            0, 0, 0, 3, 3, 1)
      else
         call lcm_init_grid(minimal_host_grid,                         &
                            minimal_host_nx_local, minimal_host_ny_local, &
                            minimal_host_nz,                           &
                            minimal_host_nx_local, minimal_host_ny_local, &
                            1, minimal_host_nx_local,                  &
                            1, minimal_host_ny_local,                  &
                            minimal_host_dx, minimal_host_dy,          &
                            minimal_host_z_center, minimal_host_z_face,&
                            minimal_host_dz,                           &
                            0, 0, 0, 1, 1, 1)
      endif
      call lcm_set_grid(minimal_host_grid)
   end subroutine configure_minimal_host_grid

   subroutine configure_minimal_host_fields()
      integer :: i
      integer :: j
      integer :: k

      do k = 1, minimal_host_nz
         do j = 1, minimal_host_ny_local
            do i = 1, minimal_host_nx_local + 1
               minimal_host_u(i,j,k) = 0.10_real64 + &
                                       0.01_real64 * real(i - 1, real64)
            enddo
         enddo
      enddo
      do k = 1, minimal_host_nz
         do j = 1, minimal_host_ny_local + 1
            do i = 1, minimal_host_nx_local
               minimal_host_v(i,j,k) = -0.05_real64 + &
                                       0.02_real64 * real(j - 1, real64)
            enddo
         enddo
      enddo
      do k = 1, minimal_host_nz + 1
         do j = 1, minimal_host_ny_local
            do i = 1, minimal_host_nx_local
               minimal_host_w(i,j,k) = 0.02_real64 + &
                                       0.005_real64 * real(k - 1, real64)
            enddo
         enddo
      enddo

      minimal_host_temperature(:,:,1) = 280.0_real64
      minimal_host_temperature(:,:,2) = 278.0_real64
      minimal_host_static_energy(:,:,1) = 300.0_real64
      minimal_host_static_energy(:,:,2) = 299.0_real64
      minimal_host_qv(:,:,1) = 0.010_real64
      minimal_host_qv(:,:,2) = 0.008_real64

      minimal_host_pressure = [100000.0_real64, 98000.0_real64]
      minimal_host_density = [1.20_real64, 1.05_real64]
   end subroutine configure_minimal_host_fields

end module minimal_les_host
