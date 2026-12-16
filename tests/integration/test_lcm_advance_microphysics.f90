program test_lcm_advance_microphysics
   use lcm_fields, only: fields
   use iso_fortran_env, only: int64, real64
   use minimal_les_host
   use lcm_host_interface, only: lcm_advance, lcm_set_config, &
      diagnostics_ready, diagnostic_step_count, diagnostic_elapsed_time
   use lcm_particle_state, only: cell_particles, lcm_reset_particle_cells, lcm_add_particle
   use lcm_types, only: lcm_particle_t, liquid_no_in, ice_no_in, lcm_timer_tic, lcm_timer_toc
   use lcm_parameters, only: pi, rho_liq, gravity, specific_heat_dry_air
   use lcm_saturation, only: qsatw
   use lcm_sgs_mixing, only: lcm_set_lem_environment
   implicit none
   real(real64), parameter :: dt = 0.5_real64, temperature = 280.0_real64
   character(len=32) :: mode
   integer :: collision_calls, collision_stops, step, steps
   logical :: lem, enabled, averaging, new_interval
   real(real64) :: before_water, previous_coalescence
   integer(int64) :: before_number

   call get_command_argument(1, mode)
   lem = trim(mode) == 'lem'
   averaging = trim(mode) == 'averaging'
   call setup_minimal_les_host()
   call configure_case()
   call populate_cells()
   if (trim(mode) == 'ice_particle') cell_particles(1,1,1)%particles(1)%particle_type = ice_no_in
   lcm_timer_tic => start_timer
   lcm_timer_toc => stop_timer
   steps = 1
   if (trim(mode) == 'delayed') steps = 2
   if (averaging) steps = 3
   do step = 1, steps
      collision_calls = 0
      collision_stops = 0
      enabled = trim(mode) /= 'disabled' .and. (trim(mode) /= 'delayed' .or. step == 2)
      before_water = input_water_budget()
      before_number = represented_number()
      new_interval = .not. averaging .or. mod(step,2) == 1
      previous_coalescence = 0
      if (.not. new_interval) previous_coalescence = sum(fields%coalescence_mass%values(:,:,1))
      if (new_interval) call seed_diagnostics()
      call lcm_advance(dt)
      call require(diagnostics_ready .eqv. (.not. averaging .or. mod(step,2) == 0), 'averaging output cadence')
      call require(diagnostic_step_count == merge(1,2,new_interval), 'diagnostic interval counts steps')
      call near(diagnostic_elapsed_time, dt*diagnostic_step_count, 'diagnostic interval duration')
      call require(collision_calls == merge(3,0,enabled), 'one collision call per nonempty cell')
      call require(collision_stops == collision_calls, 'collision timers balanced')
      call near(working_water_budget(), before_water, 'condensation and collision conserve total water')
      if (enabled .and. .not. lem) then
         call require(fields%coalescence_mass%values(1,1,1) > 0 .and. fields%coalescence_mass%values(2,1,1) > 0, &
                      'both populated pairs coalesce')
         call require(represented_number() < before_number, 'coalescence reduces represented droplet number')
      else if (.not. enabled) then
         call require(diagnostics_zero(), 'disabled or delayed collection resets diagnostics')
         call require(represented_number() == before_number, 'collection gate preserves droplet number')
      endif
      call near(fields%coal_prof%values(1,1,1), sum(fields%coalescence_mass%values(:,:,1))-previous_coalescence, &
                'profile accumulates across cells for this step only')
      call require(all(fields%coalescence_mass%values(:,:,2) == 0), 'empty level remains untouched')
   enddo
   print *, 'PASS: shared-cell microphysics ', trim(mode)
contains
   subroutine configure_case()
      integer :: k
      real(real64) :: d(2,2,2), length(2,2,2), rt(2,2,2), hl(2,2,2), ts(2,2,2), qs(2,2,2)
      minimal_host_config%switch_lem_micro = lem
      minimal_host_config%avg_micro_flag = averaging
      minimal_host_config%nsave3D_mod = 2
      minimal_host_config%switch_ice = trim(mode) == 'ice_flag'
      minimal_host_config%switch_collection = trim(mode) /= 'disabled'
      minimal_host_config%start_collection = minimal_host_config%nstep_lcm_init
      if (trim(mode) == 'delayed') minimal_host_config%start_collection = minimal_host_config%nstep_lcm_init + 1
      minimal_host_config%switch_linear_sampling_collection = .true.
      minimal_host_config%switch_breakup = .false.
      minimal_host_config%switch_sedimentation = trim(mode) == 'settling'
      minimal_host_config%switch_sgs_velocities = .false.
      minimal_host_config%switch_particle_source = .false.
      minimal_host_config%switch_phase_sources = .false.
      minimal_host_config%switch_koehler_micro = .false.
      minimal_host_config%switch_analytical_micro = .false.
      minimal_host_config%n_uvw_iteration = 0
      call lcm_set_config(minimal_host_config)
      minimal_host_u = 0
      minimal_host_v = 0
      minimal_host_w = 0
      minimal_host_temperature = temperature
      minimal_host_pressure = 100000.0_real64
      minimal_host_qv = 1.004_real64 * qsatw(temperature, minimal_host_pressure(1))
      do k = 1, 2
         minimal_host_static_energy(:,:,k) = temperature + gravity / specific_heat_dry_air * minimal_host_z_center(k)
      enddo
      call supply_minimal_host_fields()
      d = 0
      length = 1
      rt = minimal_host_qv
      hl = minimal_host_static_energy
      ts = 0.02_real64
      qs = 1e-6_real64
      call lcm_set_lem_environment(d, length, rt, hl, ts, qs)
   end subroutine

   subroutine populate_cells()
      type(lcm_particle_t) :: p
      real(real64) :: radius
      integer :: i, j, n, np, cell
      call lcm_reset_particle_cells()
      do cell = 1, 3
         i = 1
         j = 1
         if (cell == 2) i = 2
         if (cell == 3) j = 2
         np = merge(12,2,lem)
         if (cell == 3) np = 1
         do n = 1, np
            p = lcm_particle_t()
            p%id = int(100*cell+n,int64)
            p%particle_type = liquid_no_in
            p%x = (i-0.5_real64)*minimal_host_dx
            p%y = (j-0.5_real64)*minimal_host_dy
            p%z = minimal_host_z_center(1)
            p%last_i = i
            p%last_j = j
            p%last_k = 1
            p%cell_particle_index = 100+n
            if (lem) then
               p%weight = 1000000000_int64
               radius = (5+n)*1e-6_real64
               p%w_sedi = real(n,real64)
            else
               p%weight = 1000000000000_int64
               radius = 40e-6_real64
               p%w_sedi = 1
               if (n == 2) then
                  p%weight = 4000000000000_int64
                  radius = 100e-6_real64
                  p%w_sedi = 21
               endif
            endif
            if (trim(mode) == 'settling') then
               p%weight = 10_int64*p%weight
               p%w_sedi = 0.0_real64
            endif
            p%mass_water = real(p%weight,real64)*4.0_real64/3.0_real64*pi*rho_liq*radius**3
            p%mass_aero = real(p%weight,real64)*4.0_real64/3.0_real64*pi*2170.0_real64*(.05e-6_real64)**3
            p%aerosol_portions(1) = 1
            p%temperature = temperature + .01_real64*n
            p%qv = minimal_host_qv(i,j,1)
            p%eta = .0001_real64
            call lcm_add_particle(i,j,1,p)
         enddo
      enddo
   end subroutine

   subroutine start_timer(name, opt_nvtx_id)
      character(*), intent(in) :: name
      integer, intent(in), optional :: opt_nvtx_id
      integer :: i, j, n
      if (name /= 'micro_collision') return
      collision_calls = collision_calls + 1
      call require(enabled, 'collision respects its enable/start gate')
      i = 1
      j = 1
      if (collision_calls == 2) i = 2
      if (collision_calls == 3) j = 2
      call require(collision_calls <= 3, 'empty cells skip collision')
      if (trim(mode) == 'settling') then
         call require(all(cell_particles(i,j,1)%particles(:cell_particles(i,j,1)%count)%w_sedi > 0), &
                      'collision receives calculated settling speeds')
      endif
      if (collision_calls == 1 .and. new_interval) &
         call require(diagnostics_zero(), 'collision diagnostics reset at interval start')
      if (collision_calls == 1 .and. .not. new_interval) then
         call require(sum(fields%coalescence_mass%values(:,:,1)) > 0, 'cell diagnostics retain previous step')
         call require(all(fields%coal_prof%values(1,1,:) == 0), 'profiles reset every step')
      endif
      call require(fields%tabs_LCM%values(i,j,1) > temperature, 'condensation heats current cell before collision')
      if (lem) call require(all(cell_particles(i,j,1)%particles(1:cell_particles(i,j,1)%count)%cell_particle_index <= &
                                cell_particles(i,j,1)%count), 'SGS mixing runs before collision')
      if (lem) then
         do n = 1, cell_particles(i,j,1)%count
            call near(cell_particles(i,j,1)%particles(n)%eta, &
               cell_particles(i,j,1)%particles(n)%qv - qsatw( &
                  cell_particles(i,j,1)%particles(n)%temperature - &
                  gravity/specific_heat_dry_air*cell_particles(i,j,1)%particles(n)%z, &
                  minimal_host_pressure(1)), 'growth feedback follows SGS mixing')
         enddo
      endif
      if (collision_calls == 1) then
         call near(fields%tabs_LCM%values(2,1,1), temperature, 'next cell has not condensed yet')
         if (lem) call require(all(cell_particles(2,1,1)%particles(1:cell_particles(2,1,1)%count)%cell_particle_index > 100), &
                               'next cell has not mixed yet')
      else if (collision_calls == 2 .and. .not. lem) then
         call require(fields%coal_prof%values(1,1,1) > 0, 'previous-cell diagnostics survive the next cell')
      endif
   end subroutine

   subroutine stop_timer(name)
      character(*), intent(in) :: name
      if (name == 'micro_collision') collision_stops = collision_stops + 1
   end subroutine

   subroutine seed_diagnostics()
      fields%breakup_number%values=123
      fields%breakup_number_profile%values(1,1,:)=123
      fields%coalescence_mass%values=123
      fields%coal_prof%values(1,1,:)=123
      fields%aut_prof%values(1,1,:)=123
      fields%acc_prof%values(1,1,:)=123
      fields%icebreak_number%values=123
      fields%icebrk_prof%values(1,1,:)=123
      fields%aggregation_mass%values=123
      fields%agg_prof%values(1,1,:)=123
      fields%shattering_number%values=123
      fields%ds_prof%values(1,1,:)=123
      fields%d2_number%values=123
      fields%d2_prof%values(1,1,:)=123
      fields%riming_mass%values=123
      fields%rime_splinter_number%values=123
      fields%rim_prof%values(1,1,:)=123
      fields%frz_prof%values(1,1,:)=123
      fields%rs_prof%values(1,1,:)=123
   end subroutine

   logical function diagnostics_zero()
      diagnostics_zero = all(fields%breakup_number%values==0).and.all(fields%breakup_number_profile%values(1,1,:)==0).and. &
         all(fields%coalescence_mass%values==0).and.all(fields%coal_prof%values(1,1,:)==0).and. &
         all(fields%aut_prof%values(1,1,:)==0).and.all(fields%acc_prof%values(1,1,:)==0).and. &
         all(fields%icebreak_number%values==0).and.all(fields%icebrk_prof%values(1,1,:)==0).and. &
         all(fields%aggregation_mass%values==0).and.all(fields%agg_prof%values(1,1,:)==0).and. &
         all(fields%shattering_number%values==0).and.all(fields%ds_prof%values(1,1,:)==0).and. &
         all(fields%d2_number%values==0).and.all(fields%d2_prof%values(1,1,:)==0).and. &
         all(fields%riming_mass%values==0).and.all(fields%rime_splinter_number%values==0).and. &
         all(fields%rim_prof%values(1,1,:)==0).and.all(fields%frz_prof%values(1,1,:)==0).and.all(fields%rs_prof%values(1,1,:)==0)
   end function

   real(real64) function particle_water()
      integer :: i,j,k
      particle_water=0
      do k=1,2
         do j=1,2
            do i=1,2
               particle_water=particle_water+sum(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water)
            enddo
         enddo
      enddo
   end function

   integer(int64) function represented_number()
      integer :: i,j,k
      represented_number=0
      do k=1,2
         do j=1,2
            do i=1,2
               represented_number=represented_number+sum(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%weight)
            enddo
         enddo
      enddo
   end function

   real(real64) function input_water_budget()
      integer :: k
      input_water_budget=particle_water()
      do k=1,2
         input_water_budget=input_water_budget+sum(minimal_host_qv(:,:,k))* &
            minimal_host_dx*minimal_host_dy*minimal_host_dz(k)*minimal_host_density(k)
      enddo
   end function

   real(real64) function working_water_budget()
      integer :: k
      working_water_budget=particle_water()
      do k=1,2
         working_water_budget=working_water_budget+sum(fields%qv_LCM%values(:,:,k))* &
            minimal_host_dx*minimal_host_dy*minimal_host_dz(k)*minimal_host_density(k)
      enddo
   end function

   subroutine near(actual,expected,message)
      real(real64),intent(in) :: actual,expected
      character(*),intent(in) :: message
      call require(abs(actual-expected)<=1e-12_real64*max(abs(expected),1._real64),message)
   end subroutine

   subroutine require(ok,message)
      logical,intent(in) :: ok
      character(*),intent(in) :: message
      if (.not.ok) then
         print *,trim(message)
         error stop 1
      endif
   end subroutine
end program
