program test_sedimentation
   use iso_fortran_env, only: real64, int64
   use minimal_les_host, only: setup_minimal_les_host, minimal_host_config, minimal_host_grid, &
      minimal_host_u, minimal_host_v, minimal_host_w, minimal_host_static_energy, &
      minimal_host_temperature, minimal_host_qv, minimal_host_pressure, minimal_host_density, supply_minimal_host_fields
   use lcm_host_interface, only: lcm_advance, lcm_set_config, fields, lcm_set_field
   use lcm_particle_state, only: cell_particles, lcm_reset_particle_cells, lcm_add_particle
   use lcm_types, only: lcm_particle_t, liquid_no_in, ice_no_in, lcm_timer_tic, lcm_var_t, lcm_coupling_none, lcm_coupling_in
   use lcm_parameters, only: pi, rho_liq, rho_ice, gravity, specific_heat_dry_air
   use lcm_saturation, only: qsatw
   use lcm_grid_state, only: grid_state
   use lcm_sedi, only: micro_terminal_velocity
   use lcm_microphysics_state, only: lcm_reset_microphysics_diagnostics
   implicit none
   ! Pinned SAM micro_sedi.f90 promoted to real64, with the approved shared radius helper.
   ! Inputs: rho=1.2 kg/m3, p=1000 hPa, tabs0=280 K; no external test data.
   real(real64), parameter :: speed(6) = [3.2740995365353395e-3_real64, 2.6432486602927324e-1_real64, &
      6.6196517207787515_real64, 5.8899816067627309e-1_real64, &
      1.0705091577939574_real64, 5.7468652589550617e-1_real64]
   real(real64), parameter :: cold(6) = [0._real64,.5_real64,1._real64,1._real64,.75_real64,.25_real64]
   character(len=32) :: mode
   type(lcm_particle_t) :: particles(6)
   type(lcm_var_t), pointer :: profile_output, surface_output
   integer :: n, k, step, terminal_calls
   real(real64) :: liquid_flux, ice_flux, cold_flux, warm_flux, f(6), z_before, expected_speed, prior_flux
   logical :: active

   call get_command_argument(1,mode)
   call setup_minimal_les_host()
   call configure_case()
   call lcm_reset_particle_cells()
   call make_particles()
   profile_output => fields%sfx_prof
   surface_output => fields%precsfc
   call require(all(shape(profile_output%values)==[1,1,2]), 'profile singleton storage')
   call require(all(profile_output%dimensions==[character(len=8) :: "","","z"]), 'profile dimensions')
   call require(profile_output%units=='kg m s-1', 'raw profile units')
   call require(profile_output%coupling_way==lcm_coupling_none, 'profile coupling metadata')
   call require(all(shape(surface_output%values)==[2,2,1]), 'surface singleton storage')
   call require(all(surface_output%dimensions==[character(len=8) :: "x","y",""]), 'surface dimensions')
   call require(surface_output%units=='kg kg-1 s-1', 'bottom-layer mixing-ratio rate units')
   call require(fields%reference_temperature%coupling_way==lcm_coupling_in, 'reference temperature input')
   if (trim(mode) == 'liquid_ice' .or. trim(mode) == 'missing_reference') then
      do k = 1, 2
         do n = 1, 6
            call lcm_add_particle(1,1,k,particles(n))
         enddo
      enddo
      if (trim(mode) == 'missing_reference') then
         deallocate(fields%reference_temperature%values)
         call micro_terminal_velocity(1,1,1)
         error stop 'missing reference temperature was accepted'
      endif
      fields%tabs_LCM%values = 250.0_real64 ! The settling formula must use host tabs0, not this field.
      do step = 1, 2
         call lcm_reset_microphysics_diagnostics(.5_real64)
         call require(all(fields%sfx_prof%values(1,1,:)==0).and.all(fields%precsfc%values(:,:,1)==0).and. &
         all(fields%prec_xy%values(:,:,1)==0), &
                      'profile and bottom diagnostics reset every step')
         do k = 1, 2
            call micro_terminal_velocity(1,1,k)
            do n = 1, 6
               call near(cell_particles(1,1,k)%particles(n)%w_sedi,speed(n),'SAM terminal speed')
               call near(cell_particles(1,1,k)%particles(n)%mass_water,particles(n)%mass_water,'water mass unchanged')
               call require(cell_particles(1,1,k)%particles(n)%weight==particles(n)%weight,'weight unchanged')
            enddo
         enddo
         f = particles%mass_water * speed
         liquid_flux = sum(f(:3))
         ice_flux = sum(f(4:))
         cold_flux = sum(f*cold)
         warm_flux = sum(f*(1-cold))
         do k = 1, 2
            call near(fields%liquid_sedimentation_flux%values(1,1,k),step*liquid_flux,'liquid flux accumulates')
            call near(fields%ice_sedimentation_flux%values(1,1,k),step*ice_flux,'ice flux accumulates')
            call near(fields%cold_sedimentation_flux%values(1,1,k),step*cold_flux,'cold fraction flux')
            call near(fields%warm_sedimentation_flux%values(1,1,k),step*warm_flux,'warm fraction flux')
            call near(profile_output%values(1,1,k),liquid_flux+ice_flux,'profile pointer sees current step')
         enddo
         call near(fields%precsfc%values(1,1,1),sum(f)/(minimal_host_grid%dz(1)*real(grid_state%dV(1),real64)*1.2_real64), &
                   'bottom diagnostic uses bottom layer only')
         call near(fields%prec_xy%values(1,1,1),surface_output%values(1,1,1),'surface pointer sees bottom diagnostic')
         call require(all(fields%liquid_sedimentation_flux%values(2,:,:)==0).and. &
         all(fields%ice_sedimentation_flux%values(:,2,:)==0), &
                      'other cells untouched')
         call require(all(fields%precsfc%values(2,:,1)==0).and.all(fields%precsfc%values(:,2,1)==0),'other surface cells untouched')
      enddo
      call lcm_reset_microphysics_diagnostics(.5_real64)
      call require(all(fields%liquid_sedimentation_flux%values==0).and.all(fields%ice_sedimentation_flux%values==0).and. &
                   all(fields%cold_sedimentation_flux%values==0).and. &
         all(fields%warm_sedimentation_flux%values==0),'new window resets fluxes')
      ! Changing only the supplied reference profile affects liquid slip correction.
      fields%reference_temperature%values = 300.0_real64
      call micro_terminal_velocity(1,1,1)
      call require(cell_particles(1,1,1)%particles(1)%w_sedi>speed(1),'host temperature profile used')
      call near(cell_particles(1,1,1)%particles(4)%w_sedi,speed(4),'ice speed independent of tabs0')
   else
      call lcm_add_particle(1,1,2,particles(2))
      terminal_calls = 0
      lcm_timer_tic => start_timer
      if (trim(mode) == 'disabled') deallocate(fields%reference_temperature%values)
      prior_flux = 0.0_real64
      do step = 1, 3
         active = trim(mode)/='disabled'.and.(trim(mode)/='delayed'.or.step>=2)
         z_before = cell_particles(1,1,2)%particles(1)%z
         terminal_calls = 0
         call lcm_advance(.5_real64)
         call require(terminal_calls==merge(1,0,active),'terminal velocity switch and start gate')
         expected_speed = merge(speed(2),0.0_real64,active)
         call near(cell_particles(1,1,2)%particles(1)%w_sedi,expected_speed,'computed speed reaches transport')
         call near(cell_particles(1,1,2)%particles(1)%z,z_before-.5_real64*expected_speed,'settling displacement')
         if (mod(step,2)==1) prior_flux=0.0_real64
         f(1) = particles(2)%mass_water * expected_speed
         call near(fields%liquid_sedimentation_flux%values(1,1,2),prior_flux+f(1),'advance retains flux until interval ends')
         call near(fields%sfx_prof%values(1,1,2),f(1),'advance keeps current sedimentation profile')
         call require(all(fields%precsfc%values(:,:,1)==0).and.all(fields%prec_xy%values(:,:,1)==0), &
         'upper-level particle gives no bottom diagnostic')
         prior_flux=prior_flux+f(1)
      enddo
   endif
   print *, 'PASS: sedimentation ',trim(mode)
contains
   subroutine configure_case()
      minimal_host_config%switch_sedimentation = trim(mode)/='disabled'
      minimal_host_config%start_sedimentation = minimal_host_config%nstep_lcm_init
      if (trim(mode)=='delayed') minimal_host_config%start_sedimentation=minimal_host_config%nstep_lcm_init+1
      minimal_host_config%switch_collection = .false.
      minimal_host_config%switch_analytical_micro = .true.
      minimal_host_config%switch_sgs_velocities = .false.
      minimal_host_config%switch_lem_micro = .false.
      minimal_host_config%avg_micro_flag = .true.
      minimal_host_config%nsave3D_mod = 2
      call lcm_set_config(minimal_host_config)
      minimal_host_u=0
      minimal_host_v=0
      minimal_host_w=0
      minimal_host_temperature=280
      minimal_host_pressure=100000
      minimal_host_density=1.2_real64
      minimal_host_qv=qsatw(280._real64,100000._real64)
      do k=1,2
         minimal_host_static_energy(:,:,k)=280._real64+ &
            gravity/specific_heat_dry_air*minimal_host_grid%z_center(k)
      enddo
      call supply_minimal_host_fields()
   end subroutine
   subroutine make_particles()
      real(real64),parameter::diam(3)=[10e-6_real64,100e-6_real64,2e-3_real64]
      do n=1,6
         particles(n)=lcm_particle_t()
         particles(n)%id=n
         particles(n)%weight=1000000_int64
         particles(n)%particle_type=liquid_no_in
         particles(n)%cold_fraction=cold(n)
         particles(n)%x=.5_real64*minimal_host_grid%dx
         particles(n)%y=.5_real64*minimal_host_grid%dy
         particles(n)%z=minimal_host_grid%z_center(2)
         if(n<=3)then
            particles(n)%mass_water=pi/6*rho_liq*diam(n)**3*1e6_real64
         else
            particles(n)%particle_type=ice_no_in
            select case(n)
            case(4)
               particles(n)%axis_a=100e-6_real64
               particles(n)%axis_c=100e-6_real64
               particles(n)%density=rho_ice
            case(5)
               particles(n)%axis_a=500e-6_real64
               particles(n)%axis_c=100e-6_real64
               particles(n)%density=300
            case(6)
               particles(n)%axis_a=100e-6_real64
               particles(n)%axis_c=500e-6_real64
               particles(n)%density=300
            end select
            particles(n)%mass_water=4._real64/3*pi*particles(n)%axis_a**2*particles(n)%axis_c*particles(n)%density*1e6_real64
         endif
      enddo
   end subroutine
   subroutine start_timer(name, opt_nvtx_id)
      character(*),intent(in)::name
      integer,intent(in),optional::opt_nvtx_id
      if(name=='micro_terminal_velocity') terminal_calls=terminal_calls+1
      if(name=='lcm/prepare_particle_velocities')then
         call require(terminal_calls==merge(1,0,active),'terminal velocity calculated before resolved motion')
      endif
   end subroutine
   subroutine near(actual,expected,message)
      real(real64),intent(in)::actual,expected
      character(*),intent(in)::message
      if(abs(actual-expected)>2e-12_real64*max(abs(expected),1e-25_real64))then
         print *,actual,expected
         error stop message
      endif
   end subroutine
   subroutine require(ok,message)
      logical,intent(in)::ok
      character(*),intent(in)::message
      if(.not.ok)error stop message
   end subroutine
end program
