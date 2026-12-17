program test_condensation_growth_options
   use iso_fortran_env, only: int64, real64
   use lcm_saturation, only: qsatw
   use lcm_diffusional_growth, only: lcm_apply_diffusional_growth
   use lcm_host_interface, only: lcm_set_thermodynamic_history, lcm_couple_to_host
   use lcm_microphysics_state, only: lcm_get_cell_mean_history, lcm_reset_condensation_diagnostics
   use lcm_grid_state, only: grid_state
   use lcm_coupling, only: lcm_couple_from_host
   use lcm_fields, only: fields
   use lcm_config_state, only: config_state, lcm_set_config
   use lcm_parameters, only: pi, rho_liq, gravity, specific_heat_dry_air, fac_cond
   use lcm_particle_state, only: cell_particles, lcm_add_particle, &
                                 lcm_reset_particle_cells
   use lcm_types, only: lcm_particle_t, liquid_no_in, lcm_var_t, &
      lcm_coupling_none, lcm_coupling_out
   use minimal_les_host, only: minimal_host_config, minimal_host_static_energy, &
                               minimal_host_qv, minimal_host_pressure, minimal_host_density, &
                               minimal_host_z_center, setup_minimal_les_host, &
                               minimal_host_nx_local, minimal_host_ny_local, minimal_host_nz, &
                               supply_minimal_host_fields

   implicit none

   real(real64), parameter :: initial_radius = 0.5e-6_real64
   real(real64), parameter :: aerosol_radius = 0.05e-6_real64
   real(real64), parameter :: test_temperature = 280.0_real64
   ! Process-response checks at 0.5 s and 0.4--0.8% supersaturation.
   ! In the 50 x 50 x 100 m test cell, this weight represents 40 droplets/cm3.
   ! Newton convergence stress cases are outside this fixture.
   integer(int64), parameter :: default_multiplicity = 10000000000000_int64
   real(real64), parameter :: relative_tolerance = 1.0e-10_real64
   logical :: use_transported_history = .false.
   real(real64) :: baseline_mass, no_koehler_mass
   real(real64) :: variable_thermal_mass, variable_diffusivity_mass
   real(real64) :: higher_supersaturation_mass, evaporation_mass
   real(real64) :: evaporation_radius, lem_growth_mass
   real(real64) :: initial_lem_qv, initial_lem_temperature
   real(real64) :: history_temperature(minimal_host_nx_local, minimal_host_ny_local, minimal_host_nz)
   real(real64) :: history_pressure(minimal_host_nx_local, minimal_host_ny_local, minimal_host_nz)
   real(real64) :: history_qv(minimal_host_nx_local, minimal_host_ny_local, minimal_host_nz)

   call setup_minimal_les_host()
   call prepare_supersaturated_cell()

   minimal_host_config%switch_lem_micro = .false.
   minimal_host_config%switch_analytical_micro = .false.
   minimal_host_config%switch_koehler_micro = .true.
   minimal_host_config%switch_variable_therco = .false.
   minimal_host_config%switch_variable_diffelq = .false.
   call lcm_set_config(minimal_host_config)

   if (.not. config_state%switch_koehler_micro) then
      error stop 'Kohler effects must be enabled by default'
   endif

   baseline_mass = run_growth_case(0.004_real64)
   call assert_true(baseline_mass > initial_particle_mass(), &
                    'supersaturated liquid droplet should grow')
   call assert_true(cell_particles(1,1,1)%particles(1)%qv == &
                    minimal_host_qv(1,1,1), &
                    'non-LEM growth should not change particle-local vapor')
   call assert_true(cell_particles(1,1,1)%particles(1)%temperature == &
                    test_temperature, &
                    'non-LEM growth should not change particle-local temperature')

   minimal_host_config%switch_koehler_micro = .false.
   call lcm_set_config(minimal_host_config)
   no_koehler_mass = run_growth_case(0.004_real64)
   call assert_greater(no_koehler_mass, baseline_mass, &
                       'Kohler curvature and solute should restrain growth here')

   minimal_host_config%switch_koehler_micro = .true.
   call lcm_set_config(minimal_host_config)
   higher_supersaturation_mass = run_growth_case(0.008_real64)
   call assert_greater(higher_supersaturation_mass, baseline_mass, &
                       'higher supersaturation should produce more growth')

   minimal_host_config%switch_variable_therco = .true.
   call lcm_set_config(minimal_host_config)
   variable_thermal_mass = run_growth_case(0.004_real64)
   call assert_greater(variable_thermal_mass, baseline_mass, &
                       'higher variable thermal conductivity should increase growth')

   minimal_host_config%switch_variable_therco = .false.
   minimal_host_config%switch_variable_diffelq = .true.
   call lcm_set_config(minimal_host_config)
   variable_diffusivity_mass = run_growth_case(0.004_real64)
   call assert_greater(variable_diffusivity_mass, baseline_mass, &
                       'higher variable vapor diffusivity should increase growth')

   minimal_host_config%switch_variable_diffelq = .false.
   call lcm_set_config(minimal_host_config)
   evaporation_mass = run_growth_case(-0.20_real64)
   evaporation_radius = radius_from_mass(evaporation_mass)
   call assert_true(evaporation_mass < initial_particle_mass(), &
                    'subsaturated liquid droplet should evaporate')
   call assert_true(evaporation_radius >= aerosol_radius * (1.0_real64 - 1.0e-12_real64), &
                    'evaporation should not shrink below dry aerosol radius')
   call assert_density_response('non-LEM')

   minimal_host_config%switch_lem_micro = .true.
   call lcm_set_config(minimal_host_config)
   initial_lem_qv = 1.004_real64 * &
      qsatw(test_temperature, minimal_host_pressure(1))
   initial_lem_temperature = test_temperature
   lem_growth_mass = run_growth_case(0.004_real64, 1000000_int64)
   call assert_true(lem_growth_mass > initial_particle_mass(1000000_int64), &
                    'LEM supersaturated droplet should grow')
   call assert_true(cell_particles(1,1,1)%particles(1)%qv < initial_lem_qv, &
                    'LEM condensation should reduce particle-local vapor')
   call assert_true(cell_particles(1,1,1)%particles(1)%temperature > &
                    initial_lem_temperature, &
                    'LEM condensation should warm the particle')
   call assert_true(abs(cell_particles(1,1,1)%particles(1)%eta - &
                    (cell_particles(1,1,1)%particles(1)%qv - &
                     qsatw(cell_particles(1,1,1)%particles(1)%temperature, &
                                  minimal_host_pressure(1)))) < 1.0e-14_real64, &
                    'LEM eta should reflect post-growth vapor and temperature')
   call assert_density_response('LEM')
   call assert_transported_history_response()
   call assert_shared_temperature_lifecycle()

contains

   subroutine assert_shared_temperature_lifecycle()
      type :: output_entry_t
         type(lcm_var_t), pointer :: variable => null()
      end type output_entry_t
      type(output_entry_t) :: outputs(4)
      integer :: n
      real(real64) :: water_before, temperature_before, vapor_before, mixing_ratio_change, ignored
      real(real64) :: returned_energy(minimal_host_nx_local,minimal_host_ny_local,minimal_host_nz)
      real(real64) :: returned_vapor(minimal_host_nx_local,minimal_host_ny_local,minimal_host_nz)
      real(real64) :: saved_history(3), current_history(3), gamaz, saved_diagnostic

      ! Output references carry metadata and observe subsequent process updates.
      outputs(1)%variable => fields%tabs_LCM
      outputs(2)%variable => fields%qv_LCM
      outputs(3)%variable => fields%condensation_mass
      outputs(4)%variable => fields%evaporation_mass
      call assert_true(outputs(1)%variable%var_name == 'temperature', 'working temperature output name')
      call assert_true(outputs(1)%variable%long_name == 'Grid cell air temperature', 'working temperature description')
      call assert_true(outputs(1)%variable%units == 'K', 'working temperature units')
      call assert_true(outputs(2)%variable%var_name == 'qv', 'working vapor output name')
      call assert_true(outputs(2)%variable%long_name == 'Water vapor mixing ratio per unit dry-air mass', &
                       'working vapor description')
      call assert_true(outputs(2)%variable%units == 'kg kg-1', 'working vapor units')
      call assert_true(outputs(3)%variable%var_name == 'condensation_mass', 'diagnostic output name')
      call assert_true(outputs(3)%variable%units == 'kg', 'raw diagnostic mass units')
      call assert_true(outputs(3)%variable%coupling_way == lcm_coupling_none, &
                       'internal diagnostics can be referenced for output')
      do n = 1, size(outputs)
         call assert_true(all(outputs(n)%variable%dimensions == [character(len=8) :: 'x', 'y', 'z']), &
                          'working field physical dimensions')
         call assert_true(all(outputs(n)%variable%expected_shape == &
                          [minimal_host_nx_local,minimal_host_ny_local,minimal_host_nz]), &
                          'working field configured shape')
         call assert_true(all(shape(outputs(n)%variable%values) == outputs(n)%variable%expected_shape), &
                          'working field allocated shape')
      enddo

      ignored = run_growth_case(0.004_real64)
      ! Model a temperature increment from another process between two growth calls.
      fields%tabs_LCM%values(1,1,1) = fields%tabs_LCM%values(1,1,1) + 0.2_real64
      temperature_before = fields%tabs_LCM%values(1,1,1)
      vapor_before = fields%qv_LCM%values(1,1,1)
      water_before = cell_particles(1,1,1)%particles(1)%mass_water
      call lcm_apply_diffusional_growth(0.5_real64,minimal_host_config%nstep_lcm_init+1)
      mixing_ratio_change = (cell_particles(1,1,1)%particles(1)%mass_water - water_before) / &
         (real(grid_state%dV(1),real64) * minimal_host_density(1))
      call assert_close(fields%tabs_LCM%values(1,1,1),temperature_before + fac_cond * mixing_ratio_change, &
                        'growth preserves heating from the previous process')
      call assert_close(fields%qv_LCM%values(1,1,1),vapor_before - mixing_ratio_change, 'growth preserves working vapor')
      call assert_close(outputs(1)%variable%values(1,1,1),temperature_before + fac_cond * mixing_ratio_change, &
                        'temperature output reference sees process heating')
      call assert_close(outputs(2)%variable%values(1,1,1),vapor_before - mixing_ratio_change, &
                        'vapor output reference sees process consumption')
      saved_diagnostic = mixing_ratio_change * real(grid_state%dV(1),real64) * minimal_host_density(1)
      call assert_close(outputs(3)%variable%values(1,1,1)+outputs(4)%variable%values(1,1,1),saved_diagnostic, &
                        'diagnostic references see net mass change including signed evaporation')
      ! The public host output returns the accumulated process results, not the inputs.
      gamaz = gravity / specific_heat_dry_air * minimal_host_z_center(1)
      call lcm_get_cell_mean_history(1,1,1,saved_history(1),saved_history(2),saved_history(3))
      call lcm_couple_to_host(returned_energy,returned_vapor)
      call assert_close(returned_energy(1,1,1),fields%tabs_LCM%values(1,1,1)+gamaz,'host receives updated static energy')
      call assert_close(returned_vapor(1,1,1),fields%qv_LCM%values(1,1,1),'host receives updated vapor')
      returned_energy = 0.0_real64
      returned_vapor = 0.0_real64
      call assert_close(fields%tabs_LCM%values(1,1,1),temperature_before+fac_cond*mixing_ratio_change, &
                        'host output arrays do not alias shared fields')
      call lcm_couple_from_host()
      call assert_close(outputs(3)%variable%values(1,1,1)+outputs(4)%variable%values(1,1,1),saved_diagnostic, &
                        'refreshing working fields preserves diagnostic totals')
      call lcm_get_cell_mean_history(1,1,1,current_history(1),current_history(2),current_history(3))
      call assert_true(all(current_history==saved_history),'coupling does not overwrite transported history')
      call lcm_couple_to_host(returned_energy,returned_vapor)
      call assert_true(all(abs(returned_energy-minimal_host_static_energy)<1.0e-12_real64), &
                       'static energy round trip across every cell and level')
      call assert_true(all(returned_vapor==minimal_host_qv),'vapor round trip across every cell and level')
      call assert_close(fields%tabs_LCM%values(1,1,1),test_temperature,'next advance starts from supplied host state')
      call assert_close(fields%qv_LCM%values(1,1,1),minimal_host_qv(1,1,1),'next advance refreshes vapor once')
      call assert_true(outputs(1)%variable%var_name == 'temperature' .and. outputs(1)%variable%units == 'K', &
                       'coupling preserves temperature metadata')
      call assert_true(outputs(2)%variable%var_name == 'qv' .and. outputs(2)%variable%units == 'kg kg-1', &
                       'coupling preserves vapor metadata')
      call assert_close(outputs(1)%variable%values(1,1,1),test_temperature, &
                        'temperature output reference survives host refresh')
      call assert_close(outputs(2)%variable%values(1,1,1),minimal_host_qv(1,1,1), &
                        'vapor output reference survives host refresh')
      ! Coupling direction does not determine the physical diagnostic reset lifecycle.
      outputs(3)%variable%coupling_way = lcm_coupling_out
      call lcm_reset_condensation_diagnostics()
      call assert_true(all(outputs(3)%variable%values == 0.0_real64), 'diagnostic reset clears the original array')
      call assert_true(all(outputs(4)%variable%values == 0.0_real64), 'diagnostic reset clears evaporation too')
      call assert_true(outputs(3)%variable%coupling_way == lcm_coupling_out, 'reset preserves coupling metadata')
      call assert_close(outputs(1)%variable%values(1,1,1),test_temperature, 'diagnostic reset preserves temperature')
      call assert_close(outputs(2)%variable%values(1,1,1),minimal_host_qv(1,1,1), 'diagnostic reset preserves vapor')
      outputs(3)%variable%coupling_way = lcm_coupling_none
   end subroutine assert_shared_temperature_lifecycle

   subroutine assert_close(actual,expected,message)
      real(real64),intent(in) :: actual,expected
      character(len=*),intent(in) :: message
      call assert_true(abs(actual-expected) <= 1.0e-12_real64 * max(abs(expected),1.0e-30_real64),message)
   end subroutine assert_close

   subroutine assert_transported_history_response()
      real(real64) :: baseline, saved_temperature, saved_pressure, saved_qv

      minimal_host_config%switch_lem_micro = .false.
      call lcm_set_config(minimal_host_config)
      history_temperature = test_temperature
      history_pressure = minimal_host_pressure(1)
      history_qv = 1.004_real64 * qsatw(test_temperature, minimal_host_pressure(1))
      use_transported_history = .true.
      call lcm_set_thermodynamic_history(history_temperature, history_pressure, history_qv)
      baseline = run_growth_case(0.004_real64)

      history_qv(1,1,1) = history_qv(1,1,1) / 1.02_real64
      call lcm_get_cell_mean_history(1,1,1,saved_temperature,saved_pressure,saved_qv)
      call assert_true(saved_qv == 1.004_real64 * qsatw(test_temperature, minimal_host_pressure(1)), &
                       'History remains unchanged until explicitly supplied again')
      call assert_greater(baseline, run_growth_case(0.004_real64), &
                          'Lower transported vapor should reduce non-LEM growth')
      history_qv = 1.004_real64 * qsatw(test_temperature, minimal_host_pressure(1))
      history_pressure(1,1,1) = 0.99_real64 * minimal_host_pressure(1)
      call assert_greater(baseline, run_growth_case(0.004_real64), &
                          'Lower transported pressure should reduce non-LEM growth')
      history_pressure = minimal_host_pressure(1)
      history_temperature(1,1,1) = test_temperature - 0.1_real64
      call assert_greater(run_growth_case(0.004_real64), baseline, &
                          'Lower transported temperature should increase non-LEM growth')
   end subroutine assert_transported_history_response

   subroutine assert_density_response(mode)
      character(len=*), intent(in) :: mode
      real(real64) :: initial_density, baseline_growth_mass, denser_growth_mass
      integer(int64), parameter :: multiplicity = default_multiplicity

      initial_density = minimal_host_density(1)
      baseline_growth_mass = run_growth_case(0.004_real64, multiplicity)
      minimal_host_density(1) = 2.0_real64 * initial_density
      denser_growth_mass = run_growth_case(0.004_real64, multiplicity)
      minimal_host_density(1) = initial_density

      ! These droplets are below the ventilation threshold. More air mass
      ! slows supersaturation depletion, leaving more vapor for growth.
      call assert_greater(denser_growth_mass, baseline_growth_mass, &
                          mode // ' growth should increase with air density')
   end subroutine assert_density_response

   subroutine prepare_supersaturated_cell()
      real(real64) :: gamaz

      gamaz = gravity / specific_heat_dry_air * minimal_host_z_center(1)
      minimal_host_static_energy(1,1,1) = test_temperature + gamaz
   end subroutine prepare_supersaturated_cell

   real(real64) function run_growth_case(supersaturation_ratio, multiplicity) &
      result(mass_after)
      real(real64), intent(in) :: supersaturation_ratio
      integer(int64), intent(in), optional :: multiplicity
      type(lcm_particle_t) :: particle
      real(real64) :: water_before, temperature_before, vapor_before, mixing_ratio_change

      call lcm_reset_particle_cells()
      minimal_host_qv(1,1,1) = (1.0_real64 + supersaturation_ratio) * &
         qsatw(test_temperature, minimal_host_pressure(1))
      particle%weight = default_multiplicity
      if (present(multiplicity)) particle%weight = multiplicity
      particle%particle_type = liquid_no_in
      particle%mass_water = (4.0_real64 / 3.0_real64) * pi * rho_liq * &
                            initial_radius**3 * real(particle%weight, real64)
      particle%mass_aero = minimal_host_config%rho_aero(1) * &
         (4.0_real64 / 3.0_real64) * pi * aerosol_radius**3 * &
         real(particle%weight, real64)
      particle%aerosol_portions(1) = 1.0_real64
      particle%temperature = test_temperature
      particle%qv = minimal_host_qv(1,1,1)
      particle%eta = particle%qv - &
         qsatw(test_temperature, minimal_host_pressure(1))
      particle%w_sedi = 0.0_real64
      call lcm_add_particle(1, 1, 1, particle)

      call supply_minimal_host_fields()
      if (.not. use_transported_history) then
         history_temperature = test_temperature
         history_pressure = minimal_host_pressure(1)
         history_qv = minimal_host_qv
      endif
      call lcm_set_thermodynamic_history(history_temperature, history_pressure, history_qv)
      call lcm_couple_from_host()
      water_before = cell_particles(1,1,1)%particles(1)%mass_water
      temperature_before = fields%tabs_LCM%values(1,1,1)
      vapor_before = fields%qv_LCM%values(1,1,1)
      call lcm_apply_diffusional_growth(0.5_real64, minimal_host_config%nstep_lcm_init + 1)
      mass_after = cell_particles(1,1,1)%particles(1)%mass_water
      mixing_ratio_change = (mass_after - water_before) / &
         (real(grid_state%dV(1),real64) * minimal_host_density(1))
      call assert_close(fields%tabs_LCM%values(1,1,1), temperature_before + fac_cond * mixing_ratio_change, &
                        'condensation/evaporation changes the shared cell temperature')
      call assert_close(fields%qv_LCM%values(1,1,1), vapor_before - mixing_ratio_change, &
                        'condensation/evaporation changes shared cell vapor')
      call assert_close(fields%last_temperature%values(1,1,1), fields%tabs_LCM%values(1,1,1), 'temperature history updated')
      call assert_close(fields%absolute_supersaturation%values(1,1,1), fields%qv_LCM%values(1,1,1) - &
         qsatw(fields%tabs_LCM%values(1,1,1),minimal_host_pressure(1)), 'absolute supersaturation updated')
      call assert_close(fields%relative_supersaturation%values(1,1,1), fields%absolute_supersaturation%values(1,1,1) / &
         qsatw(fields%tabs_LCM%values(1,1,1),minimal_host_pressure(1)), 'relative supersaturation updated')
      call assert_close(fields%static_energy_host%values(1,1,1), minimal_host_static_energy(1,1,1), &
                        'host temperature input is unchanged')
      call assert_close(fields%qv_host%values(1,1,1), minimal_host_qv(1,1,1), 'host vapor input is unchanged')
   end function run_growth_case

   real(real64) function initial_particle_mass(multiplicity) result(mass)
      integer(int64), intent(in), optional :: multiplicity
      real(real64) :: weight

      weight = real(default_multiplicity, real64)
      if (present(multiplicity)) weight = real(multiplicity, real64)
      mass = (4.0_real64 / 3.0_real64) * pi * rho_liq * initial_radius**3
      mass = mass * weight
   end function initial_particle_mass

   real(real64) function radius_from_mass(mass) result(radius)
      real(real64), intent(in) :: mass

      radius = (mass / ((4.0_real64 / 3.0_real64) * pi * rho_liq))** &
               (1.0_real64 / 3.0_real64)
   end function radius_from_mass

   subroutine assert_greater(value, reference, message)
      real(real64), intent(in) :: value, reference
      character(len=*), intent(in) :: message

      call assert_true(value > reference + &
         relative_tolerance * max(abs(reference), initial_particle_mass()), message)
   end subroutine assert_greater

   subroutine assert_true(condition, message)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: message

      if (.not. condition) error stop message
   end subroutine assert_true

end program test_condensation_growth_options
