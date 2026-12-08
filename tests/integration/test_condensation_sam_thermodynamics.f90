! Fixed physical inputs and mass baselines from the independent SAM-thermodynamics
! audit. This verifies thermodynamic wiring in standalone growth, not equivalence
! of the entire solver to the original SAM micro_condensation implementation.
program test_condensation_sam_thermodynamics
   use iso_fortran_env, only: real64, int64
   use lcm_coupling, only: lcm_couple_from_host
   use lcm_diffusional_growth, only: lcm_apply_diffusional_growth
   use lcm_host_interface, only: lcm_set_config, lcm_set_thermodynamic_history
   use lcm_saturation, only: qsatw
   use lcm_coupling, only: lcm_couple_from_host
   use lcm_parameters, only: pi,rho_liq,gravity,specific_heat_dry_air,fac_cond
   use lcm_particle_state, only: cell_particles,lcm_add_particle,lcm_reset_particle_cells
   use lcm_types, only: lcm_particle_t,liquid_no_in
   use lcm_microphysics_state, only: tabs_LCM,qv_LCM
   use minimal_les_host
   implicit none
   integer(int64), parameter :: weight=10000000000000_int64
   type(lcm_particle_t) :: particle
   character(len=512) :: filename,header
   real(real64) :: t,p,s,r,q,expected_mass,initial_mass,final_mass,change
   real(real64) :: ht(2,2,2),hp(2,2,2),hq(2,2,2)
   integer :: unit,status,koehler,lem,count

   call setup_minimal_les_host()
   minimal_host_density=1.1_real64
   minimal_host_config%switch_analytical_micro=.false.
   minimal_host_config%switch_variable_therco=.false.
   minimal_host_config%switch_variable_diffelq=.false.
   call get_command_argument(1,filename)
   open(newunit=unit,file=trim(filename),status='old',action='read')
   read(unit,'(a)') header
   count=0
   do
      read(unit,*,iostat=status) t,p,s,koehler,r,lem,q,expected_mass
      if(status<0) exit
      if(status/=0) error stop 'Invalid condensation reference data'
      minimal_host_config%switch_koehler_micro=koehler==1
      minimal_host_config%switch_lem_micro=lem==1
      call lcm_set_config(minimal_host_config)
      call lcm_reset_particle_cells()
      minimal_host_pressure=p
      minimal_host_static_energy=t
      minimal_host_static_energy(1,1,1)=t+gravity/specific_heat_dry_air*minimal_host_z_center(1)
      minimal_host_qv=q
      ht=t;hp=p;hq=q
      call supply_minimal_host_fields()
      call lcm_set_thermodynamic_history(ht,hp,hq)
      call lcm_couple_from_host()
      call near(q/qsatw(t,p)-1.0_real64,s,'independent initial supersaturation')
      particle=lcm_particle_t()
      particle%weight=weight
      particle%particle_type=liquid_no_in
      initial_mass=4.0_real64/3.0_real64*pi*rho_liq*r**3
      particle%mass_water=initial_mass*real(weight,real64)
      particle%mass_aero=minimal_host_config%rho_aero(1)*4.0_real64/3.0_real64*pi* &
         (0.05e-6_real64)**3*real(weight,real64)
      particle%aerosol_portions(1)=1.0_real64
      particle%temperature=t
      particle%qv=q
      particle%eta=q-qsatw(t,p)
      call lcm_add_particle(1,1,1,particle)
      call lcm_couple_from_host()
      call lcm_apply_diffusional_growth(0.5_real64,minimal_host_config%nstep_lcm_init+1)
      final_mass=cell_particles(1,1,1)%particles(1)%mass_water/real(weight,real64)
      call near(final_mass,expected_mass,'SAM-thermodynamics growth baseline')
      change=(final_mass-initial_mass)*real(weight,real64)/ &
         (minimal_host_dx*minimal_host_dy*minimal_host_dz(1)*minimal_host_density(1))
      call near(qv_LCM(1,1,1),q-change,'vapor feedback')
      call near(tabs_LCM(1,1,1),t+fac_cond*change,'thermal feedback')
      count=count+1
   enddo
   close(unit)
   if(count/=48) error stop 'Incomplete condensation reference coverage'
   print *, 'PASS: 48 fixed-input growth cases match SAM-thermodynamics baselines'
contains
   subroutine near(a,b,label)
      real(real64),intent(in) :: a,b
      character(len=*),intent(in) :: label
      if(abs(a-b)>1e-10_real64*max(abs(b),1e-30_real64)) then
         print *,label,t,s,koehler,r,lem,a,b
         error stop 'Condensation thermodynamics mismatch'
      endif
   end subroutine
end program
