program test_diagnostic_averaging
   use iso_fortran_env, only: real64
   use minimal_les_host, only: setup_minimal_les_host, minimal_host_config
   use lcm_host_interface, only: lcm_set_config, &
      diagnostics_ready, diagnostic_step_count, diagnostic_elapsed_time
   use lcm_microphysics_state, only: lcm_reset_microphysics_diagnostics, lcm_add_condensation_diagnostics, &
      condensation_mass, evaporation_mass, activation_weight, deactivation_weight, &
      breakup_number, breakup_number_profile, coalescence_mass, coal_prof, aut_prof, acc_prof, &
      icebreak_number, icebrk_prof, aggregation_mass, agg_prof, shattering_number, ds_prof, &
      d2_number, d2_prof, riming_mass, rime_splinter_number, rim_prof, frz_prof, rs_prof
   implicit none
   real(real64), parameter :: dt(4) = [.25_real64,.5_real64,1.25_real64,2._real64]
   real(real64), parameter :: increment(4) = [2._real64,3._real64,7._real64,5._real64]
   real(real64) :: total, elapsed
   integer :: step
   character(len=32) :: mode
   call get_command_argument(1,mode)
   call setup_minimal_les_host()
   if (trim(mode) == 'invalid_interval') then
      minimal_host_config%nsave3D_mod = 0
      call lcm_set_config(minimal_host_config)
      stop
   endif
   minimal_host_config%avg_micro_flag = .true.
   minimal_host_config%nsave3D_mod = 3
   call lcm_set_config(minimal_host_config)
   total=0
   elapsed=0
   do step=1,4
      call seed_profiles()
      call lcm_reset_microphysics_diagnostics(dt(step))
      call require(profiles_zero(),'all vertical profiles reset every step')
      if (step==4) then
         total=0
         elapsed=0
      endif
      total=total+increment(step)
      elapsed=elapsed+dt(step)
      call lcm_add_condensation_diagnostics(1,1,1,increment(step), &
         2*increment(step),3*increment(step),4*increment(step))
      breakup_number(1,1,1)=breakup_number(1,1,1)+5*increment(step)
      coalescence_mass(1,1,1)=coalescence_mass(1,1,1)+6*increment(step)
      icebreak_number(1,1,1)=icebreak_number(1,1,1)+7*increment(step)
      aggregation_mass(1,1,1)=aggregation_mass(1,1,1)+8*increment(step)
      shattering_number(1,1,1)=shattering_number(1,1,1)+9*increment(step)
      d2_number(1,1,1)=d2_number(1,1,1)+10*increment(step)
      riming_mass(1,1,1)=riming_mass(1,1,1)+11*increment(step)
      rime_splinter_number(1,1,1)=rime_splinter_number(1,1,1)+12*increment(step)
      coal_prof(1)=6*increment(step)
      call require(diagnostic_step_count==mod(step-1,3)+1,'window step count')
      call require(diagnostics_ready .eqv. (step==3),'ready only after a complete window')
      call near(diagnostic_elapsed_time,elapsed,'actual duration with varying timestep')
      call check_budget(condensation_mass,1*total)
      call check_budget(evaporation_mass,2*total)
      call check_budget(activation_weight,3*total)
      call check_budget(deactivation_weight,4*total)
      call check_budget(breakup_number,5*total)
      call check_budget(coalescence_mass,6*total)
      call check_budget(icebreak_number,7*total)
      call check_budget(aggregation_mass,8*total)
      call check_budget(shattering_number,9*total)
      call check_budget(d2_number,10*total)
      call check_budget(riming_mass,11*total)
      call check_budget(rime_splinter_number,12*total)
      call near(coal_prof(1),6*increment(step),'profile holds only current step')
   enddo
   minimal_host_config%nsave3D_mod=4
   call lcm_set_config(minimal_host_config)
   call lcm_reset_microphysics_diagnostics(.5_real64)
   call require(diagnostic_step_count==1.and..not.diagnostics_ready,'changing interval starts a fresh window')
   call require(all(coalescence_mass==0),'interval change clears old totals')
   minimal_host_config%avg_micro_flag=.false.
   call lcm_set_config(minimal_host_config)
   call lcm_reset_microphysics_diagnostics(.5_real64)
   coalescence_mass=123
   call lcm_reset_microphysics_diagnostics(.25_real64)
   call require(diagnostics_ready.and.diagnostic_step_count==1,'nonaveraged mode ready each step')
   call require(all(coalescence_mass==0),'nonaveraged mode resets cell fields')
   call near(diagnostic_elapsed_time,.25_real64,'nonaveraged duration')
   minimal_host_config%avg_micro_flag=.true.
   minimal_host_config%nsave3D_mod=1
   call lcm_set_config(minimal_host_config)
   call lcm_reset_microphysics_diagnostics(.5_real64)
   coalescence_mass=123
   call lcm_reset_microphysics_diagnostics(.5_real64)
   call require(diagnostics_ready.and.diagnostic_step_count==1.and.all(coalescence_mass==0), &
                'one-step averaging is instantaneous')
   print *,'PASS: accumulated cell budgets, profiles, diagnostic intervals, variable dt and mode changes.'
contains
   subroutine check_budget(values,expected)
      real(real64),intent(in)::values(:,:,:),expected
      call near(values(1,1,1),expected,'raw cell budget accumulates over the interval')
      call require(all(values(2,:,:)==0).and.all(values(:,2,:)==0).and.all(values(:,:,2)==0), &
                   'inactive cells remain zero')
   end subroutine
   subroutine seed_profiles()
      breakup_number_profile=123;coal_prof=123;aut_prof=123;acc_prof=123;icebrk_prof=123;agg_prof=123
      ds_prof=123;d2_prof=123;rim_prof=123;frz_prof=123;rs_prof=123
   end subroutine
   logical function profiles_zero()
      profiles_zero=all(breakup_number_profile==0).and.all(coal_prof==0).and.all(aut_prof==0).and. &
         all(acc_prof==0).and.all(icebrk_prof==0).and.all(agg_prof==0).and.all(ds_prof==0).and. &
         all(d2_prof==0).and.all(rim_prof==0).and.all(frz_prof==0).and.all(rs_prof==0)
   end function
   subroutine near(actual,expected,message)
      real(real64),intent(in)::actual,expected
      character(*),intent(in)::message
      call require(abs(actual-expected)<=1e-12_real64*max(abs(expected),1e-30_real64),message)
   end subroutine
   subroutine require(ok,message)
      logical,intent(in)::ok
      character(*),intent(in)::message
      if(.not.ok)then
         print *,message
         error stop 1
      endif
   end subroutine
end program
