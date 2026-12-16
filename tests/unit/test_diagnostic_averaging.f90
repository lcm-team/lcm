program test_diagnostic_averaging
   use lcm_fields, only: fields
   use lcm_types, only: lcm_var_t, lcm_coupling_none
   use iso_fortran_env, only: real64
   use minimal_les_host, only: setup_minimal_les_host, minimal_host_config
   use lcm_host_interface, only: lcm_set_config, &
      diagnostics_ready, diagnostic_step_count, diagnostic_elapsed_time
   use lcm_microphysics_state, only: lcm_reset_microphysics_diagnostics, lcm_add_condensation_diagnostics
   implicit none
   real(real64), parameter :: dt(4) = [.25_real64,.5_real64,1.25_real64,2._real64]
   real(real64), parameter :: increment(4) = [2._real64,3._real64,7._real64,5._real64]
   real(real64) :: total, elapsed
   type(lcm_var_t), pointer :: profile_output => null()
   integer :: step
   character(len=32) :: mode
   call get_command_argument(1,mode)
   call setup_minimal_les_host()
   if (trim(mode) == 'invalid_interval') then
      minimal_host_config%nsave3D_mod = 0
      call lcm_set_config(minimal_host_config)
      stop
   endif
   profile_output => fields%coal_prof
   call require(all(shape(profile_output%values) == [1,1,size(fields%qv_LCM%values,3)]), &
                'profile storage uses singleton horizontal axes')
   call require(all(profile_output%dimensions == [character(len=8) :: '','','z']), &
                'profile metadata exposes only the vertical dimension')
   call require(profile_output%var_name == 'coal_prof' .and. profile_output%units == 'kg', &
                'profile output reference includes raw-mass metadata')
   call require(profile_output%coupling_way == lcm_coupling_none, 'internal profiles remain available to output')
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
      fields%breakup_number%values(1,1,1)=fields%breakup_number%values(1,1,1)+5*increment(step)
      fields%coalescence_mass%values(1,1,1)=fields%coalescence_mass%values(1,1,1)+6*increment(step)
      fields%icebreak_number%values(1,1,1)=fields%icebreak_number%values(1,1,1)+7*increment(step)
      fields%aggregation_mass%values(1,1,1)=fields%aggregation_mass%values(1,1,1)+8*increment(step)
      fields%shattering_number%values(1,1,1)=fields%shattering_number%values(1,1,1)+9*increment(step)
      fields%d2_number%values(1,1,1)=fields%d2_number%values(1,1,1)+10*increment(step)
      fields%riming_mass%values(1,1,1)=fields%riming_mass%values(1,1,1)+11*increment(step)
      fields%rime_splinter_number%values(1,1,1)=fields%rime_splinter_number%values(1,1,1)+12*increment(step)
      fields%coal_prof%values(1,1,1)=6*increment(step)
      call require(diagnostic_step_count==mod(step-1,3)+1,'window step count')
      call require(diagnostics_ready .eqv. (step==3),'ready only after a complete window')
      call near(diagnostic_elapsed_time,elapsed,'actual duration with varying timestep')
      call check_budget(fields%condensation_mass%values,1*total)
      call check_budget(fields%evaporation_mass%values,2*total)
      call check_budget(fields%activation_weight%values,3*total)
      call check_budget(fields%deactivation_weight%values,4*total)
      call check_budget(fields%breakup_number%values,5*total)
      call check_budget(fields%coalescence_mass%values,6*total)
      call check_budget(fields%icebreak_number%values,7*total)
      call check_budget(fields%aggregation_mass%values,8*total)
      call check_budget(fields%shattering_number%values,9*total)
      call check_budget(fields%d2_number%values,10*total)
      call check_budget(fields%riming_mass%values,11*total)
      call check_budget(fields%rime_splinter_number%values,12*total)
      call near(profile_output%values(1,1,1),6*increment(step),'profile reference sees only the current step')
   enddo
   minimal_host_config%nsave3D_mod=4
   call lcm_set_config(minimal_host_config)
   call lcm_reset_microphysics_diagnostics(.5_real64)
   call require(diagnostic_step_count==1.and..not.diagnostics_ready,'changing interval starts a fresh window')
   call require(all(fields%coalescence_mass%values==0),'interval change clears old totals')
   minimal_host_config%avg_micro_flag=.false.
   call lcm_set_config(minimal_host_config)
   call lcm_reset_microphysics_diagnostics(.5_real64)
   fields%coalescence_mass%values=123
   call lcm_reset_microphysics_diagnostics(.25_real64)
   call require(diagnostics_ready.and.diagnostic_step_count==1,'nonaveraged mode ready each step')
   call require(all(fields%coalescence_mass%values==0),'nonaveraged mode resets cell fields')
   call near(diagnostic_elapsed_time,.25_real64,'nonaveraged duration')
   minimal_host_config%avg_micro_flag=.true.
   minimal_host_config%nsave3D_mod=1
   call lcm_set_config(minimal_host_config)
   call lcm_reset_microphysics_diagnostics(.5_real64)
   fields%coalescence_mass%values=123
   call lcm_reset_microphysics_diagnostics(.5_real64)
   call require(diagnostics_ready.and.diagnostic_step_count==1.and.all(fields%coalescence_mass%values==0), &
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
      fields%breakup_number_profile%values(1,1,:)=123
      fields%coal_prof%values(1,1,:)=123
      fields%aut_prof%values(1,1,:)=123
      fields%acc_prof%values(1,1,:)=123
      fields%icebrk_prof%values(1,1,:)=123
      fields%agg_prof%values(1,1,:)=123
      fields%ds_prof%values(1,1,:)=123
      fields%d2_prof%values(1,1,:)=123
      fields%rim_prof%values(1,1,:)=123
      fields%frz_prof%values(1,1,:)=123
      fields%rs_prof%values(1,1,:)=123
   end subroutine
   logical function profiles_zero()
      profiles_zero=all(fields%breakup_number_profile%values(1,1,:)==0).and.all(fields%coal_prof%values(1,1, &
         :)==0).and.all(fields%aut_prof%values(1,1,:)==0).and. &
         all(fields%acc_prof%values(1,1,:)==0).and.all(fields%icebrk_prof%values(1,1,:)==0).and. &
         all(fields%agg_prof%values(1,1,:)==0).and.all(fields%ds_prof%values(1,1,:)==0).and. &
         all(fields%d2_prof%values(1,1,:)==0).and.all(fields%rim_prof%values(1,1,:)==0).and. &
         all(fields%frz_prof%values(1,1,:)==0).and.all(fields%rs_prof%values(1,1,:)==0)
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
