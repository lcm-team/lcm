program test_field_storage
   use iso_fortran_env, only: real64
   use lcm_host_interface, only: lcm_var_t, lcm_allocate_field, lcm_set_field, lcm_coupling_inout

   implicit none

   type(lcm_var_t), target :: variable = lcm_var_t( &
      var_name='storage_test', long_name='Example working variable', units='K', &
      dimensions=[character(len=8) :: 'x','y','z'], coupling_way=lcm_coupling_inout)
   type(lcm_var_t) :: saved_metadata
   type(lcm_var_t) :: profile = lcm_var_t( &
      var_name='profile', units='Pa', dimensions=[character(len=8) :: '','','z'])
   real(real64), pointer :: values_view(:,:,:) => null()
   real(real64) :: supplied(2,3,4)
   character(len=64) :: mode

   call get_command_argument(1, mode)
   if (len_trim(mode) > 0) then
      call invalid_storage_case(trim(mode))
      error stop 'Expected field storage failure did not occur'
   endif

   variable%expected_shape = [2,3,4]
   saved_metadata = variable
   call lcm_allocate_field(variable, initial_value=4.5_real64)
   call require(all(shape(variable%values) == variable%expected_shape), 'allocation uses the configured shape')
   call require(all(variable%values == 4.5_real64), 'new allocation receives the optional initial value')

   ! Repeated allocation requests must preserve existing state and references.
   values_view => variable%values
   values_view(1,1,1) = 7.0_real64
   call lcm_allocate_field(variable, initial_value=0.0_real64)
   call require(variable%values(1,1,1) == 7.0_real64, 'repeated allocation does not reset current state')
   call require(variable%values(2,3,4) == 4.5_real64, 'repeated allocation preserves the remaining values')
   call require(associated(values_view, variable%values), 'repeated allocation retains existing storage')

   supplied = 9.0_real64
   call lcm_set_field(variable, supplied)
   call require(all(values_view == supplied), 'checked copy updates existing storage seen by references')
   call require(variable%var_name == saved_metadata%var_name, 'allocation/copy preserve the name')
   call require(variable%long_name == saved_metadata%long_name, 'allocation/copy preserve the description')
   call require(variable%units == saved_metadata%units, 'allocation/copy preserve the units')
   call require(all(variable%dimensions == saved_metadata%dimensions), 'allocation/copy preserve physical dimensions')
   call require(all(variable%expected_shape == saved_metadata%expected_shape), 'allocation/copy preserve configured shape')
   call require(variable%coupling_way == saved_metadata%coupling_way, 'allocation/copy preserve coupling direction')

   ! Allocation without initialization supports working fields populated later.
   profile%expected_shape = [1,1,4]
   call lcm_allocate_field(profile)
   call require(all(shape(profile%values) == [1,1,4]), 'singleton profile axes are valid storage')
   profile%values = 95000.0_real64
   call lcm_allocate_field(profile)
   call require(all(profile%values == 95000.0_real64), 'allocation alone never refreshes an existing profile')

contains

   subroutine invalid_storage_case(case_name)
      character(len=*), intent(in) :: case_name
      type(lcm_var_t) :: invalid = lcm_var_t(var_name='invalid_field')
      real(real64) :: input(2,3,4)

      input = 1.0_real64
      select case (case_name)
      case ('allocate_existing_shape_mismatch')
         invalid%expected_shape = [2,3,4]
         allocate(invalid%values(1,3,4))
         call lcm_allocate_field(invalid)
      case ('set_existing_shape_mismatch')
         invalid%expected_shape = [2,3,4]
         allocate(invalid%values(1,3,4))
         call lcm_set_field(invalid, input)
      case ('set_input_shape_mismatch')
         invalid%expected_shape = [2,3,4]
         call lcm_set_field(invalid, input(1:1,:,:))
      case default
         error stop 'Unknown field storage failure case'
      end select
   end subroutine invalid_storage_case

   subroutine require(condition, message)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: message

      if (.not. condition) error stop message
   end subroutine require

end program test_field_storage
