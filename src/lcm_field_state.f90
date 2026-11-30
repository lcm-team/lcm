!> LCM-owned atmospheric field state supplied by the host model.
module lcm_field_state
   use iso_fortran_env, only: real64
   use lcm_grid_state, only: grid_state
   use lcm_types, only: lcm_variable_t, lcm_fields_t

   implicit none
   private

   public :: field_state
   public :: lcm_set_field

   ! Writable through the host facade so callers can pass individual variables.
   type(lcm_fields_t), save :: field_state

contains

   !> Copy one explicitly selected variable into LCM-owned storage.
   !! The host supplies updated fields before initialization and each advance.
   !! Dimensions describe the physical grid axes; unnamed axes must be singleton.
   !! Hosts reshape vertical profiles to (nz,1,1) before calling this routine.
   !! Only values are updated; metadata and the allocated shape are preserved.
   subroutine lcm_set_field(variable, field)
      type(lcm_variable_t), intent(inout) :: variable
      real(real64), intent(in) :: field(:,:,:)
      character(len=8), parameter :: axes(6) = &
         [character(len=8) :: "x", "y", "z", "x_face", "y_face", "z_face"]
      integer :: lengths(6), expected_shape(3), axis, coordinate

      if (.not. grid_state%is_set) then
         error stop "LCM grid must be initialized before setting fields"
      endif
      lengths(1:3) = [grid_state%grid%nx_local, grid_state%grid%ny_local, grid_state%grid%nz]
      lengths(4:6) = lengths(1:3) + 1
      expected_shape = 1
      do axis = 1, 3
         if (len_trim(variable%dimensions(axis)) == 0) cycle
         coordinate = findloc(axes, variable%dimensions(axis), dim=1)
         if (coordinate == 0) then
            error stop "LCM unknown dimension for " // trim(variable%var_name) // &
                       ": " // trim(variable%dimensions(axis))
         endif
         expected_shape(axis) = lengths(coordinate)
      enddo
      if (any(shape(field) /= expected_shape)) then
         error stop "LCM " // trim(variable%var_name) // " field shape does not match the grid"
      endif
      if (allocated(variable%values)) then
         if (any(shape(variable%values) /= shape(field))) then
            error stop "LCM cannot resize an initialized field: " // trim(variable%var_name)
         endif
      else
         allocate(variable%values, mold=field)
      endif
      variable%values = field
   end subroutine lcm_set_field

end module lcm_field_state
