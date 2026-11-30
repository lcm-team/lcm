!> LCM-owned atmospheric field state supplied by the host model.
module lcm_field_state
   use iso_fortran_env, only: real64
   use lcm_types, only: lcm_variable_t, lcm_fields_t

   implicit none
   private

   public :: field_state
   public :: lcm_set_field
   public :: lcm_configure_field_shapes

   ! Writable through the host facade so callers can pass individual variables.
   type(lcm_fields_t), save :: field_state

contains

   !> Define atmospheric input sizes once during grid setup; allocate no values.
   subroutine lcm_configure_field_shapes(nx, ny, nz)
      integer, intent(in) :: nx, ny, nz

      if (any([nx,ny,nz] <= 0)) error stop "LCM field sizes must be positive"
      field_state%u%expected_shape = [nx+1,ny,nz]
      field_state%v%expected_shape = [nx,ny+1,nz]
      field_state%w%expected_shape = [nx,ny,nz+1]
      field_state%static_energy%expected_shape = [nx,ny,nz]
      field_state%temperature%expected_shape = [nx,ny,nz]
      field_state%qv%expected_shape = [nx,ny,nz]
      field_state%cloud_liquid%expected_shape = [nx,ny,nz]
      field_state%dry_air_density%expected_shape = [nx,ny,nz]
      field_state%pressure%expected_shape = [nz,1,1]
      field_state%density%expected_shape = [nz,1,1]
   end subroutine lcm_configure_field_shapes

   !> Copy one explicitly selected variable into LCM-owned storage.
   !! Its expected shape must be configured before the first copy.
   !! Only values are updated; metadata and the allocated shape are preserved.
   subroutine lcm_set_field(variable, field)
      type(lcm_variable_t), intent(inout) :: variable
      real(real64), intent(in) :: field(:,:,:)

      if (any(variable%expected_shape <= 0)) then
         error stop "LCM field shape is not configured: " // trim(variable%var_name)
      endif
      if (any(shape(field) /= variable%expected_shape)) then
         error stop "LCM " // trim(variable%var_name) // " field shape does not match its configured size"
      endif
      if (allocated(variable%values)) then
         if (any(shape(variable%values) /= shape(field))) then
            error stop "LCM cannot resize an initialized field: " // trim(variable%var_name)
         endif
      else
         allocate(variable%values, mold=field)
      endif
      variable%values(:,:,:) = field
   end subroutine lcm_set_field

end module lcm_field_state
