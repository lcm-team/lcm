!> LCM-owned atmospheric field state supplied by the host model.
module lcm_host_fields
   use iso_fortran_env, only: real64
   use lcm_types, only: lcm_var_t, lcm_host_fields_t

   implicit none
   private

   public :: host_fields
   public :: lcm_set_field
   public :: lcm_configure_field_shapes

   ! Writable through the host facade so callers can pass individual variables.
   type(lcm_host_fields_t), save :: host_fields

contains

   !> Define atmospheric input sizes once during grid setup; allocate no values.
   subroutine lcm_configure_field_shapes(nx, ny, nz)
      integer, intent(in) :: nx, ny, nz

      host_fields%u%expected_shape = [nx+1,ny,nz]
      host_fields%v%expected_shape = [nx,ny+1,nz]
      host_fields%w%expected_shape = [nx,ny,nz+1]
      host_fields%static_energy%expected_shape = [nx,ny,nz]
      host_fields%qv%expected_shape = [nx,ny,nz]
      host_fields%cloud_liquid%expected_shape = [nx,ny,nz]
      host_fields%dry_air_density%expected_shape = [nx,ny,nz]
      host_fields%pressure%expected_shape = [1,1,nz]
      host_fields%density%expected_shape = [1,1,nz]
      host_fields%reference_temperature%expected_shape = [1,1,nz]
   end subroutine lcm_configure_field_shapes

   !> Copy one explicitly selected variable into LCM-owned storage.
   !! Its expected shape must be configured before the first copy.
   !! Only values are updated; metadata and the allocated shape are preserved.
   subroutine lcm_set_field(variable, field)
      type(lcm_var_t), intent(inout) :: variable
      real(real64), intent(in) :: field(:,:,:)

      if (any(shape(field) /= variable%expected_shape)) then
         error stop "LCM " // trim(variable%var_name) // " field shape does not match its configured size"
      endif
      if (.not. allocated(variable%values)) allocate(variable%values, mold=field)
      variable%values(:,:,:) = field
   end subroutine lcm_set_field

end module lcm_host_fields
