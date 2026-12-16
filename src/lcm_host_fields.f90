!> LCM-owned atmospheric field state supplied by the host model.
module lcm_host_fields
   use iso_fortran_env, only: real64
   use lcm_types, only: lcm_var_t, lcm_host_fields_t, lcm_diag_fields_t, lcm_list_fields_t

   implicit none
   private

   public :: host_fields
   public :: diag_fields
   public :: list_host_fields
   public :: list_diag_fields
   public :: lcm_set_field
   public :: lcm_configure_field_shapes
   public :: lcm_generate_list_fields

   ! Writable through the host facade so callers can pass individual variables.
   type(lcm_host_fields_t), target, save :: host_fields
   ! Diagnostic fields calculated and used anywhere inside LCM
   type(lcm_diag_fields_t), target, save :: diag_fields

   ! lists of individual fields for looping & var_name searching
   type(lcm_list_fields_t), allocatable :: list_host_fields(:), list_diag_fields(:)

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

      diag_fields%temp%expected_shape = [nx,ny,nz]
   end subroutine lcm_configure_field_shapes

   subroutine lcm_generate_list_fields()
      !if (allocated(list_host_fields)) deallocate(list_host_fields)
      call lcm_append_field(list_host_fields, host_fields%u)
      call lcm_append_field(list_host_fields, host_fields%v)
      call lcm_append_field(list_host_fields, host_fields%w)
      call lcm_append_field(list_host_fields, host_fields%static_energy)
      call lcm_append_field(list_host_fields, host_fields%qv)
      call lcm_append_field(list_host_fields, host_fields%cloud_liquid)
      call lcm_append_field(list_host_fields, host_fields%dry_air_density)
      call lcm_append_field(list_host_fields, host_fields%pressure)
      call lcm_append_field(list_host_fields, host_fields%density)

      !if (allocated(list_diag_fields)) deallocate(list_diag_fields)
      call lcm_append_field(list_diag_fields, diag_fields%temp)
   end subroutine lcm_generate_list_fields

   subroutine lcm_append_field(list_fields, field)
      type(lcm_list_fields_t), allocatable, intent(inout) :: list_fields(:)
      type(lcm_var_t), target, intent(in)                 :: field
      type(lcm_list_fields_t), allocatable :: tmp_list(:)
      integer                              :: n

      if (.not. allocated(list_fields)) then
         allocate(list_fields(1))
         list_fields(1)%p => field
      else
         n = size(list_fields)
         allocate(tmp_list(n+1))
         tmp_list(1:n) = list_fields(1:n)
         tmp_list(n+1)%p => field
         call move_alloc(from=tmp_list, to=list_fields)
      endif
   end subroutine lcm_append_field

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
