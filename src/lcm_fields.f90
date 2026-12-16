!> LCM-owned input, working and diagnostic fields with their common metadata.
module lcm_fields
   use iso_fortran_env, only: real64
   use lcm_types, only: lcm_var_t, lcm_fields_t

   implicit none
   private

   public :: fields
   public :: lcm_allocate_field
   public :: lcm_set_field
   public :: lcm_configure_field_shapes

   ! The single owner. TARGET lets external registries reference complete members.
   ! Values remain allocatable and are never owned by an output registry.
   type(lcm_fields_t), target, save :: fields

contains

   !> Define local storage shapes during grid setup; allocate no values.
   subroutine lcm_configure_field_shapes(nx, ny, nz)
      integer, intent(in) :: nx, ny, nz

      fields%u%expected_shape = [nx+1,ny,nz]
      fields%v%expected_shape = [nx,ny+1,nz]
      fields%w%expected_shape = [nx,ny,nz+1]
      fields%static_energy_host%expected_shape = [nx,ny,nz]
      fields%qv_host%expected_shape = [nx,ny,nz]
      fields%cloud_liquid%expected_shape = [nx,ny,nz]
      fields%dry_air_density%expected_shape = [nx,ny,nz]
      fields%pressure%expected_shape = [1,1,nz]
      fields%density%expected_shape = [1,1,nz]
      fields%tabs_LCM%expected_shape = [nx,ny,nz]
      fields%qv_LCM%expected_shape = [nx,ny,nz]
      fields%absolute_supersaturation%expected_shape = [nx,ny,nz]
      fields%relative_supersaturation%expected_shape = [nx,ny,nz]
      fields%last_temperature%expected_shape = [nx,ny,nz]
      fields%transported_temperature%expected_shape = [nx,ny,nz]
      fields%transported_pressure%expected_shape = [nx,ny,nz]
      fields%transported_qv%expected_shape = [nx,ny,nz]
      fields%condensation_mass%expected_shape = [nx,ny,nz]
      fields%evaporation_mass%expected_shape = [nx,ny,nz]
      fields%activation_weight%expected_shape = [nx,ny,nz]
      fields%deactivation_weight%expected_shape = [nx,ny,nz]
      fields%breakup_number%expected_shape = [nx,ny,nz]
      fields%coalescence_mass%expected_shape = [nx,ny,nz]
      fields%icebreak_number%expected_shape = [nx,ny,nz]
      fields%aggregation_mass%expected_shape = [nx,ny,nz]
      fields%shattering_number%expected_shape = [nx,ny,nz]
      fields%d2_number%expected_shape = [nx,ny,nz]
      fields%riming_mass%expected_shape = [nx,ny,nz]
      fields%rime_splinter_number%expected_shape = [nx,ny,nz]
      fields%breakup_number_profile%expected_shape = [1,1,nz]
      fields%coal_prof%expected_shape = [1,1,nz]
      fields%aut_prof%expected_shape = [1,1,nz]
      fields%acc_prof%expected_shape = [1,1,nz]
      fields%icebrk_prof%expected_shape = [1,1,nz]
      fields%agg_prof%expected_shape = [1,1,nz]
      fields%ds_prof%expected_shape = [1,1,nz]
      fields%d2_prof%expected_shape = [1,1,nz]
      fields%rim_prof%expected_shape = [1,1,nz]
      fields%frz_prof%expected_shape = [1,1,nz]
      fields%rs_prof%expected_shape = [1,1,nz]
      fields%reference_temperature%expected_shape = [1,1,nz]
      fields%liquid_sedimentation_flux%expected_shape = [nx,ny,nz]
      fields%ice_sedimentation_flux%expected_shape = [nx,ny,nz]
      fields%cold_sedimentation_flux%expected_shape = [nx,ny,nz]
      fields%warm_sedimentation_flux%expected_shape = [nx,ny,nz]
      fields%sfx_prof%expected_shape = [1,1,nz]
      fields%precsfc%expected_shape = [nx,ny,1]
      fields%prec_xy%expected_shape = [nx,ny,1]
   end subroutine lcm_configure_field_shapes

   !> Allocate from the configured shape, or validate and retain existing storage.
   !! initial_value is applied only to newly allocated values. Repeated calls
   !! preserve data and metadata; resetting a field remains an explicit operation.
   subroutine lcm_allocate_field(variable, initial_value)
      type(lcm_var_t), intent(inout) :: variable
      real(real64), intent(in), optional :: initial_value

      if (allocated(variable%values)) then
         if (any(shape(variable%values) /= variable%expected_shape)) then
            error stop "LCM " // trim(variable%var_name) // " allocated field shape does not match its configured size"
         endif
         return
      endif

      allocate(variable%values(variable%expected_shape(1), variable%expected_shape(2), variable%expected_shape(3)))
      if (present(initial_value)) variable%values = initial_value
   end subroutine lcm_allocate_field

   !> Checked array copy into any explicitly selected variable, including inputs.
   !! Its expected shape must be configured before the first copy. Missing storage
   !! is allocated; existing storage and all metadata are preserved. Coupling
   !! direction neither restricts this generic copy nor triggers a host refresh.
   subroutine lcm_set_field(variable, field)
      type(lcm_var_t), intent(inout) :: variable
      real(real64), intent(in) :: field(:,:,:)

      if (any(shape(field) /= variable%expected_shape)) then
         error stop "LCM " // trim(variable%var_name) // " field shape does not match its configured size"
      endif
      call lcm_allocate_field(variable)
      variable%values(:,:,:) = field
   end subroutine lcm_set_field

end module lcm_fields
