!> Host input/output boundary for the shared LCM thermodynamic fields.
module lcm_coupling
   use iso_fortran_env, only: real64
   use lcm_saturation, only: qsatw
   use lcm_grid_state, only: grid_state
   use lcm_fields, only: fields
   use lcm_parameters, only: gravity, specific_heat_dry_air

   implicit none
   private
   public :: lcm_couple_from_host, lcm_couple_to_host

contains

   !> Populate current fields once before processes; transported history is separate.
   subroutine lcm_couple_from_host()
      integer :: i, j, k
      real(real64) :: qsat, gamaz

      if (.not. allocated(fields%tabs_LCM%values)) error stop 'LCM thermodynamic fields have not been allocated'
      fields%qv_LCM%values(:,:,:) = fields%qv_host%values
      do k = 1, size(fields%tabs_LCM%values,3)
         gamaz = gravity / specific_heat_dry_air * grid_state%grid%z_center(k)
         fields%tabs_LCM%values(:,:,k) = fields%static_energy_host%values(:,:,k) - gamaz
         do j = 1, size(fields%tabs_LCM%values,2)
            do i = 1, size(fields%tabs_LCM%values,1)
               qsat = qsatw(fields%tabs_LCM%values(i,j,k), fields%pressure%values(1,1,k))
               fields%absolute_supersaturation%values(i,j,k) = fields%qv_LCM%values(i,j,k) - qsat
               fields%relative_supersaturation%values(i,j,k) = fields%absolute_supersaturation%values(i,j,k) / qsat
            enddo
         enddo
      enddo
   end subroutine lcm_couple_from_host

   !> Copy current dry static energy [K] and vapor [kg/kg] into host-owned arrays.
   !! Call after lcm_advance; both outputs use the same units as the host inputs.
   subroutine lcm_couple_to_host(static_energy, qv)
      real(real64), intent(out) :: static_energy(:,:,:), qv(:,:,:)
      integer :: k
      real(real64) :: gamaz

      if (.not. allocated(fields%tabs_LCM%values)) error stop 'LCM thermodynamic fields have not been allocated'
      if (any(shape(static_energy) /= shape(fields%tabs_LCM%values)) .or. &
          any(shape(qv) /= shape(fields%qv_LCM%values))) then
         error stop 'LCM thermodynamic output shape does not match the local grid'
      endif
      do k = 1, size(fields%tabs_LCM%values,3)
         gamaz = gravity / specific_heat_dry_air * grid_state%grid%z_center(k)
         static_energy(:,:,k) = fields%tabs_LCM%values(:,:,k) + gamaz
      enddo
      qv(:,:,:) = fields%qv_LCM%values
   end subroutine lcm_couple_to_host

end module lcm_coupling
