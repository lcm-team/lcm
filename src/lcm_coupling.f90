!> Host input/output boundary for the shared LCM thermodynamic fields.
module lcm_coupling
   use iso_fortran_env, only: real64
   use lcm_grid_state, only: grid_state
   use lcm_host_fields, only: host_fields
   use lcm_microphysics_state, only: tabs_LCM, qv_LCM, &
      absolute_supersaturation, relative_supersaturation, qsatw_liquid
   use lcm_parameters, only: gravity, specific_heat_dry_air

   implicit none
   private
   public :: lcm_couple_from_host, lcm_get_thermodynamic_fields

contains

   !> Populate current fields once before processes; transported history is separate.
   subroutine lcm_couple_from_host()
      integer :: i, j, k
      real(real64) :: qsat, gamaz

      if (.not. allocated(tabs_LCM)) error stop 'LCM thermodynamic fields have not been allocated'
      qv_LCM(:,:,:) = host_fields%qv%values
      do k = 1, size(tabs_LCM,3)
         gamaz = gravity / specific_heat_dry_air * grid_state%grid%z_center(k)
         tabs_LCM(:,:,k) = host_fields%static_energy%values(:,:,k) - gamaz
         do j = 1, size(tabs_LCM,2)
            do i = 1, size(tabs_LCM,1)
               qsat = qsatw_liquid(tabs_LCM(i,j,k), host_fields%pressure%values(1,1,k))
               absolute_supersaturation(i,j,k) = qv_LCM(i,j,k) - qsat
               relative_supersaturation(i,j,k) = absolute_supersaturation(i,j,k) / qsat
            enddo
         enddo
      enddo
   end subroutine lcm_couple_from_host

   !> Copy current dry static energy [K] and vapor [kg/kg] into host-owned arrays.
   !! Call after lcm_advance; both outputs use the same units as the host inputs.
   subroutine lcm_get_thermodynamic_fields(static_energy, qv)
      real(real64), intent(out) :: static_energy(:,:,:), qv(:,:,:)
      integer :: k
      real(real64) :: gamaz

      if (.not. allocated(tabs_LCM)) error stop 'LCM thermodynamic fields have not been allocated'
      if (any(shape(static_energy) /= shape(tabs_LCM)) .or. &
          any(shape(qv) /= shape(qv_LCM))) then
         error stop 'LCM thermodynamic output shape does not match the local grid'
      endif
      do k = 1, size(tabs_LCM,3)
         gamaz = gravity / specific_heat_dry_air * grid_state%grid%z_center(k)
         static_energy(:,:,k) = tabs_LCM(:,:,k) + gamaz
      enddo
      qv(:,:,:) = qv_LCM
   end subroutine lcm_get_thermodynamic_fields

end module lcm_coupling
