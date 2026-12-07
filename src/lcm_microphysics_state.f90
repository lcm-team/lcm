!> Shared LCM microphysics state for physical-process history and diagnostics.
!!
!! Transported thermodynamic history is supplied by the host before process
!! calls. Raw process increments are diagnostic state with a separate reset
!! lifecycle. Working temperature and vapor retain changes between processes;
!! lcm_coupling populates these arrays from host input before process calls.
module lcm_microphysics_state
   use iso_fortran_env, only: real64
   use lcm_config_state, only: config_state
   use lcm_grid_state, only: grid_state
   use lcm_parameters, only: epsv

   implicit none
   private

   public :: lcm_initialize_microphysics_state
   public :: lcm_set_thermodynamic_history
   public :: lcm_get_cell_mean_history
   public :: lcm_reset_condensation_diagnostics
   public :: lcm_add_condensation_diagnostics
   public :: breakup_number, breakup_number_profile
   public :: coalescence_mass, coal_prof, aut_prof, acc_prof
   public :: icebreak_number, icebrk_prof
   public :: aggregation_mass, agg_prof
   public :: shattering_number, ds_prof
   public :: d2_number, d2_prof
   public :: riming_mass, rime_splinter_number, rim_prof, frz_prof, rs_prof
   public :: tabs_LCM, qv_LCM, absolute_supersaturation, relative_supersaturation, last_temperature
   public :: qsatw_liquid, esatw_liquid
   public :: esati

   real(real64), allocatable :: transported_temperature(:,:,:)
   real(real64), allocatable :: transported_pressure(:,:,:)
   real(real64), allocatable :: transported_qv(:,:,:)

   ! Shared working fields: seed once before processes, then retain their changes.
   real(real64), allocatable :: tabs_LCM(:,:,:), qv_LCM(:,:,:)
   real(real64), allocatable :: absolute_supersaturation(:,:,:), relative_supersaturation(:,:,:)
   real(real64), allocatable :: last_temperature(:,:,:)

   ! Raw per-step increments, retained for a future diagnostics/output reader.
   real(real64), allocatable :: condensation_mass(:,:,:)
   real(real64), allocatable :: evaporation_mass(:,:,:)
   real(real64), allocatable :: activation_weight(:,:,:)
   real(real64), allocatable :: deactivation_weight(:,:,:)
   ! Raw represented fragment numbers, before volume/timestep normalization.
   real(real64), allocatable :: breakup_number(:,:,:)
   real(real64), allocatable :: breakup_number_profile(:)
   ! Raw processed water masses, matching SAM's coalescence diagnostics.
   real(real64), allocatable :: coalescence_mass(:,:,:)
   real(real64), allocatable :: coal_prof(:), aut_prof(:), acc_prof(:)
   real(real64), allocatable :: icebreak_number(:,:,:), icebrk_prof(:)
   real(real64), allocatable :: aggregation_mass(:,:,:), agg_prof(:)
   real(real64), allocatable :: shattering_number(:,:,:), ds_prof(:)
   real(real64), allocatable :: d2_number(:,:,:), d2_prof(:)
   real(real64), allocatable :: riming_mass(:,:,:), rime_splinter_number(:,:,:)
   real(real64), allocatable :: rim_prof(:), frz_prof(:), rs_prof(:)

contains

   !> Copy host tracers containing the transported previous state.
   !! Temperature is in K, pressure in Pa, and vapor in the same units as qv.
   !! Supply the advected history again before each advance.
   subroutine lcm_set_thermodynamic_history(temperature, pressure, qv)
      real(real64), intent(in) :: temperature(:,:,:), pressure(:,:,:), qv(:,:,:)
      integer :: local_shape(3)

      if (.not. grid_state%is_set) error stop 'LCM grid must be set before setting history'
      local_shape = [grid_state%grid%nx_local, grid_state%grid%ny_local, grid_state%grid%nz]
      if (any(shape(temperature) /= local_shape) .or. any(shape(pressure) /= local_shape) .or. &
          any(shape(qv) /= local_shape)) then
         error stop 'LCM thermodynamic history field shape does not match the grid'
      endif
      if (.not. allocated(transported_temperature)) allocate(transported_temperature, mold=temperature)
      transported_temperature = temperature
      if (.not. allocated(transported_pressure)) allocate(transported_pressure, mold=pressure)
      transported_pressure = pressure
      if (.not. allocated(transported_qv)) allocate(transported_qv, mold=qv)
      transported_qv = qv
   end subroutine lcm_set_thermodynamic_history

   !> Allocate process history and diagnostic accumulators during LCM init.
   subroutine lcm_initialize_microphysics_state()
      integer :: nx, ny, nz

      if (allocated(condensation_mass)) then
         error stop 'LCM microphysics state has already been initialized'
      endif

      nx = grid_state%grid%nx_local
      ny = grid_state%grid%ny_local
      nz = grid_state%grid%nz
      if (.not. config_state%switch_lem_micro .and. .not. allocated(transported_temperature)) then
         error stop 'LCM non-LEM microphysics requires transported thermodynamic history'
      endif
      allocate(condensation_mass(nx,ny,nz), evaporation_mass(nx,ny,nz), &
               activation_weight(nx,ny,nz), deactivation_weight(nx,ny,nz))
      allocate(breakup_number(nx,ny,nz), breakup_number_profile(nz))
      breakup_number = 0.0_real64
      breakup_number_profile = 0.0_real64
      allocate(coalescence_mass(nx,ny,nz), coal_prof(nz), aut_prof(nz), acc_prof(nz))
      coalescence_mass = 0.0_real64
      coal_prof = 0.0_real64
      aut_prof = 0.0_real64
      acc_prof = 0.0_real64
      allocate(icebreak_number(nx,ny,nz), icebrk_prof(nz))
      icebreak_number = 0.0_real64
      icebrk_prof = 0.0_real64
      allocate(aggregation_mass(nx,ny,nz), agg_prof(nz))
      aggregation_mass = 0.0_real64
      agg_prof = 0.0_real64
      allocate(shattering_number(nx,ny,nz), ds_prof(nz))
      shattering_number = 0.0_real64
      ds_prof = 0.0_real64
      allocate(d2_number(nx,ny,nz), d2_prof(nz))
      d2_number = 0.0_real64
      d2_prof = 0.0_real64
      allocate(riming_mass(nx,ny,nz), rime_splinter_number(nx,ny,nz), rim_prof(nz), frz_prof(nz), rs_prof(nz))
      riming_mass = 0.0_real64
      rime_splinter_number = 0.0_real64
      rim_prof = 0.0_real64
      frz_prof = 0.0_real64
      rs_prof = 0.0_real64
      allocate(tabs_LCM(nx,ny,nz), qv_LCM(nx,ny,nz), last_temperature(nx,ny,nz), &
               absolute_supersaturation(nx,ny,nz), relative_supersaturation(nx,ny,nz))
   end subroutine lcm_initialize_microphysics_state

   !> Return the host-supplied transported previous state for non-LEM growth.
   subroutine lcm_get_cell_mean_history(i, j, k, temperature, pressure, qv)
      integer, intent(in) :: i, j, k
      real(real64), intent(out) :: temperature, pressure, qv

      if (.not. allocated(transported_temperature)) then
         error stop 'LCM non-LEM microphysics requires transported thermodynamic history'
      endif
      temperature = transported_temperature(i,j,k)
      pressure = transported_pressure(i,j,k)
      qv = transported_qv(i,j,k)
   end subroutine lcm_get_cell_mean_history

   subroutine lcm_reset_condensation_diagnostics()
      if (.not. allocated(condensation_mass)) then
         error stop 'LCM microphysics diagnostics have not been allocated'
      endif
      condensation_mass = 0.0_real64
      evaporation_mass = 0.0_real64
      activation_weight = 0.0_real64
      deactivation_weight = 0.0_real64
   end subroutine lcm_reset_condensation_diagnostics

   subroutine lcm_add_condensation_diagnostics(i, j, k, condensation, &
                                                evaporation, activation, deactivation)
      integer, intent(in) :: i, j, k
      real(real64), intent(in) :: condensation, evaporation
      real(real64), intent(in) :: activation, deactivation

      if (.not. allocated(condensation_mass)) then
         error stop 'LCM microphysics diagnostics have not been allocated'
      endif
      if (i < 1 .or. i > size(condensation_mass,1) .or. &
          j < 1 .or. j > size(condensation_mass,2) .or. &
          k < 1 .or. k > size(condensation_mass,3)) then
         error stop 'LCM microphysics diagnostic index is outside the local grid'
      endif
      condensation_mass(i,j,k) = condensation_mass(i,j,k) + condensation
      evaporation_mass(i,j,k) = evaporation_mass(i,j,k) + evaporation
      activation_weight(i,j,k) = activation_weight(i,j,k) + activation
      deactivation_weight(i,j,k) = deactivation_weight(i,j,k) + deactivation
   end subroutine lcm_add_condensation_diagnostics

   real(real64) function qsatw_liquid(temperature, pressure) result(qsatw)
      real(real64), intent(in) :: temperature
      real(real64), intent(in) :: pressure

      real(real64) :: e

      e = esatw_liquid(temperature)
      qsatw = epsv * e / max(pressure - e, 1.0_real64)
   end function qsatw_liquid

   real(real64) function esatw_liquid(temperature) result(esatw)
      real(real64), intent(in) :: temperature

      esatw = 610.94_real64 * &
         exp(17.625_real64 * (temperature - 273.15_real64) / &
             max(temperature - 30.11_real64, 1.0_real64))
   end function esatw_liquid

! SAM saturation helpers below return pressure in hPa, as in SRC/sat.f90.
REAL(real64) function esatw(t)
use iso_fortran_env, only: real64
implicit none
REAL(real64), intent(in) :: t   ! temperature (K)
REAL(real64) a0,a1,a2,a3,a4,a5,a6,a7,a8
data a0,a1,a2,a3,a4,a5,a6,a7,a8 /&
!       6.105851, 0.4440316, 0.1430341e-1, &
!        0.2641412e-3, 0.2995057e-5, 0.2031998e-7, &
!        0.6936113e-10, 0.2564861e-13,-0.3704404e-15/
        6.11239921_real64, 0.443987641_real64, 0.142986287e-1_real64, &
       0.264847430e-3_real64, 0.302950461e-5_real64, 0.206739458e-7_real64, &
       0.640689451e-10_real64, -0.952447341e-13_real64,-0.976195544e-15_real64/
REAL(real64) dt
dt = max(-80._real64,t-273.16_real64)
esatw = a0 + dt*(a1+dt*(a2+dt*(a3+dt*(a4+dt*(a5+dt*(a6+dt*(a7+a8*dt)))))))
end function esatw

REAL(real64) function esati(t)
use iso_fortran_env, only: real64
implicit none
REAL(real64), intent(in) :: t   ! temperature (K)
REAL(real64) a0,a1,a2,a3,a4,a5,a6,a7,a8
data a0,a1,a2,a3,a4,a5,a6,a7,a8 /&
        6.11147274_real64, 0.503160820_real64, 0.188439774e-1_real64, &
        0.420895665e-3_real64, 0.615021634e-5_real64,0.602588177e-7_real64, &
        0.385852041e-9_real64, 0.146898966e-11_real64, 0.252751365e-14_real64/
REAL(real64) dt
if(t.gt.273.15_real64) then
  esati = esatw(t)
else if(t.gt.185._real64) then
  dt = t-273.16_real64
  esati = a0 + dt*(a1+dt*(a2+dt*(a3+dt*(a4+dt*(a5+dt*(a6+dt*(a7+a8*dt)))))))
else   ! use some additional interpolation below 184K
  dt = max(-100._real64,t-273.16_real64)
  esati = 0.00763685_real64 + dt*(0.000151069_real64+dt*7.48215e-07_real64)
end if
end function esati

end module lcm_microphysics_state
