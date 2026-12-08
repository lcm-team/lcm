!> Shared thermodynamic functions used by standalone LCM processes.
!! Port of SAM SRC/sat.f90 at d19664a04378bd35552f529326369fc45b297495.
!! Based on Flatau et al. (JAM, 1992:1507), as documented in the SAM source.
!! Temperature is K; input/output vapor pressures are Pa, converted from SAM hPa.
!! Mixing ratios are kg vapor/kg dry air; their temperature derivatives are K^-1.
!! Preserve SAM's fitted derivatives, low-temperature branches and mixing-ratio limiter.
module lcm_saturation
   use iso_fortran_env, only: real64
   implicit none
   private
   public :: esatw, qsatw, dtesatw, dtqsatw
   public :: esati, qsati, dtesati, dtqsati
contains

real(real64) function esatw(t)
implicit none
real(real64), intent(in) :: t   ! temperature (K)
real(real64) a0,a1,a2,a3,a4,a5,a6,a7,a8
data a0,a1,a2,a3,a4,a5,a6,a7,a8 /&
!       6.105851, 0.4440316, 0.1430341e-1, &
!        0.2641412e-3, 0.2995057e-5, 0.2031998e-7, &
!        0.6936113e-10, 0.2564861e-13,-0.3704404e-15/
        6.11239921_real64, 0.443987641_real64, 0.142986287e-1_real64, &
       0.264847430e-3_real64, 0.302950461e-5_real64, 0.206739458e-7_real64, &
       0.640689451e-10_real64, -0.952447341e-13_real64,-0.976195544e-15_real64/
real(real64) dt
dt = max(-80._real64,t-273.16_real64)
esatw = a0 + dt*(a1+dt*(a2+dt*(a3+dt*(a4+dt*(a5+dt*(a6+dt*(a7+a8*dt)))))))
! Convert SAM hPa to standalone Pa.
esatw = 100.0_real64 * esatw
end function esatw

real(real64) function qsatw(t,p)
implicit none
real(real64), intent(in) :: t   ! temperature (K)
real(real64), intent(in) :: p   ! pressure    (Pa)
real(real64) esat
esat = esatw(t)
qsatw = 0.622_real64 * esat/max(esat,p-esat)
end function qsatw

real(real64) function dtesatw(t)
implicit none
real(real64), intent(in) :: t   ! temperature (K)
real(real64) a0,a1,a2,a3,a4,a5,a6,a7,a8
data a0,a1,a2,a3,a4,a5,a6,a7,a8 /&
          0.443956472_real64, 0.285976452e-1_real64, 0.794747212e-3_real64, &
          0.121167162e-4_real64, 0.103167413e-6_real64, 0.385208005e-9_real64, &
         -0.604119582e-12_real64, -0.792933209e-14_real64, -0.599634321e-17_real64/
real(real64) dt
dt = max(-80._real64,t-273.16_real64)
dtesatw = a0 + dt* (a1+dt*(a2+dt*(a3+dt*(a4+dt*(a5+dt*(a6+dt*(a7+a8*dt)))))))
! Convert SAM hPa to standalone Pa.
dtesatw = 100.0_real64 * dtesatw
end function dtesatw

real(real64) function dtqsatw(t,p)
implicit none
real(real64), intent(in) :: t   ! temperature (K)
real(real64), intent(in) :: p   ! pressure    (Pa)
dtqsatw=0.622_real64*dtesatw(t)/p
end function dtqsatw

real(real64) function esati(t)
implicit none
real(real64), intent(in) :: t   ! temperature (K)
real(real64) a0,a1,a2,a3,a4,a5,a6,a7,a8
data a0,a1,a2,a3,a4,a5,a6,a7,a8 /&
        6.11147274_real64, 0.503160820_real64, 0.188439774e-1_real64, &
        0.420895665e-3_real64, 0.615021634e-5_real64,0.602588177e-7_real64, &
        0.385852041e-9_real64, 0.146898966e-11_real64, 0.252751365e-14_real64/
real(real64) dt
if(t.gt.273.15_real64) then
  esati = esatw(t)
else if(t.gt.185._real64) then
  dt = t-273.16_real64
  esati = 100.0_real64 * ( a0 + dt*(a1+dt*(a2+dt*(a3+dt*(a4+dt*(a5+dt*(a6+dt*(a7+a8*dt))))))) )
else   ! use some additional interpolation below 184K
  dt = max(-100._real64,t-273.16_real64)
  esati = 100.0_real64 * ( 0.00763685_real64 + dt*(0.000151069_real64+dt*7.48215e-07_real64) )
end if
end function esati

real(real64) function qsati(t,p)
implicit none
real(real64), intent(in) :: t   ! temperature (K)
real(real64), intent(in) :: p   ! pressure    (Pa)
real(real64) esat
esat=esati(t)
qsati=0.622_real64 * esat/max(esat,p-esat)
end function qsati

real(real64) function dtesati(t)
implicit none
real(real64), intent(in) :: t   ! temperature (K)
real(real64) a0,a1,a2,a3,a4,a5,a6,a7,a8
data a0,a1,a2,a3,a4,a5,a6,a7,a8 / &
        0.503223089_real64, 0.377174432e-1_real64,0.126710138e-2_real64, &
        0.249065913e-4_real64, 0.312668753e-6_real64, 0.255653718e-8_real64, &
        0.132073448e-10_real64, 0.390204672e-13_real64, 0.497275778e-16_real64/
real(real64) dt
if(t.gt.273.15_real64) then
  dtesati = dtesatw(t)
else if(t.gt.185._real64) then
  dt = t-273.16_real64
  dtesati = 100.0_real64 * ( a0 + dt*(a1+dt*(a2+dt*(a3+dt*(a4+dt*(a5+dt*(a6+dt*(a7+a8*dt))))))) )
else  ! use additional interpolation below 185K
  dt = max(-100._real64,t-273.16_real64)
  dtesati = 100.0_real64 * ( 0.0013186_real64 + dt*(2.60269e-05_real64+dt*1.28676e-07_real64) )
end if
end function dtesati

real(real64) function dtqsati(t,p)
implicit none
real(real64), intent(in) :: t   ! temperature (K)
real(real64), intent(in) :: p   ! pressure    (Pa)
dtqsati=0.622_real64*dtesati(t)/p
end function dtqsati

end module lcm_saturation
