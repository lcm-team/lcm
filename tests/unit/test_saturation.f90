! Reference values generated from pinned SAM SRC/sat.f90, promoted to real64.
! Commit d19664a04378bd35552f529326369fc45b297495; pressure adapted hPa -> Pa.
program test_saturation
   use iso_fortran_env, only: real64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use lcm_saturation, only: esatw, esati, qsatw, qsati, &
      dtesatw, dtesati, dtqsatw, dtqsati
   implicit none
   character(len=512) :: filename, header
   real(real64) :: t,p,ew,ei,dw,di,qw,qi,dqw,dqi
   integer :: unit, status, count

   call get_command_argument(1,filename)
   open(newunit=unit,file=trim(filename),status='old',action='read')
   read(unit,'(a)') header
   count=0
   do
      read(unit,*,iostat=status) t,p,ew,ei,dw,di,qw,qi,dqw,dqi
      if(status<0) exit
      if(status/=0) error stop 'Invalid SAM reference data'
      call near(esatw(t),ew,'liquid pressure Pa')
      call near(esati(t),ei,'ice pressure Pa')
      call near(dtesatw(t),dw,'liquid fitted pressure derivative')
      call near(dtesati(t),di,'ice fitted pressure derivative')
      call near(qsatw(t,p),qw,'liquid saturation mixing ratio')
      call near(qsati(t,p),qi,'ice saturation mixing ratio')
      call near(dtqsatw(t,p),dqw,'liquid fitted mixing-ratio derivative')
      call near(dtqsati(t,p),dqi,'ice fitted mixing-ratio derivative')
      if(t>273.15_real64) then
         call near(esati(t),esatw(t),'shared warm liquid formula')
         call near(dtesati(t),dtesatw(t),'shared warm liquid derivative')
      endif
      count=count+1
   enddo
   close(unit)
   if(count/=39) error stop 'Incomplete SAM reference coverage'
   print *, 'PASS: eight saturation functions match 39 pinned SAM reference cases'
contains
   subroutine near(a,b,label)
      real(real64),intent(in) :: a,b
      character(len=*),intent(in) :: label
      if(.not.ieee_is_finite(a).or.abs(a-b)>1e-12_real64*max(abs(b),1e-30_real64)) then
         print *,label,t,p,a,b
         error stop 'SAM saturation mismatch'
      endif
   end subroutine
end program
