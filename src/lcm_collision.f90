MODULE lcm_collision
    USE lcm_fields, ONLY: fields
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: micro_collision

CONTAINS

 SUBROUTINE micro_collision(i,j,k,time_step)
!
!-- Calculates collision and coalescence of droplets
    USE iso_fortran_env, ONLY: real64
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_config_state, ONLY: config_state
    USE lcm_parameters, ONLY: pi, rho_liq
    USE lcm_types, ONLY: t_startf => lcm_timer_tic, &
                        t_stopf => lcm_timer_toc

    IMPLICIT NONE

    INTEGER, INTENT(IN) ::  i, j, k
    REAL(real64), INTENT(IN) :: time_step
    INTEGER             ::  n, m

    REAL(real64)                ::  p_crit
    LOGICAL             ::  check_collection, check_shattering, check_d2
    LOGICAL             ::  odd_n_particles
    INTEGER             ::  half_n_particles
    INTEGER             ::  tmp_n_ptcl, n_particles, mm
    INTEGER             ::  coalescence_count, breakup_count, agg_count, icebreak_count, &
                            nfrag_tot, nfrag_b, nfrag_s, nfrag_liq
    REAL(real64)                ::  smallest_radius

    INTEGER, DIMENSION(:), ALLOCATABLE :: ptcl_pair1, ptcl_pair2

    CALL t_startf ('micro_collision')
    check_collection = .FALSE.
    check_shattering = .FALSE.
    check_d2 = .FALSE.

!
!-- To save computational resources, the largest droplet should be larger than
!-- 5.0 µm to cause any collisions.
    IF ( MAXVAL( cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water /               &
                 cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%weight )              &
         .LT. 5.0E-6_real64**3 * 4.0_real64 / 3.0_real64 * pi * rho_liq )  THEN

       CALL t_stopf ('micro_collision')
       RETURN

    ENDIF

    n_particles = cell_particles(i,j,k)%count
!
!-- Linear Sampling method (LSM, Shima et al. 2009)
    IF ( config_state%switch_linear_sampling_collection )  THEN

       half_n_particles = FLOOR( n_particles / 2.0_real64 )
!
!--    Special treatment when the number of particles in grid box is odd.
!--    Ignore the collision of smallest particle.
       IF ( MOD(n_particles,2) .NE. 0 ) THEN
          odd_n_particles = .TRUE.
          smallest_radius = MINVAL(cell_particles(i,j,k)%particles(1:n_particles)%mass_water/ &
                                   cell_particles(i,j,k)%particles(1:n_particles)%weight)
          tmp_n_ptcl      = n_particles - 1
       ELSE
          odd_n_particles = .FALSE.
          tmp_n_ptcl      = n_particles
          smallest_radius = -999.0_real64
       ENDIF

       ALLOCATE (ptcl_pair1(1:half_n_particles))
       ALLOCATE (ptcl_pair2(1:half_n_particles))
!
!--    Call permuation code to get 2 n_particle/2 particle index combination
       CALL permutation(i,j,k,odd_n_particles,tmp_n_ptcl, &
                        half_n_particles,ptcl_pair1,ptcl_pair2,smallest_radius)

       DO mm = 1, half_n_particles

          m = ptcl_pair2(mm)
          n = ptcl_pair1(mm)
!
!--       Coalescence/breakup among liquid particles
          IF ( cell_particles(i,j,k)%particles(n)%particle_type .GT. 0  .AND.  cell_particles(i,j,k)%particles(m)%particle_type .GT. 0 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
             CALL determine_collision(m,n,i,j,k,n_particles,coalescence_count,breakup_count,time_step)
             IF ( coalescence_count .GT. 0) THEN
                CALL update_coalescence(n,m,i,j,k,coalescence_count)
             ENDIF
             IF (breakup_count .GT. 0 .AND. config_state%switch_breakup) THEN
                CALL update_breakup(n,m,i,j,k)
             ENDIF
! !
!--       Aggregation/Breakup between ice particles
          ELSEIF ( cell_particles(i,j,k)%particles(n)%particle_type .LT. 0  .AND.  cell_particles(i,j,k)%particles(m)%particle_type .LT. 0 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
             CALL determine_icecoll(m,n,i,j,k,n_particles,agg_count,icebreak_count,time_step)
             IF (agg_count .gt. 0) THEN
               CALL update_aggregation(n,m,i,j,k)
             ENDIF

             IF (icebreak_count .gt. 0 .and. config_state%switch_icebreak) THEN
               IF (TRIM(config_state%icebreak_param) .EQ. "Phillips") THEN
                  CALL update_icebreak_phillips(n,m,i,j,k)

               ELSEIF (TRIM(config_state%icebreak_param) .EQ. "Sullivan") THEN
                  CALL update_icebreak_sullivan(n,m,i,j,k)
               ELSE
                  print*, "Ice Breakup Parameterization must be either 'Phillips' or 'Sullivan!'"
                  ERROR STOP
               ENDIF
             ENDIF
!
!--       Riming among a frozen and a liquid particle
          ELSE

             CALL determine_riming(m,n,i,j,k,n_particles,check_collection,check_shattering,check_d2,p_crit,nfrag_tot,nfrag_b,nfrag_s,nfrag_liq,time_step)

             IF ( check_collection ) THEN
                CALL update_riming(n,m,i,j,k,p_crit)
             ELSEIF ( check_shattering ) THEN
                CALL update_shattering(m,n,i,j,k,nfrag_tot,nfrag_b,nfrag_s)
             ELSEIF ( check_d2 ) THEN
                CALL update_d2(m,n,i,j,k,nfrag_tot,nfrag_liq)
             ENDIF

          ENDIF

       ENDDO

       DEALLOCATE(ptcl_pair1)
       DEALLOCATE(ptcl_pair2)

    ELSE
!
!--    Calculate the collectional growth following the "all-or-nothing" approach
       DO n = 1, n_particles

          DO m = n+1, n_particles
!
!--          Coalescence/breakup among liquid particles
             IF ( cell_particles(i,j,k)%particles(n)%particle_type .GT. 0  .AND.  cell_particles(i,j,k)%particles(m)%particle_type .GT. 0 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN

                CALL determine_collision(m,n,i,j,k,n_particles,coalescence_count,breakup_count,time_step)

                IF ( coalescence_count .gt. 0 ) THEN
                   CALL update_coalescence(n,m,i,j,k,coalescence_count)
                ENDIF

                IF (breakup_count .gt. 0 .AND. config_state%switch_breakup) THEN
                   CALL update_breakup(n,m,i,j,k)
                ENDIF
!
!--          Aggregation/Breakup among ice particles
             ELSEIF ( cell_particles(i,j,k)%particles(n)%particle_type .LT. 0  .AND.  cell_particles(i,j,k)%particles(m)%particle_type .LT. 0 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
             CALL determine_icecoll(m,n,i,j,k,n_particles,agg_count,icebreak_count,time_step)
             IF (agg_count .gt. 0) THEN
               CALL update_aggregation(n,m,i,j,k)
             ENDIF

             IF (icebreak_count .gt. 0 .and. config_state%switch_icebreak) THEN
               IF (TRIM(config_state%icebreak_param) .EQ. "Phillips") THEN
                  CALL update_icebreak_phillips(n,m,i,j,k)
               ELSEIF (TRIM(config_state%icebreak_param) .EQ. "Sullivan") THEN
                  CALL update_icebreak_sullivan(n,m,i,j,k)
               ELSE
                  print*, "Ice Breakup Parameterization must be either 'Phillips' or 'Sullivan!'"
                  ERROR STOP
               ENDIF
             ENDIF
!
!--          Riming among a frozen and a liquid particle
             ELSE

                CALL determine_riming(m,n,i,j,k,n_particles,check_collection,check_shattering,check_d2,p_crit,nfrag_tot,nfrag_b,nfrag_s,nfrag_liq,time_step)

               IF ( check_collection ) THEN
                  CALL update_riming(n,m,i,j,k,p_crit)
               ELSEIF ( check_shattering ) THEN
                  CALL update_shattering(m,n,i,j,k,nfrag_tot,nfrag_b,nfrag_s)
               ELSEIF ( check_d2 ) THEN
                CALL update_d2(m,n,i,j,k,nfrag_tot,nfrag_liq)
               ENDIF

             ENDIF

          ENDDO

       ENDDO

    ENDIF


    CALL t_stopf ('micro_collision')

 END SUBROUTINE micro_collision


 REAL(real64) FUNCTION E_H80(r1,r2)
!
!-- Function that interpolates collision efficiencies from Hall (1980, JAS)
    USE iso_fortran_env, ONLY: real64
    IMPLICIT NONE

    INTEGER          ::  iq, ir, kr
    REAL(real64)             ::  pp, qq, rq
    REAL(real64), INTENT(IN) ::  r1, r2

    REAL(real64), DIMENSION(1:21),      SAVE ::  rat
    REAL(real64), DIMENSION(1:15),      SAVE ::  r0
    REAL(real64), DIMENSION(1:15,1:21), SAVE ::  ecoll

    r0  = (/   6.0_real64,   8.0_real64,  10.0_real64, 15.0_real64,  20.0_real64,  25.0_real64,  &
              30.0_real64,  40.0_real64,  50.0_real64, 60.0_real64,  70.0_real64, 100.0_real64,  &
             150.0_real64, 200.0_real64, 300.0_real64 /)

    rat = (/ 0.00_real64, 0.05_real64, 0.10_real64, 0.15_real64, 0.20_real64, 0.25_real64,       &
             0.30_real64, 0.35_real64, 0.40_real64, 0.45_real64, 0.50_real64, 0.55_real64,       &
             0.60_real64, 0.65_real64, 0.70_real64, 0.75_real64, 0.80_real64, 0.85_real64,       &
             0.90_real64, 0.95_real64, 1.00_real64 /)

    ecoll(:,1)  = (/ 0.001_real64, 0.001_real64, 0.001_real64, 0.001_real64, 0.001_real64, &
                     0.001_real64, 0.001_real64, 0.001_real64, 0.001_real64, 0.001_real64, &
                     0.001_real64, 0.001_real64, 0.001_real64, 0.001_real64, 0.001_real64 /)
    ecoll(:,2)  = (/ 0.003_real64, 0.003_real64, 0.003_real64, 0.004_real64, 0.005_real64, &
                     0.005_real64, 0.005_real64, 0.010_real64, 0.100_real64, 0.050_real64, &
                     0.200_real64, 0.500_real64, 0.770_real64, 0.870_real64, 0.970_real64 /)
    ecoll(:,3)  = (/ 0.007_real64, 0.007_real64, 0.007_real64, 0.008_real64, 0.009_real64, &
                     0.010_real64, 0.010_real64, 0.070_real64, 0.400_real64, 0.430_real64, &
                     0.580_real64, 0.790_real64, 0.930_real64, 0.960_real64, 1.000_real64 /)
    ecoll(:,4)  = (/ 0.009_real64, 0.009_real64, 0.009_real64, 0.012_real64, 0.015_real64, &
                     0.010_real64, 0.020_real64, 0.280_real64, 0.600_real64, 0.640_real64, &
                     0.750_real64, 0.910_real64, 0.970_real64, 0.980_real64, 1.000_real64 /)
    ecoll(:,5)  = (/ 0.014_real64, 0.014_real64, 0.014_real64, 0.015_real64, 0.016_real64, &
                     0.030_real64, 0.060_real64, 0.500_real64, 0.700_real64, 0.770_real64, &
                     0.840_real64, 0.950_real64, 0.970_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,6)  = (/ 0.017_real64, 0.017_real64, 0.017_real64, 0.020_real64, 0.022_real64, &
                     0.060_real64, 0.100_real64, 0.620_real64, 0.780_real64, 0.840_real64, &
                     0.880_real64, 0.950_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,7)  = (/ 0.030_real64, 0.030_real64, 0.024_real64, 0.022_real64, 0.032_real64, &
                     0.062_real64, 0.200_real64, 0.680_real64, 0.830_real64, 0.870_real64, &
                     0.900_real64, 0.950_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,8)  = (/ 0.025_real64, 0.025_real64, 0.025_real64, 0.036_real64, 0.043_real64, &
                     0.130_real64, 0.270_real64, 0.740_real64, 0.860_real64, 0.890_real64, &
                     0.920_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,9)  = (/ 0.027_real64, 0.027_real64, 0.027_real64, 0.040_real64, 0.052_real64, &
                     0.200_real64, 0.400_real64, 0.780_real64, 0.880_real64, 0.900_real64, &
                     0.940_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,10) = (/ 0.030_real64, 0.030_real64, 0.030_real64, 0.047_real64, 0.064_real64, &
                     0.250_real64, 0.500_real64, 0.800_real64, 0.900_real64, 0.910_real64, &
                     0.950_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,11) = (/ 0.040_real64, 0.040_real64, 0.033_real64, 0.037_real64, 0.068_real64, &
                     0.240_real64, 0.550_real64, 0.800_real64, 0.900_real64, 0.910_real64, &
                     0.950_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,12) = (/ 0.035_real64, 0.035_real64, 0.035_real64, 0.055_real64, 0.079_real64, &
                     0.290_real64, 0.580_real64, 0.800_real64, 0.900_real64, 0.910_real64, &
                     0.950_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,13) = (/ 0.037_real64, 0.037_real64, 0.037_real64, 0.062_real64, 0.082_real64, &
                     0.290_real64, 0.590_real64, 0.780_real64, 0.900_real64, 0.910_real64, &
                     0.950_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,14) = (/ 0.037_real64, 0.037_real64, 0.037_real64, 0.060_real64, 0.080_real64, &
                     0.290_real64, 0.580_real64, 0.770_real64, 0.890_real64, 0.910_real64, &
                     0.950_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,15) = (/ 0.037_real64, 0.037_real64, 0.037_real64, 0.041_real64, 0.075_real64, &
                     0.250_real64, 0.540_real64, 0.760_real64, 0.880_real64, 0.920_real64, &
                     0.950_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,16) = (/ 0.037_real64, 0.037_real64, 0.037_real64, 0.052_real64, 0.067_real64, &
                     0.250_real64, 0.510_real64, 0.770_real64, 0.880_real64, 0.930_real64, &
                     0.970_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,17) = (/ 0.037_real64, 0.037_real64, 0.037_real64, 0.047_real64, 0.057_real64, &
                     0.250_real64, 0.490_real64, 0.770_real64, 0.890_real64, 0.950_real64, &
                     1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64, 1.000_real64 /)
    ecoll(:,18) = (/ 0.036_real64, 0.036_real64, 0.036_real64, 0.042_real64, 0.048_real64, &
                     0.230_real64, 0.470_real64, 0.780_real64, 0.920_real64, 1.000_real64, &
                     1.020_real64, 1.020_real64, 1.020_real64, 1.020_real64, 1.020_real64 /)
    ecoll(:,19) = (/ 0.040_real64, 0.040_real64, 0.035_real64, 0.033_real64, 0.040_real64, &
                     0.112_real64, 0.450_real64, 0.790_real64, 1.010_real64, 1.030_real64, &
                     1.040_real64, 1.040_real64, 1.040_real64, 1.040_real64, 1.040_real64 /)
    ecoll(:,20) = (/ 0.033_real64, 0.033_real64, 0.033_real64, 0.033_real64, 0.033_real64, &
                     0.119_real64, 0.470_real64, 0.950_real64, 1.300_real64, 1.700_real64, &
                     2.300_real64, 2.300_real64, 2.300_real64, 2.300_real64, 2.300_real64 /)
    ecoll(:,21) = (/ 0.027_real64, 0.027_real64, 0.027_real64, 0.027_real64, 0.027_real64, &
                     0.125_real64, 0.520_real64, 1.400_real64, 2.300_real64, 3.000_real64, &
                     4.000_real64, 4.000_real64, 4.000_real64, 4.000_real64, 4.000_real64 /)

!
!-- Calculate the radius class index of particles with respect to array r0.
!-- Radius has to be in microns
    DO  kr = 1, 15
       IF ( MAX( r1, r2 ) * 1.0E6_real64 < r0(kr) )  THEN
          ir = kr
          EXIT
       ENDIF
    ENDDO
    IF ( MAX( r1, r2 ) * 1.0E6_real64 >= r0(15) )  ir = 16
!
!-- Two-dimensional linear interpolation of the collision efficiency.
!-- Radius has to be in microns
    rq = MIN( r1 / r2, r2 / r1 )
    iq = INT( rq * 20 ) + 1
    iq = MAX( iq , 2)

    IF ( ir < 16 )  THEN
       IF ( ir >= 2 )  THEN
          pp = ( ( MAX( r1, r2 ) * 1.0E6_real64 ) - r0(ir-1) ) / &
               ( r0(ir) - r0(ir-1) )
          qq = ( rq - rat(iq-1) ) / ( rat(iq) - rat(iq-1) )

          E_H80 = ( 1.0_real64 - pp ) * ( 1.0_real64 - qq )                &
                  * ecoll(ir-1,iq-1)                         &
                  + pp * ( 1.0_real64 - qq ) * ecoll(ir,iq-1)       &
                  + qq * ( 1.0_real64 - pp ) * ecoll(ir-1,iq)       &
                  + pp * qq * ecoll(ir,iq)
       ELSE
          qq = ( rq - rat(iq-1) ) / ( rat(iq) - rat(iq-1) )

          E_H80 = ( 1.0_real64 - qq ) * ecoll(1,iq-1) + qq * ecoll(1,iq)
       ENDIF
    ELSE
       qq = ( rq - rat(iq-1) ) / ( rat(iq) - rat(iq-1) )

       E_H80 = MIN( ( 1.0_real64 - qq ) * ecoll(15,iq-1) + qq * ecoll(15,iq), 1.0_real64 )
    ENDIF

    IF ( E_H80 < 1.0E-20_real64 )  E_H80 = 0.0_real64

 END FUNCTION E_H80

 REAL(real64) FUNCTION gck(r1,r2,ws1,ws2,epsilon,tke)
    USE iso_fortran_env, ONLY: real64

    USE lcm_parameters, ONLY : pi, muelq => molecular_viscosity_air, ggr => gravity

    IMPLICIT NONE

    REAL(real64) ::  ao, ao_gr, bbb, be, b1, b2, ccc, c1, c1_gr, c2, d1, d2, eta, e1,  &
             e2, fao_gr, fr, grfin, lambda, lambda_re, lf, rc, rrp, sst, tauk, &
             tl, t2, tt, t1, urms, vk, vrms1xy, vrms2xy, v1, v1v2xy, v1xysq,   &
             v2, v2xysq, wrfin, wrgrav2, wrtur2xy, xx, yy, z, st1, tau1, st2,  &
             tau2, vis_kin

    REAL(real64), INTENT(IN) ::  r1, r2, ws1, ws2, epsilon, tke

    REAL(real64), PARAMETER  :: rho_dummy = 1.2_real64

!    urms      = 2.02 * ( epsilon / 0.04 )**( 1.0 / 3.0 ) !from Riechelmann et al. (2012), assumes a lengthscale L = 374 m, tke ~ ( L * epsilon )**(2/3)
    urms      = SQRT( 2.0_real64 / 3.0_real64 * tke ) ! relates root mean square velocity to sgs TKE.

    vis_kin   = muelq / rho_dummy  ! get kinematic viscosity

    lambda    = urms * SQRT( 15.0_real64 * vis_kin / epsilon )     ! Taylor microscale
    lambda_re = urms**2 * SQRT( 15.0_real64 / epsilon / vis_kin )  ! Taylor microscale Reynolds number
    tl        = urms**2 / epsilon
    lf        = 0.5_real64 * urms**3 / epsilon
    tauk      = SQRT( vis_kin / epsilon )
    eta       = ( vis_kin**3 / epsilon )**0.25_real64
    vk        = eta / tauk

    ao = ( 11.0_real64 + 7.0_real64 * lambda_re ) / ( 205.0_real64 + lambda_re )
    tt = SQRT( 2.0_real64 * lambda_re / ( SQRT( 15.0_real64 ) * ao ) ) * tauk

    tau1 = ws1 / ggr   ! inertial time scale
    st1  = tau1 / tauk  ! Stokes number
    tau2 = ws2 / ggr   ! inertial time scale
    st2  = tau2 / tauk  ! Stokes number

!
!-- Calculate average radial relative velocity at contact (wrfin)
    z   = tt / tl
    be  = SQRT( 2.0_real64 ) * lambda / lf
    bbb = SQRT( 1.0_real64 - 2.0_real64 * be**2 )
    d1  = ( 1.0_real64 + bbb ) / ( 2.0_real64 * bbb )
    e1  = lf * ( 1.0_real64 + bbb ) * 0.5_real64
    d2  = ( 1.0_real64 - bbb ) * 0.5_real64 / bbb
    e2  = lf * ( 1.0_real64 - bbb ) * 0.5_real64
    ccc = SQRT( 1.0_real64 - 2.0_real64 * z**2 )
    b1  = ( 1.0_real64 + ccc ) * 0.5_real64 / ccc
    c1  = tl * ( 1.0_real64 + ccc ) * 0.5_real64
    b2  = ( 1.0_real64 - ccc ) * 0.5_real64 / ccc
    c2  = tl * ( 1.0_real64 - ccc ) * 0.5_real64

    v1  = ws1
    t1  = tau1
    v2  = ws2
    t2  = tau2
    rrp = r1 + r2

    v1xysq  = b1 * d1 * phi_w(c1,e1,v1,t1) - b1 * d2 * phi_w(c1,e2,v1,t1) &
              - b2 * d1 * phi_w(c2,e1,v1,t1) + b2 * d2 * phi_w(c2,e2,v1,t1)
    v1xysq  = v1xysq * urms**2 / t1
              vrms1xy = SQRT( v1xysq )

    v2xysq  = b1 * d1 * phi_w(c1,e1,v2,t2) - b1 * d2 * phi_w(c1,e2,v2,t2) &
              - b2 * d1 * phi_w(c2,e1,v2,t2) + b2 * d2 * phi_w(c2,e2,v2,t2)
    v2xysq  = v2xysq * urms**2 / t2
    vrms2xy = SQRT( v2xysq )

    IF ( ws1 >= ws2 )  THEN
       v1 = ws1
       t1 = tau1
       v2 = ws2
       t2 = tau2
    ELSE
       v1 = ws2
       t1 = tau2
       v2 = ws1
       t2 = tau1
    ENDIF

    v1v2xy   =  b1 * d1 * zhi(c1,e1,v1,t1,v2,t2) - &
                b1 * d2 * zhi(c1,e2,v1,t1,v2,t2) - &
                b2 * d1 * zhi(c2,e1,v1,t1,v2,t2) + &
                b2 * d2* zhi(c2,e2,v1,t1,v2,t2)
    fr       = d1 * EXP( -rrp / e1 ) - d2 * EXP( -rrp / e2 )
    v1v2xy   = v1v2xy * fr * urms**2 / tau1 / tau2
    wrtur2xy = vrms1xy**2 + vrms2xy**2 - 2.0_real64 * v1v2xy
    IF ( wrtur2xy < 0.0_real64 )  wrtur2xy = 0.0_real64
    wrgrav2  = pi / 8.0_real64 * ( ws2 - ws1 )**2
    wrfin    = SQRT( ( 2.0_real64 / pi ) * ( wrtur2xy + wrgrav2) )

!
!-- Calculate radial distribution function (grfin)
    IF ( st1 > st1 )  THEN
       sst = st1
    ELSE
       sst = st2
    ENDIF

    xx = -0.1988_real64 * sst**4 + 1.5275_real64 * sst**3 - 4.2942_real64 *       &
         sst**2 + 5.3406_real64 * sst
    IF ( xx < 0.0_real64 )  xx = 0.0_real64
    yy = 0.1886_real64 * EXP( 20.306_real64 / lambda_re )

    c1_gr  =  xx / ( ggr / vk * tauk )**yy

    ao_gr  = ao + ( pi / 8.0_real64 ) * ( ggr / vk * tauk )**2
    fao_gr = 20.115_real64 * SQRT( ao_gr / lambda_re )
    rc     = SQRT( fao_gr * ABS( st2 - st1 ) ) * eta

    grfin  = ( ( eta**2 + rc**2 ) / ( rrp**2 + rc**2) )**( c1_gr*0.5_real64 )
    IF ( grfin < 1.0_real64 )  grfin = 1.0_real64

!
!-- Calculate general collection kernel (without the consideration of
!-- collection efficiencies)
    gck = 2.0_real64 * pi * rrp**2 * wrfin * grfin

 END FUNCTION gck

 REAL(real64) FUNCTION phi_w( a, b, vsett, tau0 )
    USE iso_fortran_env, ONLY: real64
!
!-- Function used in the Ayala et al. (2008, NJP) analytical model for turbulent
!-- effects on the collision kernel
    IMPLICIT NONE

    REAL(real64), INTENT(IN) ::  a, b, tau0, vsett
    REAL(real64)             ::  aa1

    aa1 = 1.0_real64 / tau0 + 1.0_real64 / a + vsett / b
    phi_w = 1.0_real64 / aa1  - 0.5_real64 * vsett / b / aa1**2

 END FUNCTION phi_w

 REAL(real64) FUNCTION zhi( a, b, vsett1, tau1, vsett2, tau2 )
    USE iso_fortran_env, ONLY: real64
!
!-- Function used in the Ayala et al. (2008, NJP) analytical model for turbulent
!-- effects on the collision kernel
    IMPLICIT NONE

    REAL(real64), INTENT(IN) ::  a, b, tau1, tau2, vsett1, vsett2
    REAL(real64)             ::  aa1, aa2, aa3, aa4, aa5, aa6

    aa1 = vsett2 / b - 1.0_real64 / tau2 - 1.0_real64 / a
    aa2 = vsett1 / b + 1.0_real64 / tau1 + 1.0_real64 / a
    aa3 = ( vsett1 - vsett2 ) / b + 1.0_real64 / tau1 + 1.0_real64 / tau2
    aa4 = ( vsett2 / b )**2 - ( 1.0_real64 / tau2 + 1.0_real64 / a )**2
    aa5 = vsett2 / b + 1.0_real64 / tau2 + 1.0_real64 / a
    aa6 = 1.0_real64 / tau1 - 1.0_real64 / a + ( 1.0_real64 / tau2 + 1.0_real64 / a) * vsett1 / vsett2

    zhi = (1.0_real64 / aa1 - 1.0_real64 / aa2 ) * ( vsett1 - vsett2 ) * 0.5_real64 /    &
          b / aa3**2 + ( 4.0_real64 / aa4 - 1.0_real64 / aa5**2 - 1.0_real64 / aa1**2 )  &
          * vsett2 * 0.5_real64 / b /aa6 + ( 2.0_real64 * ( b / aa2 - b / aa1 ) - &
          vsett1 / aa2**2 + vsett2 / aa1**2 ) * 0.5_real64 / b / aa3

 END FUNCTION zhi

 REAL(real64) FUNCTION E_turb(r1,r2,epsilon)
    USE iso_fortran_env, ONLY: real64
!
!-- Function to get turbulent collision efficiencies (Wang and Grabowski, 2009, QJRMS)
    IMPLICIT NONE

    INTEGER :: iq, ir, kr, kq

    INTEGER :: ira1, ira2

    REAL(real64) ::  pp, qq, rq, y1, y2, y3, r1_micro, r2_micro

    REAL(real64), DIMENSION(1:11) ::  rat           !<
    REAL(real64), DIMENSION(1:7)  ::  r0            !<

    REAL(real64), DIMENSION(1:7,1:11) ::  ecoll_100, ecoll_400 !<

    REAL(real64), INTENT(IN) ::  r1, r2, epsilon

!
!-- Initial assignment of constants
    r0  = (/  10.0_real64, 20.0_real64, 30.0_real64, 40.0_real64, 50.0_real64, 60.0_real64,  &
             100.0_real64 /)

    rat = (/ 0.0_real64, 0.1_real64, 0.2_real64, 0.3_real64, 0.4_real64, 0.5_real64, 0.6_real64, &
             0.7_real64, 0.8_real64, 0.9_real64, 1.0_real64 /)
!
!-- Tabulated turbulent enhancement factor at 100 cm**2/s**3
    ecoll_100(:,1)  = (/  1.74_real64,   1.74_real64,   1.773_real64, 1.49_real64,  &
                          1.207_real64,  1.207_real64,  1.0_real64 /)
    ecoll_100(:,2)  = (/  1.46_real64,   1.46_real64,   1.421_real64, 1.245_real64, &
                          1.069_real64,  1.069_real64,  1.0_real64 /)
    ecoll_100(:,3)  = (/  1.32_real64,   1.32_real64,   1.245_real64, 1.123_real64, &
                          1.000_real64,  1.000_real64,  1.0_real64 /)
    ecoll_100(:,4)  = (/  1.250_real64,  1.250_real64,  1.148_real64, 1.087_real64, &
                          1.025_real64,  1.025_real64,  1.0_real64 /)
    ecoll_100(:,5)  = (/  1.186_real64,  1.186_real64,  1.066_real64, 1.060_real64, &
                          1.056_real64,  1.056_real64,  1.0_real64 /)
    ecoll_100(:,6)  = (/  1.045_real64,  1.045_real64,  1.000_real64, 1.014_real64, &
                          1.028_real64,  1.028_real64,  1.0_real64 /)
    ecoll_100(:,7)  = (/  1.070_real64,  1.070_real64,  1.030_real64, 1.038_real64, &
                          1.046_real64,  1.046_real64,  1.0_real64 /)
    ecoll_100(:,8)  = (/  1.000_real64,  1.000_real64,  1.054_real64, 1.042_real64, &
                          1.029_real64,  1.029_real64,  1.0_real64 /)
    ecoll_100(:,9)  = (/  1.223_real64,  1.223_real64,  1.117_real64, 1.069_real64, &
                          1.021_real64,  1.021_real64,  1.0_real64 /)
    ecoll_100(:,10) = (/  1.570_real64,  1.570_real64,  1.244_real64, 1.166_real64, &
                          1.088_real64,  1.088_real64,  1.0_real64 /)
    ecoll_100(:,11) = (/ 20.3_real64,   20.3_real64,   14.6_real64,   8.61_real64,  &
                          2.60_real64,   2.60_real64,   1.0_real64 /)
!
!-- Tabulated turbulent enhancement factor at 400 cm**2/s**3
    ecoll_400(:,1)  = (/  4.976_real64,  4.976_real64,  3.593_real64,  2.519_real64, &
                          1.445_real64,  1.445_real64,  1.0_real64 /)
    ecoll_400(:,2)  = (/  2.984_real64,  2.984_real64,  2.181_real64,  1.691_real64, &
                          1.201_real64,  1.201_real64,  1.0_real64 /)
    ecoll_400(:,3)  = (/  1.988_real64,  1.988_real64,  1.475_real64,  1.313_real64, &
                          1.150_real64,  1.150_real64,  1.0_real64 /)
    ecoll_400(:,4)  = (/  1.490_real64,  1.490_real64,  1.187_real64,  1.156_real64, &
                          1.126_real64,  1.126_real64,  1.0_real64 /)
    ecoll_400(:,5)  = (/  1.249_real64,  1.249_real64,  1.088_real64,  1.090_real64, &
                          1.092_real64,  1.092_real64,  1.0_real64 /)
    ecoll_400(:,6)  = (/  1.139_real64,  1.139_real64,  1.130_real64,  1.091_real64, &
                          1.051_real64,  1.051_real64,  1.0_real64 /)
    ecoll_400(:,7)  = (/  1.220_real64,  1.220_real64,  1.190_real64,  1.138_real64, &
                          1.086_real64,  1.086_real64,  1.0_real64 /)
    ecoll_400(:,8)  = (/  1.325_real64,  1.325_real64,  1.267_real64,  1.165_real64, &
                          1.063_real64,  1.063_real64,  1.0_real64 /)
    ecoll_400(:,9)  = (/  1.716_real64,  1.716_real64,  1.345_real64,  1.223_real64, &
                          1.100_real64,  1.100_real64,  1.0_real64 /)
    ecoll_400(:,10) = (/  3.788_real64,  3.788_real64,  1.501_real64,  1.311_real64, &
                          1.120_real64,  1.120_real64,  1.0_real64 /)
    ecoll_400(:,11) = (/ 36.52_real64,  36.52_real64,  19.16_real64,  22.80_real64,  &
                          26.0_real64,   26.0_real64,    1.0_real64 /)
!
!-- Calculate the radius class index of particles with respect to array r0
!-- The droplet radius has to be given in microns.
    r1_micro = r1 * 1.0E6_real64
    DO  kr = 1, 7
       IF ( r1_micro < r0(kr) )  THEN
          ira1 = kr
          EXIT
       ENDIF
    ENDDO
    IF ( r1_micro >= r0(7) )  ira1 = 8
    r2_micro = r2 * 1.0E6_real64
    DO  kr = 1, 7
       IF ( r2_micro < r0(kr) )  THEN
          ira2 = kr
          EXIT
       ENDIF
    ENDDO
    IF ( r2_micro >= r0(7) )  ira2 = 8

!
!-- Two-dimensional linear interpolation of the turbulent enhancement factor.
!-- The droplet radius has to be given in microns.
    ir = MAX( ira1, ira2 )
    rq = MIN( r1 / r2, r2 / r1 )

    DO  kq = 2, 11
       IF ( rq <= rat(kq) )  THEN
          iq = kq
          EXIT
       ENDIF
    ENDDO

    y1 = 1.0_real64  ! turbulent enhancement factor at 0 m**2/s**3

    IF ( ir < 8 )  THEN
       IF ( ir >= 2 )  THEN
          pp = ( MAX( r1, r2 ) * 1.0E6_real64 -  &
               r0(ir-1) ) / ( r0(ir) - r0(ir-1) )
          qq = ( rq - rat(iq-1) ) / ( rat(iq) - rat(iq-1) )
          y2 = ( 1.0_real64 - pp ) * ( 1.0_real64 - qq ) * ecoll_100(ir-1,iq-1) + &
               pp * ( 1.0_real64 - qq ) * ecoll_100(ir,iq-1)        + &
               qq * ( 1.0_real64 - pp ) * ecoll_100(ir-1,iq)        + &
               pp * qq           * ecoll_100(ir,iq)
          y3 = ( 1.0_real64-pp ) * ( 1.0_real64 - qq ) * ecoll_400(ir-1,iq-1)      + &
               pp * ( 1.0_real64 - qq ) * ecoll_400(ir,iq-1)        + &
               qq * ( 1.0_real64 - pp ) * ecoll_400(ir-1,iq)        + &
               pp * qq           * ecoll_400(ir,iq)
       ELSE
          qq = ( rq - rat(iq-1) ) / ( rat(iq) - rat(iq-1) )
          y2 = ( 1.0_real64 - qq ) * ecoll_100(1,iq-1) + qq * ecoll_100(1,iq)
          y3 = ( 1.0_real64 - qq ) * ecoll_400(1,iq-1) + qq * ecoll_400(1,iq)
       ENDIF
    ELSE
       qq = ( rq - rat(iq-1) ) / ( rat(iq) - rat(iq-1) )
       y2 = ( 1.0_real64 - qq ) * ecoll_100(7,iq-1) + qq * ecoll_100(7,iq)
       y3 = ( 1.0_real64 - qq ) * ecoll_400(7,iq-1) + qq * ecoll_400(7,iq)
    ENDIF
!
!-- Linear interpolation of turbulent enhancement factor
    IF ( epsilon <= 0.01_real64 )  THEN
       E_turb = ( epsilon - 0.01_real64 ) / ( 0.0_real64  - 0.01_real64 ) * y1 &
                + ( epsilon - 0.0_real64  ) / ( 0.01_real64 - 0.0_real64  ) * y2
    ELSEIF ( epsilon <= 0.06_real64 )  THEN
       E_turb = ( epsilon - 0.04_real64 ) / ( 0.01_real64 - 0.04_real64 ) * y2 &
                + ( epsilon - 0.01_real64 ) / ( 0.04_real64 - 0.01_real64 ) * y3
    ELSE
       E_turb = ( 0.06_real64 - 0.04_real64 ) / ( 0.01_real64 - 0.04_real64 ) * y2 &
                + ( 0.06_real64 - 0.01_real64 ) / ( 0.04_real64 - 0.01_real64 ) * y3
    ENDIF

    IF ( E_turb < 1.0_real64 )  E_turb = 1.0_real64

 END FUNCTION E_turb

 SUBROUTINE permutation( i_cell, j_cell, k_cell, odd_switch, n_ptcl, &
                         half_n_ptcl, ptcl_pair1, ptcl_pair2, smallest_radius )

    USE iso_fortran_env, ONLY: real64
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_parallel_state, ONLY: parallel_state
    USE lcm_random, ONLY: randomu

    IMPLICIT NONE

    REAL(real64) :: mm, smallest_radius
    INTEGER :: half_n_ptcl, temp, k, m, n_ptcl, i
    INTEGER, INTENT(IN) :: i_cell, j_cell, k_cell
    LOGICAL :: odd_switch

    INTEGER, DIMENSION(n_ptcl)      :: tmp_ptcl_arr
    INTEGER, DIMENSION(half_n_ptcl) :: ptcl_pair1, ptcl_pair2
!
!-- Store particle indices to array. If there is an odd number of particles per
!-- grid box, replace the smallest particle index with the last particle index,
    k = 1
    DO i = 1, n_ptcl
       tmp_ptcl_arr(k) = i
       IF ( odd_switch )  THEN
          IF( cell_particles(i_cell,j_cell,k_cell)%particles(i)%mass_water / &
              cell_particles(i_cell,j_cell,k_cell)%particles(i)%weight .EQ. smallest_radius ) THEN
             tmp_ptcl_arr(k) = cell_particles(i_cell,j_cell,k_cell)%count
          ENDIF
       ENDIF
       k = k + 1
    ENDDO
!
!-- Using a random generator, the order of perticles are permutated.
    DO i = 2, n_ptcl
       mm = randomu(parallel_state%parallel%rank+1)
       m  = 1 + FLOOR( (n_ptcl-1) * mm )
       IF ( m .NE. i )  THEN
          temp            = tmp_ptcl_arr(m)
          tmp_ptcl_arr(m) = tmp_ptcl_arr(i)
          tmp_ptcl_arr(i) = temp
       ENDIF
    ENDDO
!
!-- The particles are divided into two arrays of the same length.
    ptcl_pair1 = tmp_ptcl_arr(:half_n_ptcl)
    ptcl_pair2 = tmp_ptcl_arr(half_n_ptcl+1:)

 END SUBROUTINE permutation

 SUBROUTINE determine_collision(m,n,i,j,k,n_particles,coalescence_count,breakup_count,time_step)

    USE iso_fortran_env, ONLY: real64
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_config_state, ONLY: config_state
    USE lcm_particle_properties, ONLY: lcm_particle_radius
    USE lcm_grid_state, ONLY: grid_state
    USE lcm_parallel_state, ONLY: parallel_state
    USE lcm_random, ONLY: randomu
    USE lcm_parameters, ONLY: pi, sigma => surface_tension_water

    IMPLICIT NONE

    REAL(real64)                 ::  xn, xm, xsn, xsm, KK_coll, KK_coal, wsn, wsm, rn, rm, &
                             x_separate, xsn_seeded, xsm_seeded, radius, p_crit, p_crit_lim, &
                             CKE, St, Sc, DelSSig, W1, W2, ET, Ecoal, x_rand, & !Parameters for determining likelihood of coalescence vs breakup
                             rmin, rmax, Ds, Dl, Vs, Vl, ecoal_s, &
                             ecoal_ll, sf_dmin, sf_dmax
    INTEGER              ::  half_n_particles, pcount
    INTEGER, INTENT(IN)  ::  m, n, i, j, k, n_particles
    REAL(real64), INTENT(IN) :: time_step
    INTEGER, INTENT(OUT) :: coalescence_count, breakup_count
   !  REAL,    INTENT(OUT) ::  p_crit !No longer need to output this, since we've split it up into coalescence_count and breakup_count
    !B. Ascher 03.06.2025
!
!-- Collision is only calculated if one weighting factor is larger than 1 to avoid
!-- zero weighting factors
    coalescence_count = 0
    breakup_count = 0
    IF ( MAX( cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight ) .GT. 1_8 ) THEN

!-- Compute mass of superdroplets m and n
      xn = REAL(cell_particles(i,j,k)%particles(n)%mass_water/cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
      xm = REAL(cell_particles(i,j,k)%particles(m)%mass_water/cell_particles(i,j,k)%particles(m)%weight, KIND=real64)
!--    Probability that the necessary collisions take place
       wsn = cell_particles(i,j,k)%particles(n)%w_sedi
       wsm = cell_particles(i,j,k)%particles(m)%w_sedi
!
!--    Radii of droplets n and m
       rn = lcm_particle_radius(cell_particles(i,j,k)%particles(n), REAL(config_state%rho_aero, KIND=real64))
       rm = lcm_particle_radius(cell_particles(i,j,k)%particles(m), REAL(config_state%rho_aero, KIND=real64))
       Ds = 2.0_real64*MIN(rn, rm)
       Dl = 2.0_real64*MAX(rn, rm)
       IF (xn .LE. xm) THEN
         Vs = wsn
         Vl = wsm
       ELSE
         Vs = wsm
         Vl = wsn
       ENDIF
!
!--    Get collision kernel using coalescence efficiencies from Hall (1980)
       KK_coll = pi * ( rn + rm )**2 * E_H80(rn,rm) * ABS( wsn - wsm )
!
!--    Get collection kernel using coalescence efficiencies from Hall (1980) and
!--    turbulence enhancement by Ayala et al. (2008) and Grabowski and Wang (2009)
       ! IF ( epsilon .LT. 1.0E-10 )  THEN
       !    KK_coal = pi * ( rn + rm )**2 * E_H80(rn,rm) * ABS( wsn - wsm )
       ! ELSE
       !    KK_coal = E_H80(rn,rm) * gck(rn,rm,wsn,wsm,diss_LCM(i,j,k),tke_LCM(i,j,k)) * E_turb(rn,rm,diss_LCM(i,j,k))
       ! ENDIF
!
!--    Get collection kernel based on Long (1974)
       ! IF ( MAX(rn,rm) .LE. 50.0E-6 )  THEN
       !    KK_coal = 9.44E9 * ( xn**2 + xm**2 ) / rho_liq**2 * 1.0E6 !1.0E6 necessary for conversion to m3/s
       ! ELSE
       !    KK_coal = 5.78E3 * ( xn + xm ) / rho_liq
       ! ENDIF
!
!--    Probability of collision (not yet coalescence!)
       p_crit = MAX( cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight ) / REAL(grid_state%dV(k), KIND=real64) * KK_coll * time_step
!
!--    Collision probability needs to be upscaled if the LSM method is used.
       IF ( config_state%switch_linear_sampling_collection )  THEN
          half_n_particles = FLOOR( n_particles / 2.0_real64 )
          p_crit           = p_crit * n_particles * ( n_particles - 1.0_real64 ) / ( half_n_particles * 2.0_real64 )
       ENDIF

       IF ( p_crit .GT. randomu(parallel_state%parallel%rank+1) )  THEN

         !Now, need to figure out the probability that colliding droplets coalesce or breakup. Much of this breakup parameterization
         !is based on McFarquhar (2004), itself based on the studies of Low and List (1982) (referred to as LL82). However,
         !LL82 only applies for larger droplets. Therefore, we'll use Seifert et al.(2005)'s parameteriation for droplets under 300um,
         !then smoothly vary into the LL82 coalescence efficiency between 300um and 600um, above which only the LL82 values
         !will be used

         IF (Ds .lt. 0.1E-3_real64) THEN
            Ecoal = 1.0_real64
         ELSEIF (Ds .lt. 0.6E-3_real64) THEN

            ecoal_s = ecoal_seifert(Ds, Dl, Vs, Vl)
            CALL coll_energy(Ds, Dl, Vs, Vl, CKE, St, Sc, W1, W2, DelSsig)

            ! CKE = (2. * rho_liq * pi / 3.) * (rn**3*rm**3 / (rn**3 + rm**3))*(wsn - wsm)**2 !Collision kinetic energy
            ! !From LL82 Part I Eq. 3.3. Their equation uses 1/12 rather than 2 because they use diameter rather than radius
            ! St = pi * sigma * ((2.0*rn)**2 + (2.0*rm)**2) !Total surface energy of the two separate droplets
            ! !Eq. 4.2 in LL82 Part I
            ! Sc = pi * sigma * ((2.0*rn)**3 + (2.0*rm)**3)**(2./3.)
            ! !Eq. 4.3 in LL82 Part I
            ! DelSsig = St-Sc
            ! !Eq. 4.1 in LL82 Part I
            Et = CKE+DelSSig
            !Eq 4.4 in LL82 Part I
            IF (Et .lt. 5E-6_real64) THEN
               ecoal_ll = 0.778_real64*(1+min(rn, rm)/max(rn, rm))**(-2)*EXP(-2.61E6_real64*sigma*Et**2/Sc)
            ELSE
               ecoal_ll = 0.0_real64
            ENDIF

            Ecoal = 0.5_real64*((1+ COS((MAX(Ds, 0.3E-3_real64)-0.3E-3_real64)*pi/0.3E-3_real64))*ecoal_s + (1-COS((MAX(Ds,0.3E-3_real64)-0.3E-3_real64)*pi/(0.3E-3_real64)))*ecoal_ll)
         ELSE
            CALL coll_energy(Ds, Dl, Vs, Vl, CKE, St, Sc, W1, W2, DelSsig)

            Et = CKE+DelSSig
            !Eq 4.4 in LL82 Part I
            IF (Et .lt. 5E-6_real64) THEN
               Ecoal = 0.778_real64*(1+min(rn, rm)/max(rn, rm))**(-2)*EXP(-2.61E6_real64*sigma*Et**2/Sc)
            ELSE
               Ecoal = 0.0_real64
            ENDIF
         ENDIF
         IF ( p_crit .LE. 1.0_real64 )  THEN
!
!--          If a single collision takes place, p_crit must be 1
            p_crit = 1.0_real64
         ELSE
!
!--          Multiple collisions
            p_crit = MAX( NINT( p_crit ), 1 )
!
!--          Calculate a limiting p_crit that ensures that no more particles are collected than
!--          available ( MAX(A,B) - p * MIN(A,B) >= 1 <=> p <= ( MAX(A,B) - 1 ) / MIN(A,B) )
            p_crit_lim = ( MAX( cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight ) - 1.0_real64 ) &
                           / MIN( cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight )
            p_crit_lim = MAX( FLOOR( p_crit_lim ), 1 )
!
!--          p_crit must be the minimum of the limiter and the original value
            p_crit = MIN( p_crit_lim, p_crit )
         ENDIF

         DO pcount = 1, NINT(p_crit)
            x_rand = randomu(parallel_state%parallel%rank+1)
            IF (.not. (config_state%switch_breakup) .or. x_rand .lt. Ecoal) THEN
               coalescence_count = coalescence_count + 1
            ELSE
               breakup_count = breakup_count + 1
            ENDIF
         END DO

      ENDIF

    ENDIF

 END SUBROUTINE determine_collision

 SUBROUTINE update_breakup(n,m,i,j,k)
   USE iso_fortran_env, ONLY: real64
   USE lcm_particle_state, ONLY: cell_particles, t_frz => ice_freezing_temperature
   USE lcm_config_state, ONLY: config_state
   USE lcm_parameters, ONLY: pi, rho_liq
   USE lcm_parallel_state, ONLY: parallel_state
   IMPLICIT NONE
   INTEGER, INTENT(IN) :: n, m, i, j, k
   INTEGER             :: incounter
   INTEGER(KIND=8)     :: s_ind, l_ind, collnum, p, MinN, Mults, Multf
   REAL(real64) :: Dl, Ds, CKE, W1, W2, St, Sc, DelSsig, &
           Rf, Rs, Rd, Ff, Fs, Fd, Vs, Vl,       &
           Ms0, Ml0, Ms1, Ml1, Mf, mn, mm,  &
           cs, cl, cf, cm, Df, Dp, Minddiff,           &
           newnum, newmass, newccn, ffl, ffs, ffm
   REAL(real64), DIMENSION(4) :: in_m, in_s, in_l, in_f, newin !IN mass arrays
   REAL(real64), DIMENSION(4) :: ps, pl, pf, pm          !CCN proportion arrays


   !Figure out the smaller weighting factor
   collnum = MIN(cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight)

   !Figure out which index corresponds to the larger particle and which to the smaller particle
   !For now, only allow a single breakup event per timestep. Might change this later, but for now I worry that particle
   !properties change too much by the first breakup to make a second one valid. - B.Ascher 11.06.2025
   mn = cell_particles(i,j,k)%particles(n)%mass_water/REAL(cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
   mm = cell_particles(i,j,k)%particles(m)%mass_water/REAL(cell_particles(i,j,k)%particles(m)%weight, KIND=real64)

   IF (mn .gt. mm) THEN
      s_ind = m
      l_ind = n
      Ms0 = mm
      Ml0 = mn
   ELSE
      s_ind = n
      l_ind = m
      Ms0 = mn
      Ml0 = mm
   ENDIF
   Ds = ((6._real64/(pi*rho_liq)*Ms0)**(1._real64/3._real64)) !small particle diameter
   Dl = ((6._real64/(pi*rho_liq)*Ml0)**(1._real64/3._real64)) !large particle diameter
   Vs = cell_particles(i,j,k)%particles(s_ind)%w_sedi                                       !small particle fall speed
   Vl = cell_particles(i,j,k)%particles(l_ind)%w_sedi                                       !large particle fall speed
   cs = cell_particles(i,j,k)%particles(s_ind)%mass_aero/cell_particles(i,j,k)%particles(s_ind)%weight                  !small particle aerosol mass
   cl = cell_particles(i,j,k)%particles(l_ind)%mass_aero/cell_particles(i,j,k)%particles(l_ind)%weight                  !large particle aerosol mass
   in_s = cell_particles(i,j,k)%particles(s_ind)%in_surface_area/cell_particles(i,j,k)%particles(s_ind)%weight !small particle IN surface area
   in_l = cell_particles(i,j,k)%particles(l_ind)%in_surface_area/cell_particles(i,j,k)%particles(l_ind)%weight !large particle IN surface area
   ps = cell_particles(i,j,k)%particles(s_ind)%aerosol_portions !small particle aerosol mass fractions
   pl = cell_particles(i,j,k)%particles(l_ind)%aerosol_portions !large particle aerosol mass fractions
   ffs = cell_particles(i,j,k)%particles(s_ind)%cold_fraction !small particle cold fraction
   ffl = cell_particles(i,j,k)%particles(l_ind)%cold_fraction !large particle cold fraction

   CALL coll_energy(Ds, Dl, Vs, Vl, CKE, St, Sc, W1, W2, DelSsig)
   CALL breakup_fractions(Ds, Dl, CKE, St, Sc, W1, W2, DelSsig, Ff, Fs, Fd, Rf, Rs, Rd)
   CALL breakup_mcfarquhar(Ds, Dl, Vs, Vl, CKE, St, Sc, W1, W2, DelSsig, Ff, Fs, Fd, Rf, Rs, Rd, Mults, Multf, Ms1, Ml1, Mf)
   pm = (ps*cs + pl*cl)/SUM(ps*cs + pl*cl) !Aerosol portions of the merged droplet - proportional to the aerosol mass in each colliding droplet
   ffm = (ffl * Ml0 + ffs * Ms0) / (Ml0 + Ms0)
   cm = cs + cl
   in_m = in_s + in_l
   cs = Ms1/(Ms0 + Ml0)*cm
   cl = Ml1/(Ms0 + Ml0)*cm
   cf = Mf/(Ms0 + Ml0)*cm
   in_s = Ms1/(Ms0 + Ml0)*in_m
   in_l = Ml1/(Ms0 + Ml0)*in_m
   in_f = Mf/(Ms0 + Ml0)*in_m
   Df = (6/(pi*rho_liq)*Mf)**(1._real64/3._real64)

   !breakup_conserve_flag determines whether we proceed along an approach preserving droplet sizes as much as possible,
   !or whether we follow the De Jong et al. (2023) approach of averaging fragment sizes, leaving the SD with the larger weighting
   !factor alone, and assigning all droplets within the SD with the smaller weighting factor to the average fragment mass
   IF (config_state%breakup_conserve_mode .EQ. 1) THEN !First option; try to preserve large and small droplet masses as much as possible
      MinN = -1 !Index of particle to merge fragments with
      cell_particles(i,j,k)%particles(l_ind)%mass_water = REAL((Ml0*(cell_particles(i,j,k)%particles(l_ind)%weight-collnum))+ Ml1*collnum, KIND=real64)
      cell_particles(i,j,k)%particles(l_ind)%aerosol_portions = REAL(pl * (cell_particles(i,j,k)%particles(l_ind)%mass_aero/cell_particles(i,j,k)%particles(l_ind)%weight)*(cell_particles(i,j,k)%particles(l_ind)%weight - collnum) + pm * cl * collnum, KIND=real64)
      cell_particles(i,j,k)%particles(l_ind)%aerosol_portions = cell_particles(i,j,k)%particles(l_ind)%aerosol_portions/SUM(cell_particles(i,j,k)%particles(l_ind)%aerosol_portions)
      cell_particles(i,j,k)%particles(l_ind)%mass_aero = REAL((cell_particles(i,j,k)%particles(l_ind)%mass_aero/cell_particles(i,j,k)%particles(l_ind)%weight)*(cell_particles(i,j,k)%particles(l_ind)%weight - collnum) &
                              + cl*collnum, KIND=real64)
      cell_particles(i,j,k)%particles(l_ind)%in_surface_area = REAL(&
      (cell_particles(i,j,k)%particles(l_ind)%in_surface_area/cell_particles(i,j,k)%particles(l_ind)%weight)*(cell_particles(i,j,k)%particles(l_ind)%weight - collnum) &
      + in_l*collnum, KIND=real64)
      cell_particles(i,j,k)%particles(l_ind)%cold_fraction = REAL((ffl*Ml0*(cell_particles(i,j,k)%particles(l_ind)%weight - collnum) + ffm*Ml1*collnum)/cell_particles(i,j,k)%particles(l_ind)%mass_water, &
      kind=real64)

      !Here, set the small particle's mass to be the pre-collision mass times the number of remaining uncollided droplets plus
      !the post-collision mass times the number of collided small droplets

      IF (Mults .gt. 0) THEN !Filament breakup, where the small droplet survives
         Minddiff = ABS(Df - (6/(pi*rho_liq)*Ms1)**(1._real64/3._real64)) !Difference between small droplet size and fragment size
         IF (Multf .gt. 0) THEN
            DO p = 1, cell_particles(i,j,k)%count
               Dp = (6/(pi*rho_liq)*cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight)**(1._real64/3._real64)
               IF (ABS(Dp - Df) .lt. Minddiff .AND. (ABS(Dp-Df) .LT. 0.1E-3_real64) .AND. (cell_particles(i,j,k)%particles(p)%particle_type .gt. 0)) THEN !Condition: merging particle must have a diameter within
                                                                                 !0.1 mm of the fragment and be the best-matching diameter in the gridbox
                  Minddiff = ABS(Dp-Df)
                  MinN = p
               ENDIF
            END DO
         ENDIF

         IF (MinN .gt. 0) THEN !Successfully assigned the fragments to another particle within the gridbox
            cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Multf*collnum, KIND=8)
            ! SAM uses ivar(iFF) here; iFF belongs to the real particle fields.
            cell_particles(i,j,k)%particles(MinN)%cold_fraction = REAL((cell_particles(i,j,k)%particles(MinN)%mass_water*cell_particles(i,j,k)%particles(MinN)%cold_fraction + ffm*Mf*Multf*collnum) / &
                                            (cell_particles(i,j,k)%particles(MinN)%mass_water + Mf*Multf*collnum), KIND=real64)
            cell_particles(i,j,k)%particles(MinN)%mass_water = REAL(cell_particles(i,j,k)%particles(MinN)%mass_water + Mf*Multf*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(MinN)%aerosol_portions = REAL(cell_particles(i,j,k)%particles(MinN)%aerosol_portions*cell_particles(i,j,k)%particles(MinN)%mass_aero + pm*cf*Multf*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(MinN)%aerosol_portions = REAL(cell_particles(i,j,k)%particles(MinN)%aerosol_portions/SUM(cell_particles(i,j,k)%particles(MinN)%aerosol_portions), KIND=real64)
            cell_particles(i,j,k)%particles(MinN)%mass_aero = REAL(cell_particles(i,j,k)%particles(MinN)%mass_aero + cf*Multf*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(MinN)%in_surface_area = REAL(cell_particles(i,j,k)%particles(MinN)%in_surface_area &
                                                            + in_f*Multf*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%mass_water = REAL((Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum)) + Ms1*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%cold_fraction =REAL((ffs*Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) + ffm*Ms1*collnum) / &
                                           (Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) + Ms1*collnum), KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%aerosol_portions = REAL(cell_particles(i,j,k)%particles(s_ind)%aerosol_portions*(cell_particles(i,j,k)%particles(s_ind)%mass_aero/cell_particles(i,j,k)%particles(s_ind)%weight * (cell_particles(i,j,k)%particles(s_ind)%weight - collnum)) &
                                                + pm*cs*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%aerosol_portions = REAL(cell_particles(i,j,k)%particles(s_ind)%aerosol_portions/SUM(cell_particles(i,j,k)%particles(s_ind)%aerosol_portions), KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%mass_aero = REAL((cell_particles(i,j,k)%particles(s_ind)%mass_aero/cell_particles(i,j,k)%particles(s_ind)%weight)*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) &
                                    + cs*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%in_surface_area = REAL(&
            (cell_particles(i,j,k)%particles(s_ind)%in_surface_area/cell_particles(i,j,k)%particles(s_ind)%weight)*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) &
            +in_s*collnum, KIND=real64)
         ELSE !In case no appropriate merging particle within the gridbox was found, merge with the small drop remnant
            cell_particles(i,j,k)%particles(s_ind)%mass_water = REAL((Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum)) + Ms1*collnum + &
                                       Mf*Multf*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%cold_fraction = REAL((ffs*Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) + ffm * (Ms1*collnum + Mf*Multf*collnum))&
                                       /(Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight-collnum) + Ms1*collnum + Mf*Multf*collnum), KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%aerosol_portions = REAL(cell_particles(i,j,k)%particles(s_ind)%aerosol_portions*(cell_particles(i,j,k)%particles(s_ind)%mass_aero/cell_particles(i,j,k)%particles(s_ind)%weight)*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) &
                                                  + pm*collnum*(cs + cf*Multf), KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%aerosol_portions = REAL(cell_particles(i,j,k)%particles(s_ind)%aerosol_portions/SUM(cell_particles(i,j,k)%particles(s_ind)%aerosol_portions), KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%mass_aero = REAL((cell_particles(i,j,k)%particles(s_ind)%mass_aero/cell_particles(i,j,k)%particles(s_ind)%weight)*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) &
                                    + cs*collnum + cf*Multf*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%in_surface_area = REAL(&
            (cell_particles(i,j,k)%particles(s_ind)%in_surface_area/cell_particles(i,j,k)%particles(s_ind)%weight)*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) &
            +in_s*collnum + in_f*Multf*collnum, KIND=real64)
            cell_particles(i,j,k)%particles(s_ind)%weight = INT(cell_particles(i,j,k)%particles(s_ind)%weight + Multf*collnum, KIND=8)
         ENDIF
      ELSE !Sheet or disk breakup, where the small droplet is destroyed and turns into another fragment

         cell_particles(i,j,k)%particles(s_ind)%mass_water = REAL(Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) + Mf*Multf*collnum, KIND=real64)
         cell_particles(i,j,k)%particles(s_ind)%cold_fraction = REAL((ffs*Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) + ffm*Mf*Multf*collnum) / &
                                    (Ms0*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) + Mf*Multf*collnum), KIND=8)
         cell_particles(i,j,k)%particles(s_ind)%aerosol_portions = REAL(ps*(cell_particles(i,j,k)%particles(s_ind)%mass_aero/cell_particles(i,j,k)%particles(s_ind)%weight)*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) &
                                    + pm*cf*Multf*collnum, KIND=real64)
         cell_particles(i,j,k)%particles(s_ind)%aerosol_portions = REAL(cell_particles(i,j,k)%particles(s_ind)%aerosol_portions/SUM(cell_particles(i,j,k)%particles(s_ind)%aerosol_portions), KIND=real64)
         cell_particles(i,j,k)%particles(s_ind)%mass_aero = REAL((cell_particles(i,j,k)%particles(s_ind)%mass_aero/cell_particles(i,j,k)%particles(s_ind)%weight)*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) &
                                    + cf*Multf*collnum, KIND=real64)
         cell_particles(i,j,k)%particles(s_ind)%in_surface_area = REAL(&
         (cell_particles(i,j,k)%particles(s_ind)%in_surface_area/cell_particles(i,j,k)%particles(s_ind)%weight)*(cell_particles(i,j,k)%particles(s_ind)%weight - collnum) &
         + in_f*Multf*collnum, KIND=real64)
         cell_particles(i,j,k)%particles(s_ind)%weight = INT(cell_particles(i,j,k)%particles(s_ind)%weight + (Multf-1)*collnum, KIND=8) !-1 because the small droplet was destroyed in the collision
      ENDIF

   ELSE !Here, follow the De Jong et al. (2023) approach. Say that all of the smaller-weighting factor SD's droplets have fragmented
      !And reduce the weighting factor of the initially larger-weighting-factor droplet. Incorporate collision-involved droplets in the smaller-weighting factor droplet
      IF (cell_particles(i,j,k)%particles(n)%weight .LT. cell_particles(i,j,k)%particles(m)%weight) THEN
         IF (Mults .gt. 0) THEN !Proxy for a filament breakup, since that's the only type of collision in which the small droplet survives
            cell_particles(i,j,k)%particles(n)%weight = INT(collnum*(Multf+2), KIND=8)
            cell_particles(i,j,k)%particles(n)%mass_water = REAL(collnum*(Ms1 + Ml1 + Multf*Mf), KIND=real64)
            cell_particles(i,j,k)%particles(n)%mass_aero = REAL(collnum*(cs + cl + Multf*cf), KIND=real64)
            cell_particles(i,j,k)%particles(n)%in_surface_area = REAL(collnum*(in_s + in_l + Multf*in_f), KIND=real64)
            cell_particles(i,j,k)%particles(n)%aerosol_portions = REAL(pm, KIND=real64)
         ELSE !Sheet or disk breakup
            cell_particles(i,j,k)%particles(n)%weight = INT(collnum*(Multf+1), KIND=8)
            cell_particles(i,j,k)%particles(n)%mass_water = REAL(collnum*(Ml1 + Multf*Mf), KIND=real64)
            cell_particles(i,j,k)%particles(n)%mass_aero = REAL(collnum*(cl + Multf*cf), KIND=real64)
            cell_particles(i,j,k)%particles(n)%in_surface_area = REAL(collnum*(in_l + Multf*in_f), KIND=real64)
            cell_particles(i,j,k)%particles(n)%aerosol_portions = REAL(pm, KIND=real64)
         ENDIF
         cell_particles(i,j,k)%particles(n)%cold_fraction = ffm

         cell_particles(i,j,k)%particles(m)%mass_water = REAL(mm * (cell_particles(i,j,k)%particles(m)%weight - collnum), KIND=real64)
         cell_particles(i,j,k)%particles(m)%mass_aero = REAL(cell_particles(i,j,k)%particles(m)%mass_aero/cell_particles(i,j,k)%particles(m)%weight*(cell_particles(i,j,k)%particles(m)%weight - collnum), KIND=real64)
         cell_particles(i,j,k)%particles(m)%in_surface_area = REAL(cell_particles(i,j,k)%particles(m)%in_surface_area/cell_particles(i,j,k)%particles(m)%weight * &
                                                      (cell_particles(i,j,k)%particles(m)%weight - collnum), KIND=real64)
         cell_particles(i,j,k)%particles(m)%weight = INT(cell_particles(i,j,k)%particles(m)%weight - collnum, KIND=8)
      ELSEIF (cell_particles(i,j,k)%particles(m)%weight .LT. cell_particles(i,j,k)%particles(n)%weight) THEN
         IF (Mults .gt. 0) THEN !Filament breakup, where the small droplet survives
            cell_particles(i,j,k)%particles(m)%weight = INT(collnum*(Multf+2), KIND=8)
            cell_particles(i,j,k)%particles(m)%mass_water = REAL(collnum*(Ms1 + Ml1 + Multf*Mf), KIND=real64)
            cell_particles(i,j,k)%particles(m)%mass_aero = REAL(collnum*(cs + cl + Multf*cf), KIND=real64)
            cell_particles(i,j,k)%particles(m)%in_surface_area = REAL(collnum*(in_s + in_l + Multf*in_f), KIND=real64)
            cell_particles(i,j,k)%particles(m)%aerosol_portions = REAL(pm, KIND=real64)
         ELSE !Sheet or disk breakup
            cell_particles(i,j,k)%particles(m)%weight = INT(collnum*(Multf+1), KIND=8)
            cell_particles(i,j,k)%particles(m)%mass_water = REAL(collnum*(Ml1 + Multf*Mf), KIND=real64)
            cell_particles(i,j,k)%particles(m)%mass_aero = REAL(collnum*(cl + Multf*cf), KIND=real64)
            cell_particles(i,j,k)%particles(m)%in_surface_area = REAL(collnum*(in_l + Multf*in_f), KIND=real64)
            cell_particles(i,j,k)%particles(m)%aerosol_portions = REAL(pm, KIND=real64)
         ENDIF
         cell_particles(i,j,k)%particles(m)%cold_fraction = ffm

         cell_particles(i,j,k)%particles(n)%mass_water = REAL(mn * (cell_particles(i,j,k)%particles(n)%weight - collnum), KIND=real64)
         cell_particles(i,j,k)%particles(n)%mass_aero = REAL(cell_particles(i,j,k)%particles(n)%mass_aero/cell_particles(i,j,k)%particles(n)%weight*(cell_particles(i,j,k)%particles(n)%weight - collnum), KIND=real64)
         cell_particles(i,j,k)%particles(n)%in_surface_area = REAL(cell_particles(i,j,k)%particles(n)%in_surface_area/cell_particles(i,j,k)%particles(n)%weight * &
                                                      (cell_particles(i,j,k)%particles(n)%weight - collnum), real64)
         cell_particles(i,j,k)%particles(n)%weight = INT(cell_particles(i,j,k)%particles(n)%weight - collnum, KIND=8)
      ELSE !Particles have equal weighting factor; in this case, spread the fragmentation equally among them
        !No droplets left unaffected - therefore, new mass is simply the mass of the new large, small, and fragment droplets
         IF (Mults > 0)THEN !Filament collision, where the small droplet survives
               newmass = collnum*(Ms1 + Ml1 + Mf*Multf)
               newccn = collnum*(cs + cl + Multf*cf)
               newin = collnum*(in_s + in_l + Multf*in_f)
               newnum = collnum*(Multf+2)
         ELSE
               newmass = collnum*(Ml1 + Mf*Multf)
               newccn = collnum*(cl + Multf*cf)
               newin = collnum*(in_l + Multf*in_f)
               newnum = collnum*(Multf+1)
         ENDIF
         cell_particles(i,j,k)%particles(n)%weight = floor(newnum / 2._real64, KIND=8)
         cell_particles(i,j,k)%particles(m)%weight = INT(newnum - cell_particles(i,j,k)%particles(n)%weight, KIND=8)
         cell_particles(i,j,k)%particles(n)%mass_water = REAL(newmass/newnum * cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
         cell_particles(i,j,k)%particles(m)%mass_water = REAL(newmass/newnum * cell_particles(i,j,k)%particles(m)%weight, KINd=real64)
         cell_particles(i,j,k)%particles(n)%mass_aero = REAL(newccn/newnum*cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
         cell_particles(i,j,k)%particles(m)%mass_aero = REAL(newccn/newnum*cell_particles(i,j,k)%particles(m)%weight, KIND=real64)
         cell_particles(i,j,k)%particles(n)%in_surface_area = REAL(newin/newnum*cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
         cell_particles(i,j,k)%particles(m)%in_surface_area = REAL(newin/newnum*cell_particles(i,j,k)%particles(m)%weight, KIND=real64)
         cell_particles(i,j,k)%particles(n)%aerosol_portions = REAL(pm, KIND=real64)
         cell_particles(i,j,k)%particles(m)%aerosol_portions = REAL(pm, KIND=real64)
         cell_particles(i,j,k)%particles(n)%cold_fraction = ffm
         cell_particles(i,j,k)%particles(m)%cold_fraction = ffm
      ENDIF
   ENDIF

   !Update IN and freezing temperature information
   IF(.not. config_state%flag_escapein) THEN !B.Ascher 15.05.2026 - Disable this for ESCAPE sims currently, since they don't use IN mass and it's misleading
      !Update IN and freezing temperature information
      IF (sum(cell_particles(i,j,k)%particles(n)%in_surface_area) .GT. 0.0_real64) THEN
         cell_particles(i,j,k)%particles(n)%particle_type = 2
         DO incounter = 1, 4
            cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, t_frz(incounter, cell_particles(i,j,k)%particles(n)%in_surface_area(incounter)/cell_particles(i,j,k)%particles(n)%weight, parallel_state%parallel%rank+1))
         END DO
      ENDIF
      IF (sum(cell_particles(i,j,k)%particles(m)%in_surface_area) .GT. 0.0_real64) THEN
         cell_particles(i,j,k)%particles(m)%particle_type = 2
         DO incounter = 1, 4
            cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, t_frz(incounter, cell_particles(i,j,k)%particles(m)%in_surface_area(incounter)/cell_particles(i,j,k)%particles(m)%weight, parallel_state%parallel%rank+1))
         END DO
      ENDIF

      IF ((config_state%breakup_conserve_mode .eq. 1) .and. (MinN .gt. 0)) THEN
         IF (sum(cell_particles(i,j,k)%particles(MinN)%in_surface_area) .GT. 0.0_real64) THEN
            cell_particles(i,j,k)%particles(MinN)%particle_type = 2
            DO incounter = 1, 4
               cell_particles(i,j,k)%particles(MinN)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(MinN)%freezing_temperature, t_frz(incounter, cell_particles(i,j,k)%particles(MinN)%in_surface_area(incounter)/cell_particles(i,j,k)%particles(MinN)%weight, parallel_state%parallel%rank+1))
            END DO
         ENDIF
      ENDIF
   ENDIF

   fields%breakup_number%values(i,j,k) = fields%breakup_number%values(i,j,k) + collnum * Multf
   fields%breakup_number_profile%values(1,1,k) = fields%breakup_number_profile%values(1,1,k) + collnum * Multf

 END SUBROUTINE update_breakup

 SUBROUTINE update_coalescence(n,m,i,j,k,coalescence_count)

    USE iso_fortran_env, ONLY: real64
    USE lcm_particle_state, ONLY: cell_particles, t_frz => ice_freezing_temperature
    USE lcm_config_state, ONLY: config_state
    USE lcm_parameters, ONLY: pi, rho_liq
    USE lcm_parallel_state, ONLY: parallel_state

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: n, m, i, j, k
    INTEGER             :: intype
    INTEGER, INTENT(IN) :: coalescence_count
    REAL(real64)                :: xn, xm, xsn, xsm

    REAL(real64), DIMENSION(4)  :: xim, xin
    REAL(real64)                :: x_separate, sfc_in, frztemp

!
!-- calculate separation mass
    x_separate = 4.0_real64 / 3.0_real64 * pi * rho_liq * REAL(config_state%r_separate_micro, KIND=real64)**3
!
!-- Compute mass of superdroplets n and m
    xn = cell_particles(i,j,k)%particles(n)%mass_water / cell_particles(i,j,k)%particles(n)%weight
    xm = cell_particles(i,j,k)%particles(m)%mass_water / cell_particles(i,j,k)%particles(m)%weight
!
!-- Compute aerosol mass of superdroplet n and m
    xsn = cell_particles(i,j,k)%particles(n)%mass_aero / cell_particles(i,j,k)%particles(n)%weight
    xsm = cell_particles(i,j,k)%particles(m)%mass_aero / cell_particles(i,j,k)%particles(m)%weight
!
!-- Compute IN surface area of superdroplets n and m
    xin = cell_particles(i,j,k)%particles(n)%in_surface_area / cell_particles(i,j,k)%particles(n)%weight
    xim = cell_particles(i,j,k)%particles(m)%in_surface_area / cell_particles(i,j,k)%particles(m)%weight

!
!-- Each droplet of the super-droplet with the smaller weighting
!-- factor collects one droplet of the super-droplet with the larger
!-- weighting factor

!-- Currently, the way IN is handled in this routine is quite complicated; It would be simpler if we could
!-- keep track of IN surface area as a len-4 array within each particle. Ask Fabian about this
!-- B.Ascher 26.05.2025
    IF ( cell_particles(i,j,k)%particles(n)%weight .LT. cell_particles(i,j,k)%particles(m)%weight )  THEN

       cell_particles(i,j,k)%particles(n)%mass_water  = REAL( cell_particles(i,j,k)%particles(n)%mass_water + cell_particles(i,j,k)%particles(n)%weight * xm * coalescence_count, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%mass_water  = REAL( cell_particles(i,j,k)%particles(m)%mass_water - cell_particles(i,j,k)%particles(n)%weight * xm * coalescence_count, KIND=real64 )

       ! this must be done before the new iN is calculated
       ! aerosol mode portions change for colliding particles (only)
       cell_particles(i,j,k)%particles(n)%aerosol_portions  = REAL(   cell_particles(i,j,k)%particles(n)%aerosol_portions*cell_particles(i,j,k)%particles(n)%mass_aero &
                                        &       + cell_particles(i,j,k)%particles(m)%aerosol_portions*cell_particles(i,j,k)%particles(n)%weight * xsm * coalescence_count &
                                        & , KIND=real64 )
       cell_particles(i,j,k)%particles(n)%aerosol_portions  = cell_particles(i,j,k)%particles(n)%aerosol_portions / SUM(cell_particles(i,j,k)%particles(n)%aerosol_portions)
       cell_particles(i,j,k)%particles(n)%cold_fraction = REAL((cell_particles(i,j,k)%particles(n)%cold_fraction * xn + cell_particles(i,j,k)%particles(m)%cold_fraction * xm  * coalescence_count)*cell_particles(i,j,k)%particles(n)%weight / &
                              cell_particles(i,j,k)%particles(n)%mass_water, KIND=real64)

       cell_particles(i,j,k)%particles(n)%mass_aero  = REAL( cell_particles(i,j,k)%particles(n)%mass_aero + cell_particles(i,j,k)%particles(n)%weight * xsm * coalescence_count, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%mass_aero  = REAL( cell_particles(i,j,k)%particles(m)%mass_aero - cell_particles(i,j,k)%particles(n)%weight * xsm * coalescence_count, KIND=real64 )

       cell_particles(i,j,k)%particles(n)%in_surface_area = &
       REAL( cell_particles(i,j,k)%particles(n)%in_surface_area + cell_particles(i,j,k)%particles(n)%weight * xim * coalescence_count, KIND=real64)
       cell_particles(i,j,k)%particles(m)%in_surface_area  = &
       REAL( cell_particles(i,j,k)%particles(m)%in_surface_area - cell_particles(i,j,k)%particles(n)%weight * xim * coalescence_count, KIND=real64)

       cell_particles(i,j,k)%particles(m)%weight = cell_particles(i,j,k)%particles(m)%weight - cell_particles(i,j,k)%particles(n)%weight * coalescence_count
      !
      !--    If true, particle n has or will get IN due to this interaction
      IF (cell_particles(i,j,k)%particles(m)%particle_type .EQ. 2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         cell_particles(i,j,k)%particles(n)%particle_type = 2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         IF (.not. config_state%flag_escapein) THEN
            DO intype = 1,4
               sfc_in = cell_particles(i,j,k)%particles(n)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
               cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
            END DO
         ELSE
            cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, cell_particles(i,j,k)%particles(m)%freezing_temperature)
         ENDIF
      ENDIF
!
!--    Analysis to determine autoconversion and accretion rates
       IF ( xm .LT. x_separate  .AND.  xn .LT. x_separate  .AND.  xm * coalescence_count + xn .GE. x_separate )  THEN
          fields%aut_prof%values(1,1,k) = fields%aut_prof%values(1,1,k) + ( xm * coalescence_count + xn ) * cell_particles(i,j,k)%particles(n)%weight
       ENDIF
       IF ( xm .GE. x_separate .AND. xn .LT. x_separate )  THEN
          fields%acc_prof%values(1,1,k) = fields%acc_prof%values(1,1,k) + xn * cell_particles(i,j,k)%particles(n)%weight
       ENDIF
       IF ( xm .LT. x_separate .AND. xn .GE. x_separate )  THEN
          fields%acc_prof%values(1,1,k) = fields%acc_prof%values(1,1,k) + xm * coalescence_count * cell_particles(i,j,k)%particles(n)%weight
       ENDIF

       fields%coalescence_mass%values(i,j,k) = fields%coalescence_mass%values(i,j,k) + ( xm * coalescence_count + xn ) * cell_particles(i,j,k)%particles(n)%weight
       fields%coal_prof%values(1,1,k) = fields%coal_prof%values(1,1,k) + ( xm * coalescence_count + xn ) * cell_particles(i,j,k)%particles(n)%weight

    ELSEIF ( cell_particles(i,j,k)%particles(m)%weight .LT. cell_particles(i,j,k)%particles(n)%weight )  THEN

       cell_particles(i,j,k)%particles(m)%mass_water = REAL( cell_particles(i,j,k)%particles(m)%mass_water + cell_particles(i,j,k)%particles(m)%weight * xn * coalescence_count, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%mass_water = REAL( cell_particles(i,j,k)%particles(n)%mass_water - cell_particles(i,j,k)%particles(m)%weight * xn * coalescence_count, KIND=real64 )

       ! aerosol mode portions change for colliding particles (only)
       ! this must be done before the new iN is calculated
       cell_particles(i,j,k)%particles(m)%aerosol_portions  = REAL(   cell_particles(i,j,k)%particles(m)%aerosol_portions*cell_particles(i,j,k)%particles(m)%mass_aero &
                                        &       + cell_particles(i,j,k)%particles(n)%aerosol_portions*cell_particles(i,j,k)%particles(m)%weight * xsn * coalescence_count &
                                        & , KIND=real64 )
       cell_particles(i,j,k)%particles(m)%aerosol_portions  = cell_particles(i,j,k)%particles(m)%aerosol_portions / SUM(cell_particles(i,j,k)%particles(m)%aerosol_portions)

       cell_particles(i,j,k)%particles(m)%cold_fraction = REAL((cell_particles(i,j,k)%particles(m)%cold_fraction * xm + cell_particles(i,j,k)%particles(n)%cold_fraction* xn * coalescence_count)*cell_particles(i,j,k)%particles(m)%weight &
                              / cell_particles(i,j,k)%particles(m)%mass_water, KIND=real64)

       cell_particles(i,j,k)%particles(m)%mass_aero = REAL( cell_particles(i,j,k)%particles(m)%mass_aero + cell_particles(i,j,k)%particles(m)%weight * xsn * coalescence_count, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%mass_aero = REAL( cell_particles(i,j,k)%particles(n)%mass_aero - cell_particles(i,j,k)%particles(m)%weight * xsn * coalescence_count, KIND=real64 )

       cell_particles(i,j,k)%particles(m)%in_surface_area = &
       REAL (cell_particles(i,j,k)%particles(m)%in_surface_area + cell_particles(i,j,k)%particles(m)%weight * xin * coalescence_count, KIND=real64)
       cell_particles(i,j,k)%particles(n)%in_surface_area = &
       REAL (cell_particles(i,j,k)%particles(n)%in_surface_area - cell_particles(i,j,k)%particles(m)%weight * xin * coalescence_count, KIND=real64)


       cell_particles(i,j,k)%particles(n)%weight = cell_particles(i,j,k)%particles(n)%weight - cell_particles(i,j,k)%particles(m)%weight * coalescence_count
      !
      !--    If true, particle m has or will get IN due to this interaction
       IF (cell_particles(i,j,k)%particles(n)%particle_type .EQ. 2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         cell_particles(i,j,k)%particles(m)%particle_type = 2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         IF (.not. config_state%flag_escapein) THEN
            DO intype = 1,4
               sfc_in = cell_particles(i,j,k)%particles(m)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(m)%weight, KIND=real64)
               cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
            END DO
         ELSE
            cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, cell_particles(i,j,k)%particles(n)%freezing_temperature)
         ENDIF
       ENDIF
!
!--    Analysis to determine autoconversion and accretion rates
       IF ( xm .LT. x_separate  .AND.  xn .LT. x_separate  .AND.  xm + xn * coalescence_count .GE. x_separate )  THEN
          fields%aut_prof%values(1,1,k) = fields%aut_prof%values(1,1,k) + ( xm + xn * coalescence_count ) * cell_particles(i,j,k)%particles(m)%weight
       ENDIF
       IF ( xn .GE. x_separate .AND. xm .LT. x_separate )  THEN
          fields%acc_prof%values(1,1,k) = fields%acc_prof%values(1,1,k) + xm * cell_particles(i,j,k)%particles(m)%weight
       ENDIF
       IF ( xn .LT. x_separate .AND. xm .GE. x_separate )  THEN
          fields%acc_prof%values(1,1,k) = fields%acc_prof%values(1,1,k) + xn * coalescence_count * cell_particles(i,j,k)%particles(m)%weight
       ENDIF

       fields%coalescence_mass%values(i,j,k) = fields%coalescence_mass%values(i,j,k) + ( xn * coalescence_count + xm ) * cell_particles(i,j,k)%particles(m)%weight
       fields%coal_prof%values(1,1,k) = fields%coal_prof%values(1,1,k) + ( xn * coalescence_count + xm ) * cell_particles(i,j,k)%particles(m)%weight
!
!-- If the weighting factors are equal or the droplets of the same superdroplet collide,
!-- the resultant droplet and aerosol mass is distributed evenly on the two interacting
!-- computational particles.
!--
!-- Multiple collisions cannot be considered here as their collection kernel changes
!-- significantly after the first collection since all droplets will have the same
!-- size, i.e., no differential sedimentation and hence no collsions in the second interaction
    ELSEIF ( cell_particles(i,j,k)%particles(n)%weight .EQ. cell_particles(i,j,k)%particles(m)%weight )  THEN

       cell_particles(i,j,k)%particles(n)%weight = FLOOR( cell_particles(i,j,k)%particles(n)%weight / 2.0_real64, KIND=8 )
       cell_particles(i,j,k)%particles(m)%weight = cell_particles(i,j,k)%particles(m)%weight - cell_particles(i,j,k)%particles(n)%weight

       cell_particles(i,j,k)%particles(n)%mass_water = REAL(( xn + xm ) * cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
       cell_particles(i,j,k)%particles(m)%mass_water = REAL(( xn + xm ) * cell_particles(i,j,k)%particles(m)%weight, KIND=real64)

       cell_particles(i,j,k)%particles(n)%cold_fraction = REAL((xn * cell_particles(i,j,k)%particles(n)%cold_fraction + xm * cell_particles(i,j,k)%particles(m)%cold_fraction) / (xn + xm), KIND=real64)
       cell_particles(i,j,k)%particles(m)%cold_fraction = cell_particles(i,j,k)%particles(n)%cold_fraction

       ! aerosol mode portions change for colliding particles (both super-droplets in this case)
       cell_particles(i,j,k)%particles(m)%aerosol_portions  = (xsn*cell_particles(i,j,k)%particles(n)%aerosol_portions+xsm*cell_particles(i,j,k)%particles(m)%aerosol_portions)
       cell_particles(i,j,k)%particles(m)%aerosol_portions  = cell_particles(i,j,k)%particles(m)%aerosol_portions / SUM(cell_particles(i,j,k)%particles(m)%aerosol_portions)
       cell_particles(i,j,k)%particles(n)%aerosol_portions  = cell_particles(i,j,k)%particles(m)%aerosol_portions

       cell_particles(i,j,k)%particles(n)%mass_aero = REAL(( xsn + xsm ) * cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
       cell_particles(i,j,k)%particles(m)%mass_aero = REAL(( xsn + xsm ) * cell_particles(i,j,k)%particles(m)%weight, KIND=real64)

       cell_particles(i,j,k)%particles(n)%in_surface_area = REAL((xin + xim) * cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
       cell_particles(i,j,k)%particles(m)%in_surface_area = REAL((xin + xim) * cell_particles(i,j,k)%particles(m)%weight, KIND=real64)


      !
      !--    If true, particle n and m will get IN due to this interaction
         IF ( cell_particles(i,j,k)%particles(n)%particle_type .EQ. 2  .OR.  cell_particles(i,j,k)%particles(m)%particle_type .EQ. 2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
            cell_particles(i,j,k)%particles(n)%particle_type = 2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
            cell_particles(i,j,k)%particles(m)%particle_type = 2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
            IF (.not. config_state%flag_escapein) THEN
               DO intype = 1,4
                  sfc_in = cell_particles(i,j,k)%particles(n)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
                  cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
                  cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
               ENDDO
            ELSE
               cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, cell_particles(i,j,k)%particles(m)%freezing_temperature)
               cell_particles(i,j,k)%particles(m)%freezing_temperature = cell_particles(i,j,k)%particles(n)%freezing_temperature
            ENDIF
         ENDIF
!
!--    Analysis to determine autoconversion and accretion rates
       IF ( xm .LT. x_separate  .AND.  xn .LT. x_separate  .AND.  xm + xn .GE. x_separate )  THEN
          IF ( n .NE. m )  THEN
             fields%aut_prof%values(1,1,k) = fields%aut_prof%values(1,1,k) + ( xm + xn ) * ( cell_particles(i,j,k)%particles(n)%weight + cell_particles(i,j,k)%particles(m)%weight )
          ELSE ! internal collisions (n = m)
             fields%aut_prof%values(1,1,k) = fields%aut_prof%values(1,1,k) + ( xm + xn ) * cell_particles(i,j,k)%particles(n)%weight
          ENDIF
       ENDIF
       IF ( ( xm .GE. x_separate .AND. xn .LT. x_separate )  .OR.  ( xm .LT. x_separate .AND. xn .GE. x_separate ) )  THEN
          fields%acc_prof%values(1,1,k) = fields%acc_prof%values(1,1,k) + MIN( xm, xn ) * ( cell_particles(i,j,k)%particles(n)%weight + cell_particles(i,j,k)%particles(m)%weight )
       ENDIF

       fields%coalescence_mass%values(i,j,k) = fields%coalescence_mass%values(i,j,k) + ( xm + xn ) * ( cell_particles(i,j,k)%particles(n)%weight + cell_particles(i,j,k)%particles(m)%weight )
       fields%coal_prof%values(1,1,k) = fields%coal_prof%values(1,1,k) + ( xm + xn ) * ( cell_particles(i,j,k)%particles(n)%weight + cell_particles(i,j,k)%particles(m)%weight )

    ENDIF

 END SUBROUTINE update_coalescence

 SUBROUTINE determine_icecoll(m,n,i,j,k,n_particles,agg_count,icebreak_count,time_step)

    USE iso_fortran_env, ONLY: real64
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_config_state, ONLY: config_state
    USE lcm_grid_state, ONLY: grid_state
    USE lcm_parallel_state, ONLY: parallel_state
    USE lcm_random, ONLY: randomu
    USE lcm_parameters, ONLY: pi, rho_ice

    IMPLICIT NONE

    REAL(real64)                 ::  An, Am, KK_agg, wsn, wsm, p_crit_lim, p_crit, &
                             rimefrac_n, rimefrac_m, KK_coll
    INTEGER              ::  half_n_particles
    INTEGER, INTENT(IN)  ::  m, n, i, j, k, n_particles
    REAL(real64), INTENT(IN) :: time_step
    INTEGER, INTENT(OUT) ::  agg_count, icebreak_count
    LOGICAL              ::  breakup_check1, breakup_check2

    REAL(real64), PARAMETER      :: E_agg = 0.1_real64 ! Morrison and Grabowski (2010) !Think about replacing this with temperature-dependent efficiency from Connolly et al. (2012)
!
    agg_count = 0
    icebreak_count = 0
!-- Collision is only calculated if one weighting factor is larger than 1 to avoid
!-- zero weighting factors
    IF ( MAX( cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight ) .GT. 1_8 ) THEN
!
!--    Compute projected area of superdroplet n and m (Eqn. (5) and (6) in Shima et al. 2020)
       An = pi * MAX( cell_particles(i,j,k)%particles(n)%axis_c, cell_particles(i,j,k)%particles(n)%axis_a )**2 * ( cell_particles(i,j,k)%particles(n)%density / rho_ice )**EXP(-cell_particles(i,j,k)%particles(n)%axis_c/cell_particles(i,j,k)%particles(n)%axis_a)
       Am = pi * MAX( cell_particles(i,j,k)%particles(m)%axis_c, cell_particles(i,j,k)%particles(m)%axis_a )**2 * ( cell_particles(i,j,k)%particles(m)%density / rho_ice )**EXP(-cell_particles(i,j,k)%particles(m)%axis_c/cell_particles(i,j,k)%particles(m)%axis_a)
!
!--    Terminal velocity of superdroplet an and m
       wsn = cell_particles(i,j,k)%particles(n)%w_sedi
       wsm = cell_particles(i,j,k)%particles(m)%w_sedi
!
!--    Aggregation kernel (Eqn. (59) in Shima et al. (2020))
       KK_coll = ( SQRT(An) + SQRT(Am) )**2 * ABS( wsn - wsm )
!
!--    Probability of collision
       p_crit = MAX( cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight ) / REAL(grid_state%dV(k), KIND=real64) * KK_coll * time_step
!
!--    Collision probability needs to be upscaled if the LSM method is used.
       IF ( config_state%switch_linear_sampling_collection )  THEN
          half_n_particles = FLOOR( n_particles / 2.0_real64 )
          p_crit           = p_crit * n_particles * ( n_particles - 1.0_real64 ) / ( half_n_particles * 2.0_real64 )
       ENDIF

!--    Determine whether one of the particles is either graupel/hail or a large frozen droplet. If yes, treat this as a breakup event. If not, treat it as an aggregation event.
!--    In both Phillips et al., (2017) and the TAKAHrim scheme of Georgakaki et al., (2020), only collisions involving at least one rimed particle can lead to SIP
       rimefrac_n = cell_particles(i,j,k)%particles(n)%rimed_mass/cell_particles(i,j,k)%particles(n)%mass_water
       rimefrac_m = cell_particles(i,j,k)%particles(m)%rimed_mass/cell_particles(i,j,k)%particles(m)%mass_water
       IF (p_crit .gt. randomu(parallel_state%parallel%rank+1)) THEN
         breakup_check1 = ((MAX(rimefrac_n, rimefrac_m) .gt. 0.5_real64) .and. (MAX(MAX(cell_particles(i,j,k)%particles(n)%axis_c, cell_particles(i,j,k)%particles(n)%axis_a), MAX(cell_particles(i,j,k)%particles(m)%axis_c, cell_particles(i,j,k)%particles(m)%axis_a)) .ge. 50.0E-6_real64)) !Rime check
         breakup_check2 = ((MAX(cell_particles(i,j,k)%particles(n)%axis_a, cell_particles(i,j,k)%particles(n)%axis_c) .gt. 50.0E-6_real64 .and. (cell_particles(i,j,k)%particles(n)%density .gt. 850.0_real64)) .or. &
         (MAX(cell_particles(i,j,k)%particles(m)%axis_a, cell_particles(i,j,k)%particles(m)%axis_c) .gt. 50.0E-6_real64 .and. (cell_particles(i,j,k)%particles(m)%density .gt. 850.0_real64))) !Large frozen drop check
         IF ((breakup_check1 .or. breakup_check2).and. config_state%switch_icebreak) THEN !Breakup
            icebreak_count = 1
         ELSE
            agg_count = MIN(NINT(E_agg * p_crit), 1)
         ENDIF
      ENDIF
   ENDIF

 END SUBROUTINE determine_icecoll

 SUBROUTINE update_icebreak_phillips(n,m,i,j,k)
   USE iso_fortran_env, ONLY: real64
   USE lcm_particle_state, ONLY: cell_particles, &
                                ERFI => inverse_error_function_approx
   USE lcm_random, ONLY: randomu
   USE lcm_parallel_state, ONLY: parallel_state
   USE lcm_parameters, ONLY: pi, rho_ice

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: i,j,k,n,m
   INTEGER(KIND=8)     :: j_int, k_int, MinN, p, Nmax,            &
                          frag_ind, collnum, Nfrag, counter=0
   REAL(real64)                :: C, Ds, Dl, Vs, Vl, rimefrac_s, rimefrac_l, &
                          dd, deq, alpha, Am, a0, K0,     &
                          colldiam, T0, gamma, psi, zeta,      &
                          fragmass, efactor
   REAL(real64)           mindiff, fragradius, phi,              &
                          oldaaxis, remaaxis, oldcaxis, remcaxis, &
                          oldmass, remmass, oldvolume, remvolume, &
                          oldrho, remrho, newaaxis, newcaxis,     &
                          newmass, newvolume, newrho, oldrime,    &
                          remrime, newrime, fragrime, fragphi,    &
                          x_rand, ierf_dummy, realnfrag
   INTEGER             :: colltype !For now, unused as parameterization only considers "Mode 1" collisions

   REAL(KIND=8)        :: mm, mn

   !-- Ice collisional breakup as parameterized by Phillips et al. (2017) with modifications by Grzegorcyk et al. (2023) for graupel-dendrite collisions

   !Ds and Dl are the diameters of the smaller and larger, respectively
   !Vs and Vl are the fall speeds of the smaller and larger ice particles, respectively
   !rimefrac_s and rimefrac_l are the rime mass fractions of the smaller and larger ice particles, respectively
   !mm, mn are the masses per particle of SDs m and n, respectively
   !dd is the maximum dimension of the smaller particle
   !colldiam is similar to dd, but forced to be within the bounds of each collision class
   !deq is the spherical equivalent diameter of the smaller particle
   !alpha is the spherical equivalent surface area of the smaller particle
   !C is the kinetic energy required to break each fragment
   !Am is the surface density of breakable fragments
   !a0 is a threshold surface density
   !K0 is the collisional kinetic energy (Eq. 1)
   !T is the current grid point temperature
   !T0 is a threshold temperature (in K)
   !Nmax is the maximum number of fragments each collision type can produce
   !psi is a coefficient on the C term to correct for sublimation effects in observations
   !zeta is the fraction of the smaller particle's mass contained in each fragment
   !gamma is an exponential factor relating the ratio of collision kinetic energy to C to the number of fragments
   !realnfrag is the number of fragments produced by each collision (can be much less than 1)
   !Nfrag is the actual number of fragments per collision used in update of particle prroperties. It is rounded to the nearest integer
   !fragmass is the mass of each fragment
   !frag_ind is the index of the fragmenting particle
   !efactor is the term inside the exponential in Eq. 13 (separated here to reduce risk of typos)

   collnum = MIN(cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight)

   mn = cell_particles(i,j,k)%particles(n)%mass_water/REAL(cell_particles(i,j,k)%particles(n)%weight, KIND=8)
   mm = cell_particles(i,j,k)%particles(m)%mass_water/REAL(cell_particles(i,j,k)%particles(m)%weight, KIND=8)

   IF (cell_particles(i,j,k)%particles(n)%axis_a .gt. cell_particles(i,j,k)%particles(m)%axis_a) THEN
      j_int = n !Larger particle
      k_int = m !smaller
   ELSE
      j_int = m
      k_int = n
   ENDIF

   vs = cell_particles(i,j,k)%particles(k_int)%w_sedi
   vl = cell_particles(i,j,k)%particles(j_int)%w_sedi

   rimefrac_s = cell_particles(i,j,k)%particles(k_int)%rimed_mass/cell_particles(i,j,k)%particles(k_int)%mass_water
   rimefrac_l = cell_particles(i,j,k)%particles(j_int)%rimed_mass/cell_particles(i,j,k)%particles(j_int)%mass_water

   dd = 2.0_real64*cell_particles(i,j,k)%particles(k_int)%axis_a !Currently, this parameterization is only specified for planar crystals, not columnar ones
   deq = 2*(cell_particles(i,j,k)%particles(k_int)%axis_a**2 * cell_particles(i,j,k)%particles(k_int)%axis_c)**(1._real64/3._real64)
   alpha = pi*deq**2
   K0 = 0.5_real64*((mn*mm)/(mn+mm))*(vs - vl)**2 !Though we're mixing up m,n, and s and l, it doesn't matter in this equation

!-- Now, figure out which case of collision we need to simulate

   IF ((rimefrac_s .ge. 0.5_real64) .and. (rimefrac_l .ge. 0.5_real64) .and. (dd .lt. 5.0E-3_real64)) THEN !Collision between graupel (0.5mm to 0.5cm) and hail
      colldiam = MAX(dd, 5.0E-4_real64) !If dd is less than 0.5mm, set it to 0.5mm
      a0 = (3.78E4_real64)*(1._real64 + (0.0079_real64/(dd**1.5_real64)))
      T0 = -15._real64+273.16_real64
      !psi = 3.5E-3 !Psi is included in the Phillips et al. (2017) parameterization in an attempt to account for boosting of fragment number concentrations by sublimation.
      !However, Grzegorczyk et al. (2023) clearly showed that sublimation is not necessary for large fragment numbers, and do not use a psi factor in their parameterizations.
      psi = 1.0_real64
      C = (6.3E6_real64)*psi
      Am = a0/3._real64 + MAX(2._real64*a0/3._real64 - (a0/9._real64)*ABS(fields%tabs_lcm%values(i,j,k) - T0), 0._real64)
      gamma = 0.3_real64
      zeta = 1.0E-3_real64
      fragphi = 1.0_real64 !Aspect ratio of fragments
      Nmax = 100
      IF ((fields%tabs_LCM%values(i,j,k) .gt. 256.16_real64) .and. (fields%tabs_LCM%values(i,j,k) .lt. 260.16_real64)) THEN !Use Grzegorczyk et al. (2023) parameterization around -15C
         zeta = 0.0_real64
         C = 9.7E5_real64
         Am = 1.6E6_real64
         gamma = 0.55_real64
         x_rand     = randomu(parallel_state%parallel%rank+1)
         ierf_dummy = MIN( MAX( ERFI( 2.0_real64 * x_rand - 1.0_real64 ), -2.0_real64 ), 2.0_real64 )
         fragradius = 0.5E-6_real64*EXP(2.0_real64*SQRT(2.0_real64)*0.69_real64 * ierf_dummy + 4.86_real64) !Exponential fit parameters to Eq. 4 in Grzegorczyk et al. (2023) for graupel with dendrites
         fragphi = 0.7_real64
         Nmax = 500
      ENDIF
      frag_ind = k_int
   ELSEIF ((rimefrac_s .ge. 0.5_real64) .and. (rimefrac_l .ge. 0.5_real64) .and. (dd .ge. 5.0E-3_real64)) THEN !Collision between hail particles (>0.5 cm)
      a0 = 4.35E5_real64
      T0 = -15+273.16_real64
      C = 3.31E5_real64
      Am = a0/3._real64 + MAX(2._real64*a0/3._real64 - (a0/9._real64)*ABS(fields%tabs_lcm%values(i,j,k) - T0), 0._real64)
      gamma = 0.54_real64
      fragphi = 1.0_real64
      zeta = 1.0E-6_real64
      Nmax = 1000
      frag_ind = k_int
   ELSEIF ((rimefrac_s .lt. 0.5_real64) .and. (cell_particles(i,j,k)%particles(k_int)%density .le. 400)) THEN !Collision between dendrites and graupel/hail with smaller particle being the dendrite
      colldiam = MIN(MAX(dd, 5.0E-4_real64),5.0E-3_real64) !Force dd to be between 0.5mm and 0.5cm
      ! gamma = 0.5 - 0.25*rimefrac_s
      gamma = 0.78_real64
      !psi = 3.5E-3 !Psi is included in the Phillips et al. (2017) parameterization in an attempt to account for boosting of fragment number concentrations by sublimation.
      !However, Grzegorczyk et al. (2023) clearly showed that sublimation is not necessary for large fragment numbers, and do not use a psi factor in their parameterizations.
      psi = 1.0_real64
      ! C = (3.09E6)*psi
      C = 5.8E8_real64
      ! Am = (1.41E6)*(1.+100.*(rimefrac_s**2))*(1 + (3.98E-5)/(colldiam**1.5))
      Am = 5.0E6_real64
      ! zeta = 1.0E-3 !Not used by Grzegorczyk et al. (2023); size is instead parameterized with a lognormal distribution.
      x_rand     = randomu(parallel_state%parallel%rank+1)
      ierf_dummy = MIN( MAX( ERFI( 2.0_real64 * x_rand - 1.0_real64 ), -2.0_real64 ), 2.0_real64 )
      fragradius = 0.5E-6_real64*EXP(2.0_real64*SQRT(2.0_real64)*1.18_real64 * ierf_dummy + 6.38_real64) !Exponential fit parameters to Eq. 4 in Grzegorczyk et al. (2023) for graupel with dendrites
      fragphi = 0.5_real64 !Aspect ratio of fragments
      zeta = 0.0_real64
      Nmax = 500 !Hundreds of fragments were seen in Grzegorzyk et al. (2025)'s experiments, making a 100-fragment limit seem unrealistcally low
      frag_ind = k_int
   ELSEIF ((rimefrac_l .lt. 0.5_real64) .and. (cell_particles(i,j,k)%particles(j_int)%density .le. 400)) THEN !Collision between dendrites and graupel/hail with larger particle being the dendrite
      dd = 2.0_real64*cell_particles(i,j,k)%particles(j_int)%axis_a
      colldiam = MIN(MAX(dd, 5.0E-4_real64), 5.0E-3_real64)
      ! gamma = 0.5 - 0.25*rimefrac_l
      gamma = 0.78_real64
      ! psi = 3.5E-3
      psi = 1.0_real64
      ! C = (3.09E6)*psi
      C = 5.8E8_real64
      ! Am = (1.41E6)*(1.+100.*(rimefrac_l**2))*(1 + (3.98E-5)/(colldiam**1.5))
      Am = 5.0E6_real64
      ! zeta = 1.0E-3 !Not used by Grzegorczyk et al. (2025); size is instead parameterized with a lognormal distribution.
      x_rand     = randomu(parallel_state%parallel%rank+1)
      ierf_dummy = MIN( MAX( ERFI( 2.0_real64 * x_rand - 1.0_real64 ), -2.0_real64 ), 2.0_real64 )
      fragradius = 0.5E-6_real64*EXP(2.0_real64*SQRT(2.0_real64)*1.18_real64 * ierf_dummy + 6.38_real64) !Exponential fit parameters to Eq. 4 in Grzegorczyk et al. (2023) for graupel with dendrites
      fragphi = 0.5_real64 !Aspect ratio of fragments
      zeta = 0.0_real64
      Nmax = 500
      frag_ind = j_int
   ELSEIF ((rimefrac_s .lt. 0.5_real64) .and. (cell_particles(i,j,k)%particles(k_int)%density .ge. 400)) THEN !Collision between plates and graupel/hail with the smaller particle being the plate
      colldiam = MIN(MAX(dd, 5.0E-4_real64), 5.0E-3_real64)
      gamma = 0.50_real64 - 0.25_real64*rimefrac_s
      ! psi = 3.5E-3
      psi = 1.0_real64
      C = (7.08E6_real64)*psi
      Am = (1.58E7_real64)*(1.0_real64 + 100._real64*(rimefrac_s**2))*(1.0_real64 + (1.33E-4_real64)/(dd**1.5_real64))
      fragphi = 1.0_real64
      zeta = 1.0E-3_real64
      Nmax = 100
      frag_ind = k_int
   ELSEIF ((rimefrac_l .lt. 0.5_real64) .and. (cell_particles(i,j,k)%particles(j_int)%density .ge. 400)) THEN !Collision between plates and graupel/hail with the larger particle being the plate
      dd = cell_particles(i,j,k)%particles(j_int)%axis_a
      gamma = 0.50_real64 - 0.25_real64*rimefrac_l
      ! psi = 3.5E-3
      psi = 1.0_real64
      C = (7.08E6_real64)*psi
      Am = (1.58E7_real64)*(1.0_real64 + 100._real64*(rimefrac_l**2))*(1.0_real64 + (1.33E-4_real64)/(dd**1.5_real64))
      fragphi = 1.0_real64
      zeta = 1.0E-3_real64
      Nmax = 100
      frag_ind = j_int
   ENDIF

   efactor = (C*K0/(alpha*Am))**gamma
   realnfrag = MIN(alpha*Am*(1.0_real64 - EXP(-1*efactor)), REAL(Nmax, KIND=8))

   Nfrag = FLOOR(realnfrag)
   x_rand = randomu(parallel_state%parallel%rank+1)
   IF (x_rand .lt. (realnfrag - Nfrag)) Nfrag = Nfrag + 1

   IF (Nfrag .gt. 0) THEN !Only do particle updates if we actually produced fragments from the collision. Otherwise, treat it as though the particles "bounced off" each other

!-- Now, try to assign the fragments to an existing ice particle within the gridbox, similar to our approach with liquid droplet collisional breakup
      oldaaxis = cell_particles(i,j,k)%particles(frag_ind)%axis_a !Old a-axis length of the fragile crystal
      oldcaxis = cell_particles(i,j,k)%particles(frag_ind)%axis_c !Old c-axis length of the fragile crystal
      oldvolume = 4._real64/3._real64 * pi * oldaaxis**2*oldcaxis !Old per-crystal volume of the fragile crystal
      oldmass = cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight !Old per-crystal mass of the fragile crystal
      oldrho = cell_particles(i,j,k)%particles(frag_ind)%density !Old effective density of the fragile crystal
      oldrime = cell_particles(i,j,k)%particles(frag_ind)%rimed_mass/cell_particles(i,j,k)%particles(frag_ind)%weight !Old per-crystal rime mass of the fragile crystal

      IF (fragphi .lt. 0.9_real64) THEN !Check whether we're using Grzegorczyk et al. (2023)'s parameterization with a lognormal size distribution
         fragmass = rho_ice * 4.0_real64/3.0_real64 * pi * fragradius**3 * fragphi
         !Now, need to make sure that we're not making fragments which have more mass than the initial ice crystal!
         DO WHILE(Nfrag*fragmass .gt. oldmass)
            counter = counter+1
            newmass = fragmass*(0.9_real64**counter)
            fragradius = fragradius*(newmass/fragmass)**(1._real64/3._real64)
            fragmass = newmass
         END DO
      ELSE
         fragmass = zeta * cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight !Mass per fragment
         !Figure out what to do with particle aspect ratio, caxis, axis. My first instinct would be to say that each fragment, being a spike, should be somewhat columnar.
         !But for now, let's do isormophic for simplicity (revisit this with some better data on typical shapes of fragments - 14.10.2025)
         fragradius = (fragmass * 3._real64/(4._real64 * pi * rho_ice))**(1._real64/3._real64) !Assume fragments are solid ice
      ENDIF
      fragrime = oldrime * (fragmass/oldmass) !Mass of rime per fragment

      remmass = oldmass - fragmass*Nfrag !Per-crystal mass of remnant fragile crystals (those which have been impacted)
      remvolume = oldvolume - Nfrag*4._real64/3._real64*pi*(fragradius**3 * fragphi) !Per-crystal volume of remnant fragile crystals (those which have been impacted)
      remrho = remmass/remvolume !Effective density of remnant fragile crystals (those which have been impacted)
      remrime = oldrime - fragrime*Nfrag !Per-crystal rime mass of remnant fragile crystals (those which have been impacted)

      MinN = -1
      Mindiff = ABS(fragmass - cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight)
      DO p = 1, cell_particles(i,j,k)%count
         IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - fragmass) .lt. Mindiff) .and. ((cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight)/fragmass .le. 2.0_real64) .and. &
         ((cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight)/fragmass .ge. 0.5_real64) .and. (cell_particles(i,j,k)%particles(p)%particle_type .lt. 0)) THEN
            MinN = p
            Mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - fragmass)
         ENDIF
      END DO

      IF (MinN .gt. 0) THEN !Successfully assigned fragments to another particle in the gridbox
         !Adjust aspect ratio based on volume-weighted aspect ratios of pre-existing ice crystal and new fragments
         phi = cell_particles(i,j,k)%particles(MinN)%axis_c/cell_particles(i,j,k)%particles(MinN)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + fragphi**2*fragradius**3*Nfrag*collnum)/((cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + fragphi*fragradius**3*Nfrag*collnum)
         !fragradius**3*fragphi is the fragment's volume; the additional factor of fragphi in the numerator is to weight the fragment's aspect ratio by the volume
         cell_particles(i,j,k)%particles(MinN)%density = (cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%mass_water + rho_ice*fragmass*Nfrag*collnum)/(cell_particles(i,j,k)%particles(MinN)%mass_water+fragmass*Nfrag*collnum)
         cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + fragmass*Nfrag*collnum
         cell_particles(i,j,k)%particles(MinN)%weight = cell_particles(i,j,k)%particles(MinN)%weight + Nfrag*collnum
         cell_particles(i,j,k)%particles(MinN)%axis_c = (3._real64*cell_particles(i,j,k)%particles(MinN)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c/phi
         cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + fragrime*Nfrag*collnum
         !Now, update properties of the old fragile crystal

         cell_particles(i,j,k)%particles(frag_ind)%mass_water = MAX(cell_particles(i,j,k)%particles(frag_ind)%mass_water - fragmass*Nfrag*collnum, 4.0_real64/3.0_real64*pi*rho_ice*(0.1E-6_real64)**3)

         newrho = (oldrho*oldmass*(cell_particles(i,j,k)%particles(frag_ind)%weight - collnum) + remrho*remmass*collnum)/(cell_particles(i,j,k)%particles(frag_ind)%mass_water)
         cell_particles(i,j,k)%particles(frag_ind)%density = newrho
         newmass = cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight
         phi = oldcaxis/oldaaxis
         cell_particles(i,j,k)%particles(frag_ind)%axis_c = (3._real64*newmass*phi**2/(4._real64*pi*newrho))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(frag_ind)%axis_a = cell_particles(i,j,k)%particles(frag_ind)%axis_c/phi
         cell_particles(i,j,k)%particles(frag_ind)%rimed_mass = oldrime*(cell_particles(i,j,k)%particles(frag_ind)%weight - collnum) + remrime*collnum
         cell_particles(i,j,k)%particles(frag_ind)%weight = cell_particles(i,j,k)%particles(frag_ind)%weight
         !Keep ice crystal aspect ratio the same. Revisit this assumption - should they be preferentially removed from the major axis? -B.Ascher 14.10.2025

         !Leave aerosol mass, IN surface area, temperature, specific humidity unchanged. Don't really need to worry about velocity, since it'll be updated in the next timestep anyway
      ELSE !If unsuccessful, treat the fragments as remaining with the shattered particle
         phi = oldcaxis/oldaaxis
         phi = (phi*oldvolume*(cell_particles(i,j,k)%particles(frag_ind)%weight-collnum) + phi*remvolume*collnum+ 1.0_real64*4._real64/3._real64*pi*fragradius**3*Nfrag*collnum)/(oldvolume*(cell_particles(i,j,k)%particles(frag_ind)%weight-collnum) + remvolume*collnum + 4._real64/3._real64*pi*fragradius**3*Nfrag*collnum)
         cell_particles(i,j,k)%particles(frag_ind)%density = (oldrho*oldmass*(cell_particles(i,j,k)%particles(frag_ind)%weight - collnum) + remrho*remmass*collnum + rho_ice*Nfrag*fragmass*collnum)/(oldmass*(cell_particles(i,j,k)%particles(frag_ind)%weight - collnum) + remmass*collnum + fragmass*Nfrag*collnum)
         newrho = cell_particles(i,j,k)%particles(frag_ind)%density
         cell_particles(i,j,k)%particles(frag_ind)%weight = cell_particles(i,j,k)%particles(frag_ind)%weight + Nfrag*collnum
         newmass = cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight
         cell_particles(i,j,k)%particles(frag_ind)%axis_c = (3._real64*newmass*phi**2/(4._real64*pi*newrho))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(frag_ind)%axis_a = cell_particles(i,j,k)%particles(frag_ind)%axis_c/phi
      ENDIF
      fields%icebreak_number%values(i,j,k) = fields%icebreak_number%values(i,j,k) + collnum*Nfrag
      fields%icebrk_prof%values(1,1,k) = fields%icebrk_prof%values(1,1,k) + collnum*Nfrag

   ENDIF

 END SUBROUTINE update_icebreak_phillips

 SUBROUTINE update_icebreak_sullivan(n,m,i,j,k)
   USE iso_fortran_env, ONLY: real64
   USE lcm_particle_state, ONLY: cell_particles, &
                                t_frz => ice_freezing_temperature
   USE lcm_config_state, ONLY: config_state
   USE lcm_parallel_state, ONLY: parallel_state
   USE lcm_parameters, ONLY: pi, rho_ice

   IMPLICIT NONE

   INTEGER, INTENT(IN) :: i,j,k,n,m
   INTEGER(KIND=8)     :: j_int, k_int, MinN, p, frag_ind, collnum
   INTEGER             :: intype
   REAL(real64)                :: xn, xm, rimefrac_s, rimefrac_l
   REAL(real64)                   mindiff, fragradius, phi,              &
                          oldaaxis, oldcaxis, oldmass, oldvolume, &
                          oldrho, newaaxis, newcaxis, newmass,    &
                          newvolume, newrho, oldrime, newrime,    &
                          oldaeromass, fragmass, fragrime, nfrag, &
                          dfragile, sfc_in
   REAL(real64), PARAMETER :: d0 = 0.02_real64, Tmin = 252 !D0 from eq. B14 in Sotiropoulou et al. (2021), Tmin from Table 1 in Sullivan et al. (2018)
   REAL(real64), DIMENSION(4)  :: oldaeroports, oldins

   collnum = MIN(cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight)

   xn = cell_particles(i,j,k)%particles(n)%mass_water/cell_particles(i,j,k)%particles(n)%weight
   xm = cell_particles(i,j,k)%particles(m)%mass_water/cell_particles(i,j,k)%particles(n)%weight

   IF (cell_particles(i,j,k)%particles(n)%axis_a .gt. cell_particles(i,j,k)%particles(m)%axis_a) THEN
      j_int = n !Larger particle
      k_int = m !smaller
   ELSE
      j_int = m
      k_int = n
   ENDIF

   rimefrac_s = cell_particles(i,j,k)%particles(k_int)%rimed_mass/cell_particles(i,j,k)%particles(k_int)%mass_water
   rimefrac_l = cell_particles(i,j,k)%particles(j_int)%rimed_mass/cell_particles(i,j,k)%particles(j_int)%mass_water

!-- Though not specified in Sullivan et al. (2018), we'll assign fragility the same way as in Phillips et al. (2018) - the 'unrimed' particle, or the smaller particle if both are heavily rimed
!-- Calculate number of fragments produced by ice-ice collisions, following the parameterization of Sullivan et al. (2018) modified by Sotiropoulou et al. (2021)

   IF ((rimefrac_s .ge. 0.5_real64) .and. (rimefrac_l .le. 0.5_real64)) THEN
      frag_ind = j_int
   ELSE
      frag_ind = k_int
   ENDIF
   dfragile = MAX(cell_particles(i,j,k)%particles(frag_ind)%axis_a, cell_particles(i,j,k)%particles(frag_ind)%axis_c) * 2.0_real64
   Nfrag = 280 * (MAX(fields%tabs_LCM%values(i,j,k), Tmin) - Tmin)**(1.2_real64)*EXP((-1*(MAX(fields%tabs_LCM%values(i,j,k), Tmin)-Tmin)/5._real64)) * dfragile / d0 !Temperature-dependent fragment number, with no fragmentation below 252 K.

   !In Sullivan et al. (2018), there is no information about the size of fragments produced by the breakups. Therefore, assume here that the fragile ice crystal completely fragments
!-- The coefficient in front would normally be 280, as in Sullivan et al. (2018), but Sotiropoulou et al. (2021) found that the parameterization is more accurate when scaled by particle size.

   fragmass = 1._real64/Nfrag * cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight
   fragradius = (3._real64 * fragmass / (4._real64 * pi * rho_ice))**(1._real64/3._real64)

   oldaaxis = cell_particles(i,j,k)%particles(frag_ind)%axis_a !Old a-axis length of the fragile crystal
   oldcaxis = cell_particles(i,j,k)%particles(frag_ind)%axis_c !Old c-axis length of the fragile crystal
   oldvolume = 4._real64/3._real64 * pi * oldaaxis**2*oldcaxis !Old per-crystal volume of the fragile crystal
   oldmass = cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight !Old per-crystal mass of the fragile crystal
   oldrho = cell_particles(i,j,k)%particles(frag_ind)%density !Old effective density of the fragile crystal
   oldrime = cell_particles(i,j,k)%particles(frag_ind)%rimed_mass/cell_particles(i,j,k)%particles(frag_ind)%weight !Old per-crystal rime mass of the fragile crystal
   oldaeroports = cell_particles(i,j,k)%particles(frag_ind)%aerosol_portions
   oldaeromass = cell_particles(i,j,k)%particles(frag_ind)%mass_aero / cell_particles(i,j,k)%particles(frag_ind)%weight
   oldins = cell_particles(i,j,k)%particles(frag_ind)%in_surface_area / cell_particles(i,j,k)%particles(frag_ind)%weight

   MinN = -1
   Mindiff = ABS(fragmass - cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight)
   DO p = 1, cell_particles(i,j,k)%count
      IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - fragmass) .lt. Mindiff) .and. ((cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight)/fragmass .le. 2.0_real64) .and. &
      ((cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight)/fragmass .ge. 0.5_real64) .and. (cell_particles(i,j,k)%particles(p)%particle_type .lt. 0)) THEN
         MinN = p
         Mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - fragmass)
      ENDIF
   END DO

   IF ((MinN .gt. 0) .and. (cell_particles(i,j,k)%particles(frag_ind)%weight .gt. collnum)) THEN !Successfully assigned fragments to another particle in the gridbox. Only do this if there are unfragmented superparticles left

      !Adjust aspect ratio based on volume-weighted aspect ratios of pre-existing ice crystal and new fragments
      !Note: Here, we can just use "oldmass", "oldrime", rather than "Nfrag*fragmass" like in the Phillips parameterization, because we assume the crystal completely fragments into equally-sized pieces
      phi = cell_particles(i,j,k)%particles(MinN)%axis_c/cell_particles(i,j,k)%particles(MinN)%axis_a
      phi = (phi*(cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*fragradius**3*Nfrag*collnum)/((cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + fragradius**3*Nfrag*collnum)
      cell_particles(i,j,k)%particles(MinN)%density = (cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%mass_water + rho_ice*oldmass*collnum)/(cell_particles(i,j,k)%particles(MinN)%mass_water+oldmass*collnum)
      cell_particles(i,j,k)%particles(MinN)%aerosol_portions = (cell_particles(i,j,k)%particles(MinN)%aerosol_portions*cell_particles(i,j,k)%particles(MinN)%mass_aero + oldaeroports*oldaeromass*collnum)/(cell_particles(i,j,k)%particles(MinN)%mass_aero + oldaeromass*collnum)
      cell_particles(i,j,k)%particles(MinN)%mass_aero = cell_particles(i,j,k)%particles(MinN)%mass_aero + oldaeromass*collnum
      cell_particles(i,j,k)%particles(MinN)%in_surface_area = cell_particles(i,j,k)%particles(MinN)%in_surface_area + oldins * collnum
      cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + oldmass*collnum
      cell_particles(i,j,k)%particles(MinN)%weight = cell_particles(i,j,k)%particles(MinN)%weight + FLOOR(Nfrag*collnum, KIND=8)
      cell_particles(i,j,k)%particles(MinN)%axis_c = (3._real64*cell_particles(i,j,k)%particles(MinN)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%weight))**(1._real64/3._real64)
      cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c/phi
      cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + oldrime*collnum
      IF (.not. config_state%flag_escapein .and. (SUM(cell_particles(i,j,k)%particles(MinN)%in_surface_area) .gt. 0.0_real64)) THEN
         cell_particles(i,j,k)%particles(MinN)%particle_type = -2
         DO intype = 1,4
            sfc_in = cell_particles(i,j,k)%particles(MinN)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(MinN)%weight, KIND=real64)
            cell_particles(i,j,k)%particles(MinN)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(MinN)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
         END DO
      ELSEIF (config_state%flag_escapein .eqv. .TRUE. .and. (SUM(cell_particles(i,j,k)%particles(MinN)%in_surface_area) .gt. 0.0_real64)) THEN
         cell_particles(i,j,k)%particles(MinN)%particle_type = -2
         cell_particles(i,j,k)%particles(MinN)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(MinN)%freezing_temperature, cell_particles(i,j,k)%particles(frag_ind)%freezing_temperature)
      ENDIF


      !Now, update properties of unfragmented fragile crystals
      cell_particles(i,j,k)%particles(frag_ind)%mass_aero = cell_particles(i,j,k)%particles(frag_ind)%mass_aero - oldaeromass*collnum
      cell_particles(i,j,k)%particles(frag_ind)%in_surface_area = cell_particles(i,j,k)%particles(frag_ind)%in_surface_area - oldins*collnum
      cell_particles(i,j,k)%particles(frag_ind)%rimed_mass = cell_particles(i,j,k)%particles(frag_ind)%rimed_mass - oldrime*collnum
      cell_particles(i,j,k)%particles(frag_ind)%mass_water = cell_particles(i,j,k)%particles(frag_ind)%mass_water - oldmass*collnum
      cell_particles(i,j,k)%particles(frag_ind)%weight = cell_particles(i,j,k)%particles(frag_ind)%weight - collnum
   ELSE !Either no similar particle successfully found in gridbox, or the more fragile particle is also less numerous (all particles fragment)
      phi = oldcaxis/oldaaxis
      cell_particles(i,j,k)%particles(frag_ind)%weight = cell_particles(i,j,k)%particles(frag_ind)%weight + FLOOR(Nfrag*collnum, KIND=8)
      newmass = cell_particles(i,j,k)%particles(frag_ind)%mass_water/cell_particles(i,j,k)%particles(frag_ind)%weight
      cell_particles(i,j,k)%particles(frag_ind)%axis_c = (3._real64*newmass*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(n)%density))**(1._real64/3._real64)
      cell_particles(i,j,k)%particles(frag_ind)%axis_a = cell_particles(i,j,k)%particles(frag_ind)%axis_c/phi
   ENDIF

   fields%icebreak_number%values(i,j,k) = fields%icebreak_number%values(i,j,k) + INT(collnum*Nfrag, KIND=8)
   fields%icebrk_prof%values(1,1,k) = fields%icebrk_prof%values(1,1,k) + INT(collnum*Nfrag, KIND=8)

END SUBROUTINE update_icebreak_sullivan

 SUBROUTINE update_aggregation(n,m,i,j,k)

    USE iso_fortran_env, ONLY: real64
    USE lcm_particle_state, ONLY: cell_particles, t_frz => ice_freezing_temperature
    USE lcm_config_state, ONLY: config_state
    USE lcm_parallel_state, ONLY: parallel_state
    USE lcm_parameters, ONLY: pi, rho_ice

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: n, m, i, j, k
    INTEGER             :: j_int, k_int, intype

    REAL(real64) :: rho_apparent, rho_max, rho_min, V_j, V_k, V_max, x_j, &
            x_k, xrm, xrn, aaxis, caxis, xn, xm, xsn, xsm, sfc_in
    REAL(real64), DIMENSION(4) :: xim, xin

    REAL(real64), PARAMETER :: rho_crit = 10.0_real64 ! in kg/m3, critical ice density
!
!-- Check for the larger ice crystal such that j > k
    IF ( MAX(cell_particles(i,j,k)%particles(n)%axis_a,cell_particles(i,j,k)%particles(n)%axis_c) .GT. &
         MAX(cell_particles(i,j,k)%particles(m)%axis_a,cell_particles(i,j,k)%particles(m)%axis_c) )  THEN
       j_int = n !larger
       k_int = m !smaller
    ELSE
       j_int = m !larger
       k_int = n !smaller
    ENDIF
    x_j = cell_particles(i,j,k)%particles(j_int)%mass_water / cell_particles(i,j,k)%particles(j_int)%weight
    x_k = cell_particles(i,j,k)%particles(k_int)%mass_water / cell_particles(i,j,k)%particles(k_int)%weight
!
!-- Volumina of particles (before (26) in Shima et al. (2020))
    V_j = 4.0_real64 / 3.0_real64 * pi * cell_particles(i,j,k)%particles(j_int)%axis_a**2 * cell_particles(i,j,k)%particles(j_int)%axis_c
    V_k = 4.0_real64 / 3.0_real64 * pi * cell_particles(i,j,k)%particles(k_int)%axis_a**2 * cell_particles(i,j,k)%particles(k_int)%axis_c
!
!-- Estimate maximum density of aggregate
    rho_max  = ( x_j + x_k ) / ( V_j + V_k )
!
!-- Update axes for plates (c < a) first, then columns (c > a). It is assumed
!-- that the maximum dimension will be preserved during aggregation.
    IF ( cell_particles(i,j,k)%particles(j_int)%axis_c / cell_particles(i,j,k)%particles(j_int)%axis_a .LE. 1.0_real64 )  THEN
!
!--    Maximum volume of aggregate
       V_max = 4.0_real64 / 3.0_real64 * pi * cell_particles(i,j,k)%particles(j_int)%axis_a**2 * &
               ( cell_particles(i,j,k)%particles(j_int)%axis_c + MIN( cell_particles(i,j,k)%particles(k_int)%axis_a, cell_particles(i,j,k)%particles(k_int)%axis_c ) )
!
!--    Minimum density of aggregate, (61) in Shima et al. (2020)
       rho_min = ( x_j + x_k ) / V_max
!
!--    New apparent density of aggregate, (62) in Shima et al. (2020)
       rho_apparent = ( ( rho_ice - rho_max ) * rho_max + &
                        ( rho_max - rho_crit ) * rho_min  &
                      ) / ( rho_ice - rho_crit )
!
!--    A-axis of aggregate (kept)
       aaxis = cell_particles(i,j,k)%particles(j_int)%axis_a
!
!--    C-axis of aggregate, (63) in Shima et al. (2020)
       caxis = ( x_j + x_k ) / ( 4.0_real64 / 3.0_real64 * pi * rho_apparent * aaxis**2 )

    ELSE !column
!
!--    Maximum volume of aggregate
       V_max = 4.0_real64 / 3.0_real64 * pi * cell_particles(i,j,k)%particles(j_int)%axis_c * &
               ( cell_particles(i,j,k)%particles(j_int)%axis_a + MIN( cell_particles(i,j,k)%particles(k_int)%axis_a, cell_particles(i,j,k)%particles(k_int)%axis_c ) ) * &
               MAX( cell_particles(i,j,k)%particles(j_int)%axis_a, cell_particles(i,j,k)%particles(k_int)%axis_a, cell_particles(i,j,k)%particles(k_int)%axis_c )
!
!--    Minimum density of aggregate, (61) in Shima et al. (2020)
       rho_min = ( x_j + x_k ) / V_max
!
!--    New apparent density if aggregate, (62) in Shima et al. (2020)
       rho_apparent = ( ( rho_ice - rho_max ) * rho_max + &
                        ( rho_max - rho_crit ) * rho_min  &
                      ) / ( rho_ice - rho_crit )
!
!--    C-axis of aggregate (kept)
       caxis = cell_particles(i,j,k)%particles(j_int)%axis_c
!
!--    A-axis of aggregate, (70) in Shima et al. (2020)
       aaxis = SQRT( ( x_j + x_k ) / ( 4.0_real64 / 3.0_real64 * pi * rho_apparent * caxis ) )

    ENDIF
!
!-- Compute mass of superdroplets n and m
    xn = cell_particles(i,j,k)%particles(n)%mass_water / cell_particles(i,j,k)%particles(n)%weight
    xm = cell_particles(i,j,k)%particles(m)%mass_water / cell_particles(i,j,k)%particles(m)%weight
!
!-- Compute aerosol mass of superdroplet n and m
    xsn = cell_particles(i,j,k)%particles(n)%mass_aero / cell_particles(i,j,k)%particles(n)%weight
    xsm = cell_particles(i,j,k)%particles(m)%mass_aero / cell_particles(i,j,k)%particles(m)%weight
!
!-- Compute IN surface area of superdroplets n and m
    xin = cell_particles(i,j,k)%particles(n)%in_surface_area / cell_particles(i,j,k)%particles(n)%weight
    xim = cell_particles(i,j,k)%particles(m)%in_surface_area / cell_particles(i,j,k)%particles(m)%weight
!
!-- Compute rimed water mass of superdroplet n and m
    xrn = cell_particles(i,j,k)%particles(n)%rimed_mass / cell_particles(i,j,k)%particles(n)%weight
    xrm = cell_particles(i,j,k)%particles(m)%rimed_mass / cell_particles(i,j,k)%particles(m)%weight
!
!-- Each droplet of the super-droplet with the smaller weighting
!-- factor collects one droplet of the super-droplet with the larger
!-- weighting factor
    IF ( cell_particles(i,j,k)%particles(n)%weight .LT. cell_particles(i,j,k)%particles(m)%weight )  THEN

       cell_particles(i,j,k)%particles(n)%mass_water  = REAL( cell_particles(i,j,k)%particles(n)%mass_water + cell_particles(i,j,k)%particles(n)%weight * xm, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%mass_water  = REAL( cell_particles(i,j,k)%particles(m)%mass_water - cell_particles(i,j,k)%particles(n)%weight * xm, KIND=real64 )

       cell_particles(i,j,k)%particles(n)%mass_aero  = REAL( cell_particles(i,j,k)%particles(n)%mass_aero + cell_particles(i,j,k)%particles(n)%weight * xsm, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%mass_aero  = REAL( cell_particles(i,j,k)%particles(m)%mass_aero - cell_particles(i,j,k)%particles(n)%weight * xsm, KIND=real64 )

       cell_particles(i,j,k)%particles(n)%in_surface_area = &
       REAL( cell_particles(i,j,k)%particles(n)%in_surface_area + cell_particles(i,j,k)%particles(n)%weight * xim, KIND=real64)
       cell_particles(i,j,k)%particles(m)%in_surface_area  = &
       REAL( cell_particles(i,j,k)%particles(m)%in_surface_area - cell_particles(i,j,k)%particles(n)%weight * xim, KIND=real64)

       cell_particles(i,j,k)%particles(m)%weight = cell_particles(i,j,k)%particles(m)%weight - cell_particles(i,j,k)%particles(n)%weight
      !
      !--    If true, particle n has or will get IN due to this interaction
      IF (cell_particles(i,j,k)%particles(m)%particle_type .EQ. -2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         cell_particles(i,j,k)%particles(n)%particle_type = -2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         IF (.not. config_state%flag_escapein) THEN
            DO intype = 1,4
               sfc_in = cell_particles(i,j,k)%particles(n)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
               cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
            END DO
         ELSE
            cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, cell_particles(i,j,k)%particles(m)%freezing_temperature)
         ENDIF
      ENDIF
!
!--    Update of monomer number
       cell_particles(i,j,k)%particles(n)%n_monomer = cell_particles(i,j,k)%particles(n)%n_monomer + cell_particles(i,j,k)%particles(m)%n_monomer
!
!--    Update of rimed water mass
       cell_particles(i,j,k)%particles(n)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(n)%rimed_mass + cell_particles(i,j,k)%particles(n)%weight * xrm, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(m)%rimed_mass - cell_particles(i,j,k)%particles(n)%weight * xrm, KIND=real64 )
!
!--    Update of axes and densities
       cell_particles(i,j,k)%particles(n)%density  = REAL( rho_apparent, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%axis_a  = REAL( aaxis, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%axis_c  = REAL( caxis, KIND=real64 )
!
!--    Aggregation profile
       IF ( cell_particles(i,j,k)%particles(n)%n_monomer .GT. 10 )  THEN ! new aggregate is snow ( number monomers > 10 )
          IF ( cell_particles(i,j,k)%particles(n)%n_monomer - cell_particles(i,j,k)%particles(m)%n_monomer .LE. 10  .AND.  cell_particles(i,j,k)%particles(m)%n_monomer .LE. 10 )  THEN ! n and m were ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + ( xm + xn ) * cell_particles(i,j,k)%particles(n)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + (xm + xn) * cell_particles(i,j,k)%particles(n)%weight
          ENDIF
          IF ( cell_particles(i,j,k)%particles(m)%n_monomer .LE. 10 )  THEN ! m was ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + xm * cell_particles(i,j,k)%particles(n)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + xm * cell_particles(i,j,k)%particles(n)%weight
          ENDIF
          IF ( cell_particles(i,j,k)%particles(n)%n_monomer - cell_particles(i,j,k)%particles(m)%n_monomer .LE. 10 )  THEN ! n was ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + xn * cell_particles(i,j,k)%particles(n)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + xn * cell_particles(i,j,k)%particles(n)%weight
          ENDIF
       ENDIF

    ELSEIF ( cell_particles(i,j,k)%particles(m)%weight .LT. cell_particles(i,j,k)%particles(n)%weight )  THEN

       cell_particles(i,j,k)%particles(m)%mass_water = REAL( cell_particles(i,j,k)%particles(m)%mass_water + cell_particles(i,j,k)%particles(m)%weight * xn, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%mass_water = REAL( cell_particles(i,j,k)%particles(n)%mass_water - cell_particles(i,j,k)%particles(m)%weight * xn, KIND=real64 )

       cell_particles(i,j,k)%particles(m)%mass_aero = REAL( cell_particles(i,j,k)%particles(m)%mass_aero + cell_particles(i,j,k)%particles(m)%weight * xsn, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%mass_aero = REAL( cell_particles(i,j,k)%particles(n)%mass_aero - cell_particles(i,j,k)%particles(m)%weight * xsn, KIND=real64 )

       cell_particles(i,j,k)%particles(m)%in_surface_area = &
       REAL (cell_particles(i,j,k)%particles(m)%in_surface_area + cell_particles(i,j,k)%particles(m)%weight * xin, KIND=real64)
       cell_particles(i,j,k)%particles(n)%in_surface_area = &
       REAL (cell_particles(i,j,k)%particles(n)%in_surface_area - cell_particles(i,j,k)%particles(m)%weight * xin, KIND=real64)

       cell_particles(i,j,k)%particles(n)%weight = cell_particles(i,j,k)%particles(n)%weight - cell_particles(i,j,k)%particles(m)%weight
      !
      !--    If true, particle m has or will get IN due to this interaction
      IF (cell_particles(i,j,k)%particles(n)%particle_type .EQ. -2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         cell_particles(i,j,k)%particles(m)%particle_type = -2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         IF (.not. config_state%flag_escapein) THEN
            DO intype = 1,4
               sfc_in = cell_particles(i,j,k)%particles(m)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(m)%weight, KIND=real64)
               cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
            END DO
         ELSE
            cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, cell_particles(i,j,k)%particles(n)%freezing_temperature)
         ENDIF
      ENDIF
!
!--    Update of monomer number
       cell_particles(i,j,k)%particles(m)%n_monomer = cell_particles(i,j,k)%particles(m)%n_monomer + cell_particles(i,j,k)%particles(n)%n_monomer
!
!--    Update of rimed water mass
       cell_particles(i,j,k)%particles(m)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(m)%rimed_mass + cell_particles(i,j,k)%particles(m)%weight * xrn, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(n)%rimed_mass - cell_particles(i,j,k)%particles(m)%weight * xrn, KIND=real64 )
!
!--    Update of axes and densities
       cell_particles(i,j,k)%particles(m)%density  = REAL( rho_apparent, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%axis_a  = REAL( aaxis, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%axis_c  = REAL( caxis, KIND=real64 )
!
!--    Aggregation profile
       IF ( cell_particles(i,j,k)%particles(m)%n_monomer .GT. 10 )  THEN ! new aggregate is snow ( number monomers > 10 )
          IF ( cell_particles(i,j,k)%particles(m)%n_monomer - cell_particles(i,j,k)%particles(n)%n_monomer .LE. 10  .AND.  cell_particles(i,j,k)%particles(n)%n_monomer .LE. 10 )  THEN ! n and m were ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + ( xm + xn ) * cell_particles(i,j,k)%particles(m)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + ( xm + xn ) * cell_particles(i,j,k)%particles(m)%weight
          ENDIF
          IF ( cell_particles(i,j,k)%particles(n)%n_monomer .LE. 10 )  THEN ! n was ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + xn * cell_particles(i,j,k)%particles(m)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + xn * cell_particles(i,j,k)%particles(m)%weight
          ENDIF
          IF ( cell_particles(i,j,k)%particles(m)%n_monomer - cell_particles(i,j,k)%particles(n)%n_monomer .LE. 10 )  THEN ! m was ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + xm * cell_particles(i,j,k)%particles(m)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + xm * cell_particles(i,j,k)%particles(m)%weight
          ENDIF
       ENDIF
!
!-- If the weighting factors are equal or the droplets of the same superdroplet collide,
!-- the resultant droplet and aerosol mass is distributed evenly on the two interacting
!-- computational particles.
    ELSEIF ( cell_particles(i,j,k)%particles(n)%weight .EQ. cell_particles(i,j,k)%particles(m)%weight )  THEN

       cell_particles(i,j,k)%particles(n)%weight = FLOOR( cell_particles(i,j,k)%particles(n)%weight / 2.0_real64, KIND=8 )
       cell_particles(i,j,k)%particles(m)%weight = cell_particles(i,j,k)%particles(m)%weight - cell_particles(i,j,k)%particles(n)%weight

       cell_particles(i,j,k)%particles(n)%mass_water = REAL(( xn + xm ) * cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
       cell_particles(i,j,k)%particles(m)%mass_water = REAL(( xn + xm ) * cell_particles(i,j,k)%particles(m)%weight, KIND=real64)

       cell_particles(i,j,k)%particles(n)%mass_aero = REAL(( xsn + xsm ) * cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
       cell_particles(i,j,k)%particles(m)%mass_aero = REAL(( xsn + xsm ) * cell_particles(i,j,k)%particles(m)%weight, KIND=real64)

       cell_particles(i,j,k)%particles(n)%in_surface_area = REAL((xin + xim) * cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
       cell_particles(i,j,k)%particles(m)%in_surface_area = REAL((xin + xim) * cell_particles(i,j,k)%particles(m)%weight, KIND=real64)
      !
      !--    If true, particle n and m will get IN due to this interaction
      IF ( cell_particles(i,j,k)%particles(n)%particle_type .EQ. -2  .OR.  cell_particles(i,j,k)%particles(m)%particle_type .EQ. -2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         cell_particles(i,j,k)%particles(n)%particle_type = -2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         cell_particles(i,j,k)%particles(m)%particle_type = -2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         IF (.not. config_state%flag_escapein) THEN
            DO intype = 1,4
               sfc_in = cell_particles(i,j,k)%particles(n)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
               cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
               cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
            ENDDO
         ELSE
            cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, cell_particles(i,j,k)%particles(m)%freezing_temperature)
            cell_particles(i,j,k)%particles(m)%freezing_temperature = cell_particles(i,j,k)%particles(n)%freezing_temperature
         ENDIF
      ENDIF
!
!--    Aggregation profile (calculation needs to be placed here because of changes in n and m particle)
       IF ( cell_particles(i,j,k)%particles(n)%n_monomer + cell_particles(i,j,k)%particles(m)%n_monomer .GT. 10 )  THEN ! new aggregate is snow ( number monomers > 10 )
          IF ( cell_particles(i,j,k)%particles(m)%n_monomer .LE. 10  .AND.  cell_particles(i,j,k)%particles(n)%n_monomer .LE. 10 )  THEN ! n and m were ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + ( xm + xn ) * cell_particles(i,j,k)%particles(m)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + ( xm + xn ) * cell_particles(i,j,k)%particles(m)%weight
          ENDIF
          IF ( cell_particles(i,j,k)%particles(n)%n_monomer .LE. 10  .AND.  cell_particles(i,j,k)%particles(m)%n_monomer .GT. 10 )  THEN ! n was ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + xn * cell_particles(i,j,k)%particles(m)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + xn * cell_particles(i,j,k)%particles(m)%weight
          ENDIF
          IF ( cell_particles(i,j,k)%particles(m)%n_monomer .LE. 10  .AND.  cell_particles(i,j,k)%particles(n)%n_monomer .GT. 10 )  THEN ! m was ice before aggregation
             fields%agg_prof%values(1,1,k) = fields%agg_prof%values(1,1,k) + xm * cell_particles(i,j,k)%particles(m)%weight
             fields%aggregation_mass%values(i,j,k) = fields%aggregation_mass%values(i,j,k) + xm * cell_particles(i,j,k)%particles(m)%weight
          ENDIF
       ENDIF
!
!--    Update of monomer number
       cell_particles(i,j,k)%particles(n)%n_monomer = cell_particles(i,j,k)%particles(n)%n_monomer + cell_particles(i,j,k)%particles(m)%n_monomer
       cell_particles(i,j,k)%particles(m)%n_monomer = cell_particles(i,j,k)%particles(n)%n_monomer
!
!--    Update of rimed water mass
       cell_particles(i,j,k)%particles(m)%rimed_mass  = REAL(( xrn + xrm ) * cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
       cell_particles(i,j,k)%particles(n)%rimed_mass  = REAL(( xrn + xrm ) * cell_particles(i,j,k)%particles(m)%weight, KIND=real64)
!
!--    Update of axes and densities
       cell_particles(i,j,k)%particles(m)%density  = REAL( rho_apparent, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%density  = REAL( rho_apparent, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%axis_a  = REAL( aaxis, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%axis_a  = REAL( aaxis, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%axis_c  = REAL( caxis, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%axis_c  = REAL( caxis, KIND=real64 )

    ENDIF

 END SUBROUTINE update_aggregation

 SUBROUTINE determine_riming(m,n,i,j,k,n_particles,check_collection,check_shattering,check_d2,p_crit,nfrag_tot,nfrag_b,nfrag_s,nfrag_liq,time_step)

    USE iso_fortran_env, ONLY: real64
    USE lcm_ds, ONLY: ds_phillips, ds_lachapelle, ds_lauber, ds2
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_config_state, ONLY: config_state
    USE lcm_grid_state, ONLY: grid_state
    USE lcm_parallel_state, ONLY: parallel_state
    USE lcm_random, ONLY: randomu
    USE lcm_parameters, ONLY: pi, rho_liq, rho_ice, muelq => molecular_viscosity_air, &
                             ggr => gravity

    IMPLICIT NONE

    REAL(real64)                 ::  An, Am, KK_agg, wsn, wsm, p_crit_lim, eta, St,    &
                             A_j, A_rime, Ace_j, E_rime, KK_rime, phi_j, r_k,  &
                             v_j, v_k, x_j, x_k, lambda, N_Re, N_St, r_j, C_SC,&
                             pp, N_Fr, N_Re_columns, Nfrag, dqf, tinymass, mindiff, phi
    INTEGER              ::  half_n_particles, j_int, k_int, mm, dsmode
    INTEGER, INTENT(IN)  ::  m, n, i, j, k, n_particles
    REAL(real64), INTENT(IN) :: time_step
    LOGICAL, INTENT(OUT) ::  check_collection, check_shattering, check_d2
    REAL(real64),    INTENT(OUT) ::  p_crit
    INTEGER, INTENT(OUT) ::  nfrag_b, nfrag_s, nfrag_tot, nfrag_liq
    INTEGER              ::  p, MinN

    check_collection = .FALSE.
    check_shattering = .FALSE.
    check_d2 = .FALSE.
    nfrag_b = 0
    nfrag_s = 0
    nfrag_tot = 0
    nfrag_liq = 0
    dsmode = -1
!
!-- Collision is only calculated if one weighting factor is larger than 1 to avoid
!-- zero weighting factors
    IF ( MAX( cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight ) .GT. 1_8 ) THEN

       IF ( cell_particles(i,j,k)%particles(m)%particle_type .LT. 0 )  THEN  ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
          j_int = m !ice
          k_int = n !liquid
       ELSE
          j_int = n
          k_int = m
       ENDIF
       x_j = cell_particles(i,j,k)%particles(j_int)%mass_water / cell_particles(i,j,k)%particles(j_int)%weight
       x_k = cell_particles(i,j,k)%particles(k_int)%mass_water / cell_particles(i,j,k)%particles(k_int)%weight
!
!--    Fall velocities
       v_k = cell_particles(i,j,k)%particles(k_int)%w_sedi
       v_j = cell_particles(i,j,k)%particles(j_int)%w_sedi
!
!--    Droplet and ice radius
       r_k   = ( cell_particles(i,j,k)%particles(k_int)%mass_water / cell_particles(i,j,k)%particles(k_int)%weight / ( 4.0_real64 / 3.0_real64 * pi * rho_liq ) )**0.33333333333_real64
       r_j   = ( cell_particles(i,j,k)%particles(j_int)%axis_a**2 * cell_particles(i,j,k)%particles(j_int)%axis_c)**0.33333333_real64
!
!--    Aspect ratio of ice particle
       phi_j = cell_particles(i,j,k)%particles(j_int)%axis_c / cell_particles(i,j,k)%particles(j_int)%axis_a
!
!--    Area of circumscribed ellipse of ice particle
       Ace_j = pi * cell_particles(i,j,k)%particles(j_int)%axis_a * MAX( cell_particles(i,j,k)%particles(j_int)%axis_a, cell_particles(i,j,k)%particles(j_int)%axis_c )
!
!--    True area of ice particle, (5) and (6) in Shima et al. (2020)
       A_j   = Ace_j * ( cell_particles(i,j,k)%particles(j_int)%density / rho_ice )**EXP(-phi_j)
!
!--    Geometric cross section area, (38) in Shima et al. (2020)
       A_rime = pi * ( cell_particles(i,j,k)%particles(j_int)%axis_a + r_k ) * ( MAX( cell_particles(i,j,k)%particles(j_int)%axis_a, cell_particles(i,j,k)%particles(j_int)%axis_c ) + r_k ) &
                - ( Ace_j - A_j )
!
!--    Determine riming efficiency, (39) - (41) in Shima et al. (2020)
       IF ( v_j .LT. v_k )  THEN
!
!--       Ratio of ice particle radius to droplet radius
          pp = r_j / r_k
!
!--       Reynolds number of the droplet
          N_Re = v_k * 2.0_real64 * r_k / ( muelq / fields%density%values(1,1,k) )
!
!--       Cunningham slip correction factor for ice particle
          lambda = 6.62E-6_real64 * 1.0E-2_real64 ! mean free path, conversion from cm to m
          C_SC   = 1.0_real64 + 1.26_real64 * lambda / r_j
!
!--       Stokes impaction parameter
          N_St   = pp**2 * cell_particles(i,j,k)%particles(j_int)%density * N_Re * C_SC / ( 9.0_real64 * fields%density%values(1,1,k) )
!
!--       Get riming efficiency
          E_rime = E_BG74(pp,N_Re,N_St)

       ELSE
!
!--       Ratio of droplet radius to ice radius
          pp = r_k / r_j
!
!--       Reynolds number of the ice particle
          N_Re = v_j * 2.0_real64 * r_j / ( muelq / fields%density%values(1,1,k) )
!
!--       Mixed Froude number
          N_Fr = ( v_j - v_k ) * v_k / ( ggr * MAX( cell_particles(i,j,k)%particles(j_int)%axis_a, cell_particles(i,j,k)%particles(j_int)%axis_c ) )
!
!--       Reynolds number of ice columns
          N_Re_columns = v_j * 2.0_real64 * cell_particles(i,j,k)%particles(j_int)%axis_a / ( muelq / fields%density%values(1,1,k) )
!
!--       Get riming efficiency
          IF ( phi_j .LE. 1.0_real64 )  THEN
             E_rime = phi_j * E_BG74(pp,N_Re,N_Fr) + ( 1.0_real64 - phi_j ) * E_EM17_plates(N_Re,N_Fr)
          ELSE
             E_rime = ( 1.0_real64 / phi_j ) * E_BG74(pp,N_Re,N_Fr) + ( 1.0_real64 - ( 1.0_real64 / phi_j ) ) * E_EM17_columns(N_Re_columns,N_Fr)
          ENDIF

       ENDIF
!
!--    Cober and List (1993) riming efficiency
       ! N_St     = 2.0 * rho_liq * ABS( v_j - v_k ) * r_k**2 / ( 9.0 * ( muelq / host_fields%density%values(1,1,k) ) * MAX( cell_particles(i,j,k)%particles(j_int)%axis_a, cell_particles(i,j,k)%particles(j_int)%axis_c ) )
       ! E_rime = MAX( 0.0, 0.55 * LOG10( 2.51 * N_St ) )
!
!--    Riming kernel, (37) in Shima et al. (2020)
       KK_rime = E_rime * A_rime * ABS( v_j - v_k )
!
!--    Probability of aggregation
       p_crit = MAX( cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight ) / REAL(grid_state%dV(k), KIND=real64) * KK_rime * time_step
!
!--    Collision probability needs to be upscaled if the LSM method is used.
       IF ( config_state%switch_linear_sampling_collection )  THEN
          half_n_particles = FLOOR( n_particles / 2.0_real64 )
          p_crit           = p_crit * n_particles * ( n_particles - 1.0_real64 ) / ( half_n_particles * 2.0_real64 )
       ENDIF
!
!--    Multiple collisions are not possible for riming!
       IF ( p_crit .GT. randomu(parallel_state%parallel%rank+1) )  THEN

!--    First, need to check for droplet shattering (which cannot occur simultaneously with riming)
          IF ((config_state%switch_ds) .and. ((.not. config_state%switch_d2) .or. (config_state%switch_d2 .and. (x_j .le. x_k))) .and. (fields%tabs_LCM%values(i,j,k) .ge. 248.16_real64) .and. (fields%tabs_LCM%values(i,j,k) .le. 270.16_real64)) THEN !Case where liquid droplet is larger than ice crystal - mode 1
            dsmode = 1
            IF (TRIM(config_state%ds_param) .EQ. "Phillips") THEN
               CALL ds_phillips(i,j,k,k_int,fields%tabs_LCM%values(i,j,k),nfrag_tot, nfrag_b)
               nfrag_s = nfrag_tot - nfrag_b
            ELSEIF (TRIM(config_state%ds_param) .EQ. "Lachapelle") THEN
               CALL ds_lachapelle(i,j,k,k_int,fields%tabs_LCM%values(i,j,k),nfrag_tot)
            ELSEIF (TRIM(config_state%ds_param) .EQ. "Lauber") THEN
               CALL ds_lauber(i,j,k,k_int,fields%tabs_LCM%values(i,j,k),nfrag_tot)
            ENDIF
          ELSEIF((config_state%switch_d2) .and. (x_j .gt. x_k) .and. (r_k .gt. 7.5e-5_real64)) THEN !Case where ice crystal is larger than liquid droplet - mode 2 (droplet must also be at least 0.15 mm diameter according to Phillips et al. (2018))
            dsmode = 2
            CALL ds2(i,j,k,j_int,k_int,fields%tabs_LCM%values(i,j,k),nfrag_tot,nfrag_liq)
          ENDIF
          IF (nfrag_tot .gt. 0) THEN !Freezing fragmentation occurred - no riming
             check_collection = .FALSE.
             IF(dsmode .eq. 1) THEN
               check_shattering = .TRUE.
             ELSEIF(dsmode .eq. 2) THEN
               check_d2 = .TRUE.
             ELSE
               print*, "LCM ERROR! FRAGMENTS FROM SHATTERING DETECTED BUT SHATTERING IS NEITHER MODE 1 NOR MODE 2!!"
             ENDIF
             p_crit = 0.0_real64
          ELSE
            check_collection = .TRUE.  ! collections will take place
            check_shattering = .FALSE.
            p_crit = 1.0_real64
          ENDIF
       ENDIF
    ENDIF
   END SUBROUTINE determine_riming

 SUBROUTINE update_shattering(m,n,i,j,k,nfrag_tot,nfrag_b,nfrag_s)

    USE iso_fortran_env, ONLY: real64
    USE lcm_saturation, ONLY: qsatw
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_grid_state, ONLY: grid_state
    USE lcm_parameters, ONLY: pi, rho_ice, fac_fus

    IMPLICIT NONE

    REAL(real64)                 ::  Nfrag, dqf, tinymass, remicemass, fragradius, &
                             mindiff, phi, x_k
   !  INTEGER              ::  j_int, k_int
    INTEGER, INTENT(IN)  ::  m, n, i, j, k, nfrag_tot, nfrag_b, nfrag_s
   !  INTEGER              ::  p, MinN
    INTEGER(KIND=8)      ::  collnum, p, MinN, j_int, k_int

   collnum = MIN(cell_particles(i,j,k)%particles(n)%weight, cell_particles(i,j,k)%particles(m)%weight)
   IF (cell_particles(i,j,k)%particles(n)%particle_type .lt. 0) THEN
      j_int = n !ice
      k_int = m !liquid
   ELSE
      j_int = m !ice
      k_int = n !liquid
   ENDIF
   x_k = cell_particles(i,j,k)%particles(k_int)%mass_water / cell_particles(i,j,k)%particles(k_int)%weight

   IF ((nfrag_s .gt. 0) .and. (nfrag_b .gt. 0)) THEN !Fragmentation occurred with small fragments
      MinN = -1
      tinymass = pi/6._real64*rho_ice*(1E-6_real64)**3
      mindiff = 1 !kg. Minimum difference in mass (per particle) between fragments and ice particles in gridbox
      !Search for other ice particles in the grid box to assign the small fragments to
      DO p = 1, cell_particles(i,j,k)%count !Yes, this is a double loop, but it should only trigger seldomly
         IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - tinymass) .lt. mindiff) .and. (cell_particles(i,j,k)%particles(p)%particle_type .lt. 0) .and. &
         (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/tinymass .lt. 5) .and. (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/tinymass .gt. 0.5_real64)) THEN !Merge with another particle in gridbox
            mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - tinymass)
            MinN = p
         ENDIF
      END DO
      IF (MinN .gt. 0) THEN !Found an appropriate particle within the gridbox which the fragments can merge to
         ! totfrzmass = totfrzmass + tinymass*nfrag_s*collnum
         phi = cell_particles(i,j,k)%particles(MinN)%axis_c/cell_particles(i,j,k)%particles(MinN)%axis_a !Set aspect ratio of fragments to the same as that of the merging particle, for simplicity
         cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + tinymass*nfrag_s*collnum
         cell_particles(i,j,k)%particles(MinN)%density = rho_ice !Set all particles as solid ice. This should almost certainly be the case anyway for small ice
         cell_particles(i,j,k)%particles(MinN)%weight = cell_particles(i,j,k)%particles(MinN)%weight + nfrag_s*collnum
         cell_particles(i,j,k)%particles(MinN)%axis_a = (3*cell_particles(i,j,k)%particles(MinN)%mass_water/(4*pi*rho_ice*cell_particles(i,j,k)%particles(MinN)%weight*phi))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(MinN)%axis_c = cell_particles(i,j,k)%particles(MinN)%axis_a*phi
         !For simplicity, we'll assume that these ice fragments are pure water vapor, without any trace gases, CCN, or IN, so they don't affect the quantities of these species in the merged particle
         cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - tinymass*nfrag_s*collnum
         !Now, need to transfer the number of water droplets which actually collided (and froze and shattered)
         !into the ice phase
         MinN = -1
         remicemass = cell_particles(i,j,k)%particles(k_int)%mass_water / (cell_particles(i,j,k)%particles(k_int)%weight * (nfrag_b+1))
         fragradius = (3.0_real64 * remicemass / (4.0_real64 * pi * rho_ice))**(0.3333333_real64)
         mindiff = 1
         DO p = 1, cell_particles(i,j,k)%count
            IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - remicemass) .lt. mindiff) .and. (cell_particles(i,j,k)%particles(p)%particle_type .lt. 0) .and. &
            (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/remicemass .lt. 5) .and. (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/remicemass .gt. 0.5_real64)) THEN !Merge with another particle in gridbox
               mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - remicemass)
               MinN = p
            ENDIF
         END DO
         IF (MinN .gt. 0 .and. (collnum .lt. cell_particles(i,j,k)%particles(k_int)%weight)) THEN !Found a matching particle for large fragments
            ! totfrzmass = totfrzmass + remicemass * (nfrag_b + 1) * collnum
            phi = cell_particles(i,j,k)%particles(MinN)%axis_c/cell_particles(i,j,k)%particles(MinN)%axis_a
            phi = (phi*(cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*fragradius**3*(nfrag_b+1)*collnum)/((cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*fragradius**3*(nfrag_b+1)*collnum)
            !Assuming the fragments have an aspect ratio of 1
            cell_particles(i,j,k)%particles(MinN)%density = (cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%mass_water + rho_ice*remicemass*(nfrag_b+1)*collnum)/(cell_particles(i,j,k)%particles(MinN)%mass_water+remicemass*(nfrag_b+1)*collnum)
            cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + remicemass*(nfrag_b+1)*collnum
            cell_particles(i,j,k)%particles(MinN)%weight = cell_particles(i,j,k)%particles(MinN)%weight + (nfrag_b+1)*collnum
            cell_particles(i,j,k)%particles(MinN)%axis_c = (3._real64*cell_particles(i,j,k)%particles(MinN)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%weight))**(1._real64/3._real64)
            cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c/phi
            cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * (nfrag_b+1) * collnum
            cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum
         ELSEIF (MinN .lt. 0 .and. (collnum .lt. cell_particles(i,j,k)%particles(k_int)%weight)) THEN !No matching particle found - merge large ice fragments with colliding ice particle j
            phi = cell_particles(i,j,k)%particles(j_int)%axis_c/cell_particles(i,j,k)%particles(j_int)%axis_a
            phi = (phi*(cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + 1.0_real64*fragradius**3*(nfrag_b+1)*collnum)/((cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + 1.0_real64*fragradius**3*(nfrag_b+1)*collnum)
            !Assuming the fragments have an aspect ratio of 1
            cell_particles(i,j,k)%particles(j_int)%density = (cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%mass_water + rho_ice*remicemass*(nfrag_b+1)*collnum)/(cell_particles(i,j,k)%particles(j_int)%mass_water+remicemass*(nfrag_b+1)*collnum)
            cell_particles(i,j,k)%particles(j_int)%mass_water = cell_particles(i,j,k)%particles(j_int)%mass_water + remicemass*(nfrag_b+1)*collnum
            cell_particles(i,j,k)%particles(j_int)%weight = cell_particles(i,j,k)%particles(j_int)%weight + (nfrag_b+1)*collnum
            cell_particles(i,j,k)%particles(j_int)%axis_c = (3._real64*cell_particles(i,j,k)%particles(j_int)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%weight))**(1._real64/3._real64)
            cell_particles(i,j,k)%particles(j_int)%axis_a = cell_particles(i,j,k)%particles(j_int)%axis_c/phi
            cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * (nfrag_b+1) * collnum
            cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum
         ELSE !Particle k has a lower multiplicity than particle j - assign all fragments to particle k
            cell_particles(i,j,k)%particles(k_int)%density = rho_ice
            cell_particles(i,j,k)%particles(k_int)%axis_a = (3 * cell_particles(i,j,k)%particles(k_int)%mass_water / (4* pi * cell_particles(i,j,k)%particles(k_int)%weight * rho_ice))**(0.33333333_real64)
            cell_particles(i,j,k)%particles(k_int)%axis_c = cell_particles(i,j,k)%particles(k_int)%axis_a
            cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight * (nfrag_b+1)
            cell_particles(i,j,k)%particles(k_int)%particle_type = -1*ABS(cell_particles(i,j,k)%particles(k_int)%particle_type)
            cell_particles(i,j,k)%particles(k_int)%cold_fraction = 1.0_real64
         ENDIF
         !This isn't (nfrag_b+1)*collnum since we're just removing the number of particles which were affected by the collision
      ELSEIF (MinN .lt. 0 .and. (collnum .lt. cell_particles(i,j,k)%particles(k_int)%weight)) THEN !No matching particle found - merge all ice fragments with colliding ice particle j
         remicemass = cell_particles(i,j,k)%particles(k_int)%mass_water / (cell_particles(i,j,k)%particles(k_int)%weight * (nfrag_tot+1))
         fragradius = (3.0_real64 * remicemass / (4.0_real64 * pi * rho_ice))**(0.3333333_real64)
         phi = cell_particles(i,j,k)%particles(j_int)%axis_c/cell_particles(i,j,k)%particles(j_int)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + 1.0_real64*fragradius**3*(nfrag_tot+1)*collnum)/((cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + 1.0_real64*fragradius**3*(nfrag_tot+1)*collnum)
         !Assuming the fragments have an aspect ratio of 1
         cell_particles(i,j,k)%particles(j_int)%density = (cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%mass_water + rho_ice*remicemass*(nfrag_tot+1)*collnum)/(cell_particles(i,j,k)%particles(j_int)%mass_water+remicemass*(nfrag_tot+1)*collnum)
         cell_particles(i,j,k)%particles(j_int)%mass_water = cell_particles(i,j,k)%particles(j_int)%mass_water + remicemass*(nfrag_tot+1)*collnum
         cell_particles(i,j,k)%particles(j_int)%weight = cell_particles(i,j,k)%particles(j_int)%weight + (nfrag_tot+1)*collnum
         cell_particles(i,j,k)%particles(j_int)%axis_c = (3._real64*cell_particles(i,j,k)%particles(j_int)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(j_int)%axis_a = cell_particles(i,j,k)%particles(j_int)%axis_c/phi
         cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * (nfrag_tot+1) * collnum
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum
      ELSE !Particle k has a lower multiplicity than particle j - assign all fragments to particle k
         remicemass = cell_particles(i,j,k)%particles(k_int)%mass_water / (cell_particles(i,j,k)%particles(k_int)%weight * (nfrag_tot+1))
         cell_particles(i,j,k)%particles(k_int)%density = rho_ice
         cell_particles(i,j,k)%particles(k_int)%axis_a = (3 * cell_particles(i,j,k)%particles(k_int)%mass_water / (4* pi * cell_particles(i,j,k)%particles(k_int)%weight * rho_ice))**(0.33333333_real64)
         cell_particles(i,j,k)%particles(k_int)%axis_c = cell_particles(i,j,k)%particles(k_int)%axis_a
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight * (nfrag_tot+1)
         cell_particles(i,j,k)%particles(k_int)%particle_type = -1*ABS(cell_particles(i,j,k)%particles(k_int)%particle_type)
         cell_particles(i,j,k)%particles(k_int)%cold_fraction = 1.0_real64
      ENDIF

   ELSE !fragmentation, but without one size category of fragments
      MinN = -1
      remicemass = cell_particles(i,j,k)%particles(k_int)%mass_water / (cell_particles(i,j,k)%particles(k_int)%weight * (nfrag_tot+1))
      fragradius = (3.0_real64 * remicemass / (4.0_real64 * pi * rho_ice))**(0.3333333_real64)
      mindiff = 1
      DO p = 1, cell_particles(i,j,k)%count
         IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - remicemass) .lt. mindiff) .and. (cell_particles(i,j,k)%particles(p)%particle_type .lt. 0) .and. &
         (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/remicemass .lt. 5) .and. (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/remicemass .gt. 0.5_real64)) THEN !Merge with another particle in gridbox
            mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - remicemass)
            MinN = p
         ENDIF
      END DO
      IF (MinN .gt. 0 .and. (collnum .lt. cell_particles(i,j,k)%particles(k_int)%weight)) THEN !Found a matching particle for fragments
         ! totfrzmass = totfrzmass + remicemass * (nfrag_b + 1) * collnum
         phi = cell_particles(i,j,k)%particles(MinN)%axis_c/cell_particles(i,j,k)%particles(MinN)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*fragradius**3*(nfrag_tot + 1)*collnum)/((cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*fragradius**3*(nfrag_tot + 1)*collnum)
         !Assuming the fragments have an aspect ratio of 1
         cell_particles(i,j,k)%particles(MinN)%density = (cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%mass_water + rho_ice*remicemass*(nfrag_tot + 1)*collnum)/(cell_particles(i,j,k)%particles(MinN)%mass_water+remicemass*(nfrag_tot + 1)*collnum)
         cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + remicemass*(nfrag_tot + 1)*collnum
         cell_particles(i,j,k)%particles(MinN)%weight = cell_particles(i,j,k)%particles(MinN)%weight + (nfrag_tot + 1)*collnum
         cell_particles(i,j,k)%particles(MinN)%axis_c = (3._real64*cell_particles(i,j,k)%particles(MinN)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c/phi
         cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * (nfrag_tot+1) * collnum
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum
      ELSEIF (MinN .lt. 0 .and. (collnum .lt. cell_particles(i,j,k)%particles(k_int)%weight)) THEN !No matching particle found - merge large ice fragments with colliding ice particle j
         phi = cell_particles(i,j,k)%particles(j_int)%axis_c/cell_particles(i,j,k)%particles(j_int)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + 1.0_real64*fragradius**3*(nfrag_tot + 1)*collnum)/((cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + 1.0_real64*fragradius**3*(nfrag_tot + 1)*collnum)
         !Assuming the fragments have an aspect ratio of 1
         cell_particles(i,j,k)%particles(j_int)%density = (cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%mass_water + rho_ice*remicemass*(nfrag_tot + 1)*collnum)/(cell_particles(i,j,k)%particles(j_int)%mass_water+remicemass*(nfrag_tot + 1)*collnum)
         cell_particles(i,j,k)%particles(j_int)%mass_water = cell_particles(i,j,k)%particles(j_int)%mass_water + remicemass*(nfrag_tot + 1)*collnum
         cell_particles(i,j,k)%particles(j_int)%weight = cell_particles(i,j,k)%particles(j_int)%weight + (nfrag_tot + 1)*collnum
         cell_particles(i,j,k)%particles(j_int)%axis_c = (3._real64*cell_particles(i,j,k)%particles(j_int)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(j_int)%axis_a = cell_particles(i,j,k)%particles(j_int)%axis_c/phi
         cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * (nfrag_tot+1) * collnum
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum
      ELSE !Particle k has lower multiplicity than particle j - assign all fragments to particle k
         cell_particles(i,j,k)%particles(k_int)%density = rho_ice
         cell_particles(i,j,k)%particles(k_int)%axis_a = (3 * cell_particles(i,j,k)%particles(k_int)%mass_water / (4* pi * cell_particles(i,j,k)%particles(k_int)%weight * rho_ice))**(0.33333333_real64)
         cell_particles(i,j,k)%particles(k_int)%axis_c = cell_particles(i,j,k)%particles(k_int)%axis_a
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight * (nfrag_tot+1)
         cell_particles(i,j,k)%particles(k_int)%particle_type = -1*ABS(cell_particles(i,j,k)%particles(k_int)%particle_type)
         cell_particles(i,j,k)%particles(k_int)%cold_fraction = 1.0_real64
      ENDIF
   ENDIF
   fields%ds_prof%values(1,1,k) = fields%ds_prof%values(1,1,k) + INT((nfrag_tot+1)*collnum, KIND=8)
   fields%shattering_number%values(i,j,k) = fields%shattering_number%values(i,j,k) + INT((nfrag_tot + 1)*collnum, KIND=8)
   fields%tabs_LCM%values(i,j,k)             = fields%tabs_LCM%values(i,j,k) + ( fac_fus * (x_k*collnum) ) / ( REAL(grid_state%dV(k), KIND=real64) * fields%density%values(1,1,k) )
   fields%absolute_supersaturation%values(i,j,k)      = fields%qv_LCM%values(i,j,k) - qsatw( fields%tabs_LCM%values(i,j,k), fields%pressure%values(1,1,k) ) !absolute supersaturation
   fields%last_temperature%values(i,j,k)   = fields%tabs_LCM%values(i,j,k) ! temperature at last timestep
   fields%relative_supersaturation%values(i,j,k)    = fields%absolute_supersaturation%values(i,j,k) / qsatw( fields%tabs_LCM%values(i,j,k), fields%pressure%values(1,1,k) ) !relative supersaturation

 END SUBROUTINE update_shattering

 SUBROUTINE update_d2(m,n,i,j,k,nfrag_tot,nfrag_liq)
   USE iso_fortran_env, ONLY: real64
   USE lcm_saturation, ONLY: qsatw
   USE lcm_particle_state, ONLY: cell_particles
   USE lcm_grid_state, ONLY: grid_state
   USE lcm_parameters, ONLY: pi, rho_ice, fac_fus

   INTEGER, INTENT(IN) :: m,n,i,j,k,nfrag_tot,nfrag_liq
   REAL(real64)                 ::  Nfrag, dqf, tinymass, fragradius, &
                             mindiff, phi, x_k, remicemass, remiceradius
   REAL(real64), DIMENSION(4)  :: aero_mass
   INTEGER(KIND=8)      ::  collnum, p, MinN, j_int, k_int

   INTEGER :: matchind_liq, matchind_ice
   INTEGER :: nfrag_ice

   matchind_liq = -1
   matchind_ice = -1
   MinN = -1
   IF (cell_particles(i,j,k)%particles(n)%particle_type .LT. 0) THEN
      j_int = n
      k_int = m
   ELSE
      j_int = m
      k_int = n
   ENDiF

   nfrag_ice = nfrag_tot - nfrag_liq

   x_k = cell_particles(i,j,k)%particles(k_int)%mass_water/cell_particles(i,j,k)%particles(k_int)%weight
   collnum = MIN(cell_particles(i,j,k)%particles(k_int)%weight, cell_particles(i,j,k)%particles(j_int)%weight)
   ! MinN = -1
   tinymass = 1.0e-3_real64*x_k !Mass of tiny fragments released during splashing
   aero_mass = cell_particles(i,j,k)%particles(k_int)%aerosol_portions*cell_particles(i,j,k)%particles(k_int)%mass_aero/(cell_particles(i,j,k)%particles(k_int)%mass_water)*tinymass !Mass of each mode of aerosol in the liquid droplet fragments
   mindiff = 1
   !First, do matching of the liquid fragments released by the collision. If nfrag_liq .gt. 0, we *have* to get a matching particle here, since we'll freeze the liquid droplet afterwards.
   IF (nfrag_liq .gt. 0) THEN
      DO p = 1, cell_particles(i,j,k)%count
         IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water / cell_particles(i,j,k)%particles(p)%weight - tinymass) .lt. mindiff) .and. (cell_particles(i,j,k)%particles(p)%particle_type .gt. 0)) THEN
            mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water / cell_particles(i,j,k)%particles(p)%weight - tinymass)
            matchind_liq = p
         ENDIF
      ENDDO
   IF (matchind_liq .gt. 0) THEN
      cell_particles(i,j,k)%particles(matchind_liq)%aerosol_portions = (cell_particles(i,j,k)%particles(matchind_liq)%aerosol_portions*cell_particles(i,j,k)%particles(matchind_liq)%mass_aero + &
      nfrag_liq*collnum*aero_mass) / SUM((cell_particles(i,j,k)%particles(matchind_liq)%aerosol_portions*cell_particles(i,j,k)%particles(matchind_liq)%mass_aero + nfrag_liq*collnum*aero_mass))
      cell_particles(i,j,k)%particles(matchind_liq)%mass_aero = cell_particles(i,j,k)%particles(matchind_liq)%mass_aero + nfrag_liq*collnum*sum(aero_mass)
      cell_particles(i,j,k)%particles(matchind_liq)%mass_water = cell_particles(i,j,k)%particles(matchind_liq)%mass_water + collnum*nfrag_liq*tinymass
      cell_particles(i,j,k)%particles(matchind_liq)%weight = cell_particles(i,j,k)%particles(matchind_liq)%weight + collnum*nfrag_liq
      cell_particles(i,j,k)%particles(k_int)%mass_aero = cell_particles(i,j,k)%particles(k_int)%mass_aero - nfrag_liq*collnum*sum(aero_mass)
      cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - nfrag_liq*collnum*tinymass
   ELSE !No matching particle found; merge all fragments with particle k
      cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight + nfrag_liq * collnum
   ENDIF
   ENDIF

   ! MinN = -1
   fragradius = (3.0_real64 * tinymass / (4.0_real64 * pi * rho_ice))**(0.3333333_real64)
   mindiff = 1
   IF (nfrag_ice .gt. 0) THEN
   DO p = 1, cell_particles(i,j,k)%count
      IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - tinymass) .lt. mindiff) .and. (cell_particles(i,j,k)%particles(p)%particle_type .lt. 0) .and. &
      (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/tinymass .lt. 5) .and. (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/tinymass .gt. 0.5_real64)) THEN !Merge with another particle in gridbox
         mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - tinymass)
         matchind_ice = p
      ENDIF
   END DO
   IF (matchind_ice .gt. 0) THEN !Found a matching particle for fragments
      ! totfrzmass = totfrzmass + remicemass * (nfrag_b + 1) * collnum
      phi = cell_particles(i,j,k)%particles(matchind_ice)%axis_c/cell_particles(i,j,k)%particles(matchind_ice)%axis_a !Not to be confused with the fraction of fragments which freeze! This is the aspect ratio of ice particles!
      phi = (phi*(cell_particles(i,j,k)%particles(matchind_ice)%axis_c*cell_particles(i,j,k)%particles(matchind_ice)%axis_a**2)*(cell_particles(i,j,k)%particles(matchind_ice)%weight) + &
      1.0_real64*fragradius**3*nfrag_ice*collnum)/((cell_particles(i,j,k)%particles(matchind_ice)%axis_c*cell_particles(i,j,k)%particles(matchind_ice)%axis_a**2)*(cell_particles(i,j,k)%particles(matchind_ice)%weight) + 1.0_real64*fragradius**3*nfrag_ice*collnum)
      !Assuming the fragments have an aspect ratio of 1
      cell_particles(i,j,k)%particles(matchind_ice)%density = (cell_particles(i,j,k)%particles(matchind_ice)%density*cell_particles(i,j,k)%particles(matchind_ice)%mass_water + &
      rho_ice*tinymass*nfrag_ice*collnum)/(cell_particles(i,j,k)%particles(matchind_ice)%mass_water+tinymass*nfrag_ice*collnum)
      cell_particles(i,j,k)%particles(matchind_ice)%mass_water = cell_particles(i,j,k)%particles(matchind_ice)%mass_water + tinymass*nfrag_ice*collnum
      cell_particles(i,j,k)%particles(matchind_ice)%weight = cell_particles(i,j,k)%particles(matchind_ice)%weight + nfrag_ice*collnum
      cell_particles(i,j,k)%particles(matchind_ice)%axis_c = (3._real64*cell_particles(i,j,k)%particles(matchind_ice)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(matchind_ice)%density*cell_particles(i,j,k)%particles(matchind_ice)%weight))**(1._real64/3._real64)
      cell_particles(i,j,k)%particles(matchind_ice)%axis_a = cell_particles(i,j,k)%particles(matchind_ice)%axis_c/phi
      cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - tinymass * nfrag_ice * collnum
      remicemass = cell_particles(i,j,k)%particles(k_int)%mass_water / cell_particles(i,j,k)%particles(k_int)%weight
      remiceradius = (3.0_real64 * remicemass / (4.0_real64 * pi * rho_ice))**(1._real64/3._real64)
      DO p = 1, cell_particles(i,j,k)%count
         IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - remicemass) .lt. mindiff) .and. (cell_particles(i,j,k)%particles(p)%particle_type .lt. 0) .and. &
         (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/remicemass .lt. 5) .and. (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/remicemass .gt. 0.5_real64)) THEN !Merge remnant ice with another particle in gridbox
            mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - remicemass)
            MinN = p
         ENDIF
      END DO
      IF (MinN .gt. 0 .and. (collnum .lt. cell_particles(i,j,k)%particles(k_int)%weight)) THEN !Found a matching particle for fragments
         ! totfrzmass = totfrzmass + remicemass * (nfrag_b + 1) * collnum
         phi = cell_particles(i,j,k)%particles(MinN)%axis_c/cell_particles(i,j,k)%particles(MinN)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*remiceradius**3*collnum)/((cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*remiceradius**3*collnum)
         !Assuming the fragments have an aspect ratio of 1
         cell_particles(i,j,k)%particles(MinN)%density = (cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%mass_water + rho_ice*remicemass*collnum)/(cell_particles(i,j,k)%particles(MinN)%mass_water+remicemass*collnum)
         cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + remicemass*collnum
         cell_particles(i,j,k)%particles(MinN)%weight = cell_particles(i,j,k)%particles(MinN)%weight + collnum
         cell_particles(i,j,k)%particles(MinN)%axis_c = (3._real64*cell_particles(i,j,k)%particles(MinN)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c/phi
         cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * collnum
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum
      ELSEIF (MinN .lt. 0 .and. (collnum .lt. cell_particles(i,j,k)%particles(k_int)%weight)) THEN !No matching particle found - merge large ice fragments with colliding ice particle j
         phi = cell_particles(i,j,k)%particles(j_int)%axis_c/cell_particles(i,j,k)%particles(j_int)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + 1.0_real64*remiceradius**3*collnum)/((cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + 1.0_real64*remiceradius**3*collnum)
         !Assuming the fragments have an aspect ratio of 1
         cell_particles(i,j,k)%particles(j_int)%density = (cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%mass_water + rho_ice*remicemass*collnum)/(cell_particles(i,j,k)%particles(j_int)%mass_water+remicemass*collnum)
         cell_particles(i,j,k)%particles(j_int)%mass_water = cell_particles(i,j,k)%particles(j_int)%mass_water + remicemass*collnum
         cell_particles(i,j,k)%particles(j_int)%weight = cell_particles(i,j,k)%particles(j_int)%weight + collnum
         cell_particles(i,j,k)%particles(j_int)%axis_c = (3._real64*cell_particles(i,j,k)%particles(j_int)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(j_int)%axis_a = cell_particles(i,j,k)%particles(j_int)%axis_c/phi
         cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * collnum
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum
      ELSE !Particle k has lower multiplicity than particle j - assign all fragments to particle k
         cell_particles(i,j,k)%particles(k_int)%density = rho_ice
         cell_particles(i,j,k)%particles(k_int)%axis_a = (3 * cell_particles(i,j,k)%particles(k_int)%mass_water / (4* pi * cell_particles(i,j,k)%particles(k_int)%weight * rho_ice))**(0.33333333_real64)
         cell_particles(i,j,k)%particles(k_int)%axis_c = cell_particles(i,j,k)%particles(k_int)%axis_a
         cell_particles(i,j,k)%particles(k_int)%particle_type = -1*ABS(cell_particles(i,j,k)%particles(k_int)%particle_type)
         cell_particles(i,j,k)%particles(k_int)%cold_fraction = 1.0_real64
      ENDIF

   ELSEIF (matchind_ice .lt. 0 .and. (collnum .lt. cell_particles(i,j,k)%particles(k_int)%weight)) THEN !No matching particle found - merge ice fragments with colliding ice particle j
      cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - tinymass * nfrag_ice * collnum
      remicemass = cell_particles(i,j,k)%particles(k_int)%mass_water / cell_particles(i,j,k)%particles(k_int)%weight
      remiceradius = (3.0_real64 * remicemass / (4.0_real64 * pi * rho_ice))**(1._real64/3._real64)
      DO p = 1, cell_particles(i,j,k)%count
         IF ((ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - remicemass) .lt. mindiff) .and. (cell_particles(i,j,k)%particles(p)%particle_type .lt. 0) .and. &
         (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/remicemass .lt. 5) .and. (cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight/remicemass .gt. 0.5_real64)) THEN !Merge remnant ice with another particle in gridbox
            mindiff = ABS(cell_particles(i,j,k)%particles(p)%mass_water/cell_particles(i,j,k)%particles(p)%weight - remicemass)
            MinN = p
         ENDIF
      END DO
      IF (MinN .gt. 0) THEN !Found a matching particle for remnant ice
         ! totfrzmass = totfrzmass + remicemass * (nfrag_b + 1) * collnum
         phi = cell_particles(i,j,k)%particles(MinN)%axis_c/cell_particles(i,j,k)%particles(MinN)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*remiceradius**3*collnum)/((cell_particles(i,j,k)%particles(MinN)%axis_c*cell_particles(i,j,k)%particles(MinN)%axis_a**2)*(cell_particles(i,j,k)%particles(MinN)%weight) + 1.0_real64*remiceradius**3*collnum)
         !Assuming the fragments have an aspect ratio of 1
         cell_particles(i,j,k)%particles(MinN)%density = (cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%mass_water + rho_ice*remicemass*collnum)/(cell_particles(i,j,k)%particles(MinN)%mass_water+remicemass*collnum)
         cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + remicemass*collnum
         cell_particles(i,j,k)%particles(MinN)%weight = cell_particles(i,j,k)%particles(MinN)%weight + collnum
         cell_particles(i,j,k)%particles(MinN)%axis_c = (3._real64*cell_particles(i,j,k)%particles(MinN)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(MinN)%density*cell_particles(i,j,k)%particles(MinN)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c/phi
         cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * collnum
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum

         phi = cell_particles(i,j,k)%particles(j_int)%axis_c/cell_particles(i,j,k)%particles(j_int)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + &
         1.0_real64*fragradius**3*nfrag_ice*collnum)/((cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight)+&
         1.0_real64*fragradius**3*nfrag_ice*collnum)
         !Assuming the fragments have an aspect ratio of 1
         cell_particles(i,j,k)%particles(j_int)%density = (cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%mass_water + rho_ice*tinymass*nfrag_ice*collnum)/(cell_particles(i,j,k)%particles(j_int)%mass_water+tinymass*nfrag_ice*collnum)
         cell_particles(i,j,k)%particles(j_int)%mass_water = cell_particles(i,j,k)%particles(j_int)%mass_water + tinymass*nfrag_ice*collnum
         cell_particles(i,j,k)%particles(j_int)%weight = cell_particles(i,j,k)%particles(j_int)%weight + nfrag_ice*collnum
         cell_particles(i,j,k)%particles(j_int)%axis_c = (3._real64*cell_particles(i,j,k)%particles(j_int)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(j_int)%axis_a = cell_particles(i,j,k)%particles(j_int)%axis_c/phi
      ELSEIF (MinN .lt. 0) THEN !Merge fragments and remnant ice particle with particle j
         remicemass = (cell_particles(i,j,k)%particles(k_int)%mass_water + tinymass * nfrag_ice * collnum) / (cell_particles(i,j,k)%particles(k_int)%weight * (nfrag_ice + 1))
         remiceradius = (3.0_real64 * remicemass / (4.0_real64 * rho_ice * pi))**(1._real64/3._real64)
         phi = cell_particles(i,j,k)%particles(j_int)%axis_c/cell_particles(i,j,k)%particles(j_int)%axis_a
         phi = (phi*(cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight) + &
         1.0_real64*remiceradius**3*(nfrag_ice+1)*collnum)/((cell_particles(i,j,k)%particles(j_int)%axis_c*cell_particles(i,j,k)%particles(j_int)%axis_a**2)*(cell_particles(i,j,k)%particles(j_int)%weight)+&
         1.0_real64*remiceradius**3*(nfrag_ice+1)*collnum)
         !Assuming the fragments have an aspect ratio of 1
         cell_particles(i,j,k)%particles(j_int)%density = (cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%mass_water + rho_ice*remicemass*(nfrag_ice+1)*collnum)/(cell_particles(i,j,k)%particles(j_int)%mass_water+remicemass*(nfrag_ice+1)*collnum)
         cell_particles(i,j,k)%particles(j_int)%mass_water = cell_particles(i,j,k)%particles(j_int)%mass_water + remicemass*(nfrag_ice+1)*collnum
         cell_particles(i,j,k)%particles(j_int)%weight = cell_particles(i,j,k)%particles(j_int)%weight + (nfrag_ice+1)*collnum
         cell_particles(i,j,k)%particles(j_int)%axis_c = (3._real64*cell_particles(i,j,k)%particles(j_int)%mass_water*phi**2/(4._real64*pi*cell_particles(i,j,k)%particles(j_int)%density*cell_particles(i,j,k)%particles(j_int)%weight))**(1._real64/3._real64)
         cell_particles(i,j,k)%particles(j_int)%axis_a = cell_particles(i,j,k)%particles(j_int)%axis_c/phi
         cell_particles(i,j,k)%particles(k_int)%mass_water = cell_particles(i,j,k)%particles(k_int)%mass_water - remicemass * (nfrag_ice+1)*collnum
         cell_particles(i,j,k)%particles(k_int)%weight = cell_particles(i,j,k)%particles(k_int)%weight - collnum
      ENDIF
   ELSEIF (collnum .ge. cell_particles(i,j,k)%particles(k_int)%weight) THEN !Freeze remnant ice particle
      cell_particles(i,j,k)%particles(k_int)%particle_type = -1 * ABS(cell_particles(i,j,k)%particles(k_int)%particle_type)
      cell_particles(i,j,k)%particles(k_int)%axis_a = ((3._real64 * cell_particles(i,j,k)%particles(k_int)%mass_water) / (4._real64 * pi *rho_ice * cell_particles(i,j,k)%particles(k_int)%weight * (1 + nfrag_ice)))**(1._real64/3._real64)
      cell_particles(i,j,k)%particles(k_int)%axis_c = cell_particles(i,j,k)%particles(k_int)%axis_a
      ! SAM omits the iMrime import here; use the intended rimed-mass field.
      cell_particles(i,j,k)%particles(k_int)%rimed_mass = 0.0_real64
      cell_particles(i,j,k)%particles(k_int)%cold_fraction = 1.0_real64
      cell_particles(i,j,k)%particles(k_int)%density = rho_ice
   ENDIF
   ENDIF

   !Freeze formerly liquid particle


   fields%d2_prof%values(1,1,k) = fields%d2_prof%values(1,1,k) + INT((nfrag_ice+1)*collnum, KIND=8)
   fields%d2_number%values(i,j,k) = fields%d2_number%values(i,j,k) + INT((nfrag_ice+1)*collnum, KIND=8)
   fields%tabs_LCM%values(i,j,k)             = fields%tabs_LCM%values(i,j,k) + ( fac_fus * ((x_k - tinymass*nfrag_liq)*collnum)) / ( REAL(grid_state%dV(k), KIND=real64) * fields%density%values(1,1,k) )
   fields%absolute_supersaturation%values(i,j,k)      = fields%qv_LCM%values(i,j,k) - qsatw( fields%tabs_LCM%values(i,j,k), fields%pressure%values(1,1,k) ) !absolute supersaturation
   fields%last_temperature%values(i,j,k)   = fields%tabs_LCM%values(i,j,k) ! temperature at last timestep
   fields%relative_supersaturation%values(i,j,k)    = fields%absolute_supersaturation%values(i,j,k) / qsatw( fields%tabs_LCM%values(i,j,k), fields%pressure%values(1,1,k) ) !relative supersaturation

 END SUBROUTINE update_d2

 SUBROUTINE update_riming(n,m,i,j,k,p_crit)

    USE iso_fortran_env, ONLY: real64
    USE lcm_saturation, ONLY: qsatw
    USE lcm_particle_state, ONLY: cell_particles, t_frz => ice_freezing_temperature
    USE lcm_config_state, ONLY: config_state
    USE lcm_grid_state, ONLY: grid_state
    USE lcm_parallel_state, ONLY: parallel_state
    USE lcm_diffusional_growth, ONLY: get_growth_coefficients
    USE lcm_parameters, ONLY: pi, rho_liq, rho_ice, fac_fus, muelq => molecular_viscosity_air

    IMPLICIT NONE

    INTEGER, INTENT(IN) :: n, m, i, j, k
    INTEGER(KIND=8)     :: minn, nfrag
    INTEGER             :: j_int, k_int, mm, intype
    REAL(real64), INTENT(IN)    :: p_crit

    REAL(real64), PARAMETER :: critmass = 4.0e-9_real64 !Minimum mass of rime collected per rime splinter emitted, according to averages of Hallett and Mossop (1974) and Heymsfeld and Mossop (1984).
    REAL(real64), PARAMETER :: fragmass = 6.00e-15_real64 !Average mass of a rime splinter. Based on data from Choularton et al. (1980), which suggests that conical protuberances forming on freezing water droplets
    !in the H-M temperature regime are approximately 10 um long and 5 um in base diameter, and break up into 10 fragments, each with an ice density of 917.6 kg/m^3
    REAL(real64), PARAMETER :: fragradius = 1.16e-6_real64 !Average semi-axis length of a rime splinter, assuming 1/10 the volume of the conical protuberance mentioned above.
    REAL(real64), PARAMETER :: rstmin = 265.15_real64 !Minimum temperature at which rime splintering occurs, based on Hallett and Mossop (1974)
    REAL(real64), PARAMETER :: rstmax = 270.15_real64 !Maximum temperature at which rime splintering occurs, based on Hallett and Mossop (1974)
    REAL(real64), PARAMETER :: rstmid = 268.15_real64 !Temperature at which maximum rime splintering occurs, based on Hallett and Mossop (1974)

    REAL(real64) :: rho_apparent, rho_max, rho_min, rho_crit, V_j, V_k, V_max, x_j,    &
            x_k, xrm, xrn, aaxis, caxis, xn, xm, xsn, xsm, dqf,                &
            phi_j, r_k, rho_rime, N_Re, N_St, r_j,           &
            T_surface_local, v_impact, sfc_in,      &
            minmass, realnfrag, remphi
    REAL(real64), DIMENSION(4) :: xim, xin
    REAL(real64) :: therco_local, diffelq_local

    realnfrag = 0.0_real64
    nfrag = 0
    MinN = -1
!
!-- Check which particles are ice and liquid
    IF ( cell_particles(i,j,k)%particles(m)%particle_type .LT. 0 )  THEN  ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
       j_int = m !ice
       k_int = n !liquid
    ELSE
       j_int = n
       k_int = m
    ENDIF
!
!-- Droplet and ice radius
    r_k   = ( cell_particles(i,j,k)%particles(k_int)%mass_water / cell_particles(i,j,k)%particles(k_int)%weight / ( 4.0_real64 / 3.0_real64 * pi * rho_liq ) )**0.33333333333_real64
    r_j   = ( cell_particles(i,j,k)%particles(j_int)%axis_a**2 * cell_particles(i,j,k)%particles(j_int)%axis_c)**0.33333333_real64
!
!-- Droplet and ice radius
    x_k = cell_particles(i,j,k)%particles(k_int)%mass_water / cell_particles(i,j,k)%particles(k_int)%weight
    x_j = cell_particles(i,j,k)%particles(j_int)%mass_water / cell_particles(i,j,k)%particles(j_int)%weight
!
!-- Aspect ratio of ice particle
    phi_j = cell_particles(i,j,k)%particles(j_int)%axis_c / cell_particles(i,j,k)%particles(j_int)%axis_a
!
!-- Volumes of particles (before (26) in Shima et al. (2020))
    V_j = 4.0_real64 / 3.0_real64 * pi * cell_particles(i,j,k)%particles(j_int)%axis_a**2 * cell_particles(i,j,k)%particles(j_int)%axis_c
!
!-- Update for ice smaller than liquid particle
    IF ( MAX( cell_particles(i,j,k)%particles(j_int)%axis_c, cell_particles(i,j,k)%particles(j_int)%axis_a ) .LT. r_k )  THEN
!
!--    New apparent density of rimed particle, (42) in Shima et al. (2020)
       rho_apparent = rho_ice
!
!--    Axes of rimed particle, (43) in Shima et al. (2020)
       aaxis = ( ( x_k + x_j ) / ( 4.0_real64 * pi / 3.0_real64 * rho_ice ) )**0.33333333_real64
       caxis = aaxis

    ELSE

       N_Re = cell_particles(i,j,k)%particles(j_int)%w_sedi * 2.0_real64 * r_j / ( muelq / fields%density%values(1,1,k) )
       N_St = ( r_k / r_j )**2 * rho_liq * N_Re / ( 9.0_real64 * fields%density%values(1,1,k) )

       v_impact        = ABS(cell_particles(i,j,k)%particles(j_int)%w_sedi-cell_particles(i,j,k)%particles(k_int)%w_sedi)*f_v_impact(N_Re,N_St)
       CALL get_growth_coefficients(fields%tabs_LCM%values(i,j,k),fields%pressure%values(1,1,k),therco_local,diffelq_local)
       T_surface_local = T_surface(fields%tabs_LCM%values(i,j,k),fields%qv_LCM%values(i,j,k),fields%pressure%values(1,1,k),therco_local,diffelq_local)
       rho_rime        = rho_rime_HP85(T_surface_local,v_impact,r_k)

       IF ( phi_j .LE. 0.8_real64  .OR.  ( phi_j .GT. 1.0_real64  .AND.  phi_j .LE. 1.25_real64 ) )  THEN
!
!--       New apparent density of rimed particle, (49) in Shima et al. (2020)
          rho_apparent = ( x_j + x_k ) / ( V_j + x_k / rho_rime )
!
!--       A axis of rimed particle, (108) in Shima et al. (2020)
          aaxis = MAX( cell_particles(i,j,k)%particles(j_int)%axis_a, r_k * ( rho_liq / rho_rime )**0.33333333_real64 )
!
!--       C axis of rimed particle, (51) in Shima et al. (2020)
          caxis = ( V_j + x_k / rho_rime ) / ( 4.0_real64 * pi / 3.0_real64 * cell_particles(i,j,k)%particles(j_int)%axis_a**2 )

       ELSE
!
!--       New apparent density of rimed particle, (52) in Shima et al. (2020)
          rho_apparent = ( x_j + x_k ) / ( V_j + x_k / rho_rime )
!
!--       C axis of rimed particle, (109) in Shima et al. (2020)
          caxis = MAX( cell_particles(i,j,k)%particles(j_int)%axis_c, r_k * ( rho_liq / rho_rime )**0.33333333_real64 )
!
!--       A axis of rimed particle, (53) in Shima et al. (2020)
          aaxis = SQRT( ( V_j + x_k / rho_rime ) / ( 4.0_real64 * pi / 3.0_real64 * cell_particles(i,j,k)%particles(j_int)%axis_c ) )

       ENDIF

    ENDIF
!
!-- Compute mass of superdroplets n and m
    xn = cell_particles(i,j,k)%particles(n)%mass_water / cell_particles(i,j,k)%particles(n)%weight
    xm = cell_particles(i,j,k)%particles(m)%mass_water / cell_particles(i,j,k)%particles(m)%weight
!
!-- Compute aerosol mass of superdroplet n and m
    xsn = cell_particles(i,j,k)%particles(n)%mass_aero / cell_particles(i,j,k)%particles(n)%weight
    xsm = cell_particles(i,j,k)%particles(m)%mass_aero / cell_particles(i,j,k)%particles(m)%weight
!
!-- Compute IN surface area of superdroplets n and m
    xin = cell_particles(i,j,k)%particles(n)%in_surface_area / cell_particles(i,j,k)%particles(n)%weight
    xim = cell_particles(i,j,k)%particles(m)%in_surface_area / cell_particles(i,j,k)%particles(m)%weight
!
!-- Compute rimed water mass of superdroplet n and m
    xrn = cell_particles(i,j,k)%particles(n)%rimed_mass / cell_particles(i,j,k)%particles(n)%weight
    xrm = cell_particles(i,j,k)%particles(m)%rimed_mass / cell_particles(i,j,k)%particles(m)%weight
!
!-- If n = j, ice particle (n) collects liquid droplet (m): number monomers equals number monomers of n; rime mass is sum of rime mass of n plus water mass of m
!-- If m = j, liquid droplet (n) collects ice particle (m): number monomers equals number monomers of m; rime mass is sum of water mass of n plus rime mass of m
    IF ( cell_particles(i,j,k)%particles(n)%weight .LT. cell_particles(i,j,k)%particles(m)%weight )  THEN

       cell_particles(i,j,k)%particles(n)%mass_water  = REAL( cell_particles(i,j,k)%particles(n)%mass_water + cell_particles(i,j,k)%particles(n)%weight * xm, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%mass_water  = REAL( cell_particles(i,j,k)%particles(m)%mass_water - cell_particles(i,j,k)%particles(n)%weight * xm, KIND=real64 )

       cell_particles(i,j,k)%particles(n)%mass_aero  = REAL( cell_particles(i,j,k)%particles(n)%mass_aero + cell_particles(i,j,k)%particles(n)%weight * xsm, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%mass_aero  = REAL( cell_particles(i,j,k)%particles(m)%mass_aero - cell_particles(i,j,k)%particles(n)%weight * xsm, KIND=real64 )

       cell_particles(i,j,k)%particles(n)%in_surface_area = &
       REAL( cell_particles(i,j,k)%particles(n)%in_surface_area + cell_particles(i,j,k)%particles(n)%weight * xim * p_crit, KIND=real64)
       cell_particles(i,j,k)%particles(m)%in_surface_area  = &
       REAL( cell_particles(i,j,k)%particles(m)%in_surface_area - cell_particles(i,j,k)%particles(n)%weight * xim * p_crit, KIND=real64)

       cell_particles(i,j,k)%particles(m)%weight = cell_particles(i,j,k)%particles(m)%weight - cell_particles(i,j,k)%particles(n)%weight * p_crit

       cell_particles(i,j,k)%particles(n)%cold_fraction = 1.0_real64 !Update cold fraction. Does nothing if n = j
      !
      !--    If true, particle n has or will get IN due to this interaction
      IF (ABS(cell_particles(i,j,k)%particles(m)%particle_type) .EQ. 2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         cell_particles(i,j,k)%particles(n)%particle_type = -2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         IF (.not. config_state%flag_escapein) THEN
            DO intype = 1,4
               sfc_in = cell_particles(i,j,k)%particles(n)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
               cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
            END DO
         ELSE
            cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, cell_particles(i,j,k)%particles(m)%freezing_temperature)
         ENDIF
      ELSE
         cell_particles(i,j,k)%particles(n)%particle_type = -1*ABS(cell_particles(i,j,k)%particles(n)%particle_type)
      ENDIF
!--    Update of monomer number
       IF ( n .EQ. j_int )  THEN
          cell_particles(i,j,k)%particles(n)%n_monomer = cell_particles(i,j,k)%particles(n)%n_monomer
       ELSE
          cell_particles(i,j,k)%particles(n)%n_monomer = cell_particles(i,j,k)%particles(m)%n_monomer
       ENDIF

!
!--    Update of axes and densities
       cell_particles(i,j,k)%particles(n)%density  = REAL( rho_apparent, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%axis_a  = REAL( aaxis, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%axis_c  = REAL( caxis, KIND=real64 )
!
!--    Update of rimed water mass
       IF ( n .EQ. j_int )  THEN
          cell_particles(i,j,k)%particles(n)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(n)%rimed_mass + cell_particles(i,j,k)%particles(n)%weight * xm, KIND=real64 ) != cell_particles(i,j,k)%particles(n)%weight * ( xrn + xm )
          dqf = cell_particles(i,j,k)%particles(n)%weight * xm
         !Check rime splintering
         IF (config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmax) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmid) .and. (r_k .ge. 12.0e-6_real64)) THEN !Do rime splintering if temperature between -3 and -5 degrees Celsius and droplet size > 24 um
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmax) / (-2._real64), 0.0_real64) * cell_particles(i,j,k)%particles(n)%weight * xm / critmass
            Nfrag = INT(realnfrag, KIND=8)
            ! Cell-local MINLOC returns the particle index directly; correct SAM's extra offset.
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               !IF (cell_particles(i,j,k)%particles(MinN)%mass_water / cell_particles(i,j,k)%particles(MinN)%weight .gt. 10.0*fragmass) THEN
                  !print*, "LCM WARNING! Matching particle mass is much larger than rime splinter mass! Relative mismatch is ", cell_particles(i,j,k)%particles(MinN)%mass_water / cell_particles(i,j,k)%particles(MinN)%weight / fragmass
               !ENDIF
               cell_particles(i,j,k)%particles(n)%mass_water = cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(n)%rimed_mass = cell_particles(i,j,k)%particles(n)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(n)%density = ((cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(n)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(n)%mass_water
               remphi = cell_particles(i,j,k)%particles(n)%axis_c / cell_particles(i,j,k)%particles(n)%axis_a
               remphi = (cell_particles(i,j,k)%particles(n)%weight * (cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(n)%weight = INT(cell_particles(i,j,k)%particles(n)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(n)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(n)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(n)%axis_c = cell_particles(i,j,k)%particles(n)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag

         ELSEIF(config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmid) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmin) .and. (r_k .ge. 12.0e-6_real64)) THEN !Ditto for temperature between -5 and -8 degrees Celsius
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmin) / (3._real64), 0.0_real64) * cell_particles(i,j,k)%particles(n)%weight * xm / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               !IF (cell_particles(i,j,k)%particles(MinN)%mass_water / cell_particles(i,j,k)%particles(MinN)%weight .gt. 10.0*fragmass) THEN
                  !print*, "LCM WARNING! Matching particle mass is much larger than rime splinter mass! Relative mismatch is ", cell_particles(i,j,k)%particles(MinN)%mass_water / cell_particles(i,j,k)%particles(MinN)%weight / fragmass
               !ENDIF
               cell_particles(i,j,k)%particles(n)%mass_water = cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(n)%rimed_mass = cell_particles(i,j,k)%particles(n)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
               !No update of freezing temperature or IN/CCN mass; assume pure water in fragments
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(n)%density = ((cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(n)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(n)%mass_water
               remphi = cell_particles(i,j,k)%particles(n)%axis_c / cell_particles(i,j,k)%particles(n)%axis_a
               remphi = (cell_particles(i,j,k)%particles(n)%weight * (cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(n)%weight = INT(cell_particles(i,j,k)%particles(n)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(n)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(n)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(n)%axis_c = cell_particles(i,j,k)%particles(n)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag
         ENDIF

       ELSE
          cell_particles(i,j,k)%particles(n)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(n)%weight * xn + cell_particles(i,j,k)%particles(n)%weight * xrm, KIND=real64 ) != cell_particles(i,j,k)%particles(n)%weight * ( xn + xrm )
          cell_particles(i,j,k)%particles(m)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(m)%rimed_mass - cell_particles(i,j,k)%particles(n)%weight * xrm, KIND=real64 )
          cell_particles(i,j,k)%particles(n)%cold_fraction = 1.0_real64
          dqf = cell_particles(i,j,k)%particles(n)%weight * xn

      !Check rime splintering
         IF (config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmax) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmid) .and. (r_k .ge. 12.0e-6_real64)) THEN !Do rime splintering if temperature between -3 and -5 degrees Celsius and droplet size > 24 um
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmax) / (-2._real64), 0.0_real64) * cell_particles(i,j,k)%particles(n)%weight * xn / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               !IF (cell_particles(i,j,k)%particles(MinN)%mass_water / cell_particles(i,j,k)%particles(MinN)%weight .gt. 10.0*fragmass) THEN
                  !print*, "LCM WARNING! Matching particle mass is much larger than rime splinter mass! Relative mismatch is ", cell_particles(i,j,k)%particles(MinN)%mass_water / cell_particles(i,j,k)%particles(MinN)%weight / fragmass
               !ENDIF
               cell_particles(i,j,k)%particles(n)%mass_water = cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(n)%rimed_mass = cell_particles(i,j,k)%particles(n)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(n)%density = ((cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(n)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(n)%mass_water
               remphi = cell_particles(i,j,k)%particles(n)%axis_c / cell_particles(i,j,k)%particles(n)%axis_a
               remphi = (cell_particles(i,j,k)%particles(n)%weight * (cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(n)%weight = INT(cell_particles(i,j,k)%particles(n)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(n)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(n)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(n)%axis_c = cell_particles(i,j,k)%particles(n)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag

         ELSEIF(config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmid) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmin) .and. (r_k .ge. 12.0e-6_real64)) THEN !Ditto for temperature between -5 and -8 degrees Celsius
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmin) / (3._real64), 0.0_real64) * cell_particles(i,j,k)%particles(n)%weight * xm / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(n)%mass_water = cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(n)%rimed_mass = cell_particles(i,j,k)%particles(n)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
               !No update of freezing temperature or IN/CCN mass; assume pure water in fragments
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(n)%density = ((cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(n)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(n)%mass_water
               remphi = cell_particles(i,j,k)%particles(n)%axis_c / cell_particles(i,j,k)%particles(n)%axis_a
               remphi = (cell_particles(i,j,k)%particles(n)%weight * (cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(n)%weight = INT(cell_particles(i,j,k)%particles(n)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(n)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(n)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(n)%axis_c = cell_particles(i,j,k)%particles(n)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag
         ENDIF

       ENDIF

    ELSEIF ( cell_particles(i,j,k)%particles(m)%weight .LT. cell_particles(i,j,k)%particles(n)%weight )  THEN

       cell_particles(i,j,k)%particles(m)%mass_water = REAL( cell_particles(i,j,k)%particles(m)%mass_water + cell_particles(i,j,k)%particles(m)%weight * xn, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%mass_water = REAL( cell_particles(i,j,k)%particles(n)%mass_water - cell_particles(i,j,k)%particles(m)%weight * xn, KIND=real64 )

       cell_particles(i,j,k)%particles(m)%mass_aero = REAL( cell_particles(i,j,k)%particles(m)%mass_aero + cell_particles(i,j,k)%particles(m)%weight * xsn, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%mass_aero = REAL( cell_particles(i,j,k)%particles(n)%mass_aero - cell_particles(i,j,k)%particles(m)%weight * xsn, KIND=real64 )

       cell_particles(i,j,k)%particles(m)%in_surface_area = &
       REAL (cell_particles(i,j,k)%particles(m)%in_surface_area + cell_particles(i,j,k)%particles(m)%weight * xin * p_crit, KIND=real64)
       cell_particles(i,j,k)%particles(n)%in_surface_area = &
       REAL (cell_particles(i,j,k)%particles(n)%in_surface_area - cell_particles(i,j,k)%particles(m)%weight * xin * p_crit, KIND=real64)

       cell_particles(i,j,k)%particles(n)%weight = cell_particles(i,j,k)%particles(n)%weight - cell_particles(i,j,k)%particles(m)%weight * p_crit
       cell_particles(i,j,k)%particles(m)%cold_fraction = 1.0_real64 !Update cold fraction - does nothing if m = j
      !
      !--    If true, particle m has or will get IN due to this interaction
      IF (ABS(cell_particles(i,j,k)%particles(n)%particle_type) .EQ. 2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         cell_particles(i,j,k)%particles(m)%particle_type = -2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
         IF (.not. config_state%flag_escapein) THEN
            DO intype = 1,4
               sfc_in = cell_particles(i,j,k)%particles(m)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(m)%weight, KIND=real64)
               cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
            END DO
         ELSE
            cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, cell_particles(i,j,k)%particles(m)%freezing_temperature)
         ENDIF
      ELSE
         cell_particles(i,j,k)%particles(m)%particle_type = -1*ABS(cell_particles(i,j,k)%particles(m)%particle_type)
      ENDIF
!
!--    Update of monomer number
       IF ( m .EQ. j_int )  THEN
          cell_particles(i,j,k)%particles(m)%n_monomer = cell_particles(i,j,k)%particles(m)%n_monomer
       ELSE
          cell_particles(i,j,k)%particles(m)%n_monomer = cell_particles(i,j,k)%particles(n)%n_monomer
       ENDIF
!
!--    Update of axes and densities
       cell_particles(i,j,k)%particles(m)%density  = REAL( rho_apparent, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%axis_a  = REAL( aaxis, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%axis_c  = REAL( caxis, KIND=real64 )
!
!--    Update of rimed water mass
       IF ( m .EQ. j_int )  THEN
          cell_particles(i,j,k)%particles(m)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(m)%rimed_mass + cell_particles(i,j,k)%particles(m)%weight * xn, KIND=real64 ) != cell_particles(i,j,k)%particles(m)%weight * ( xrm + xn )
          dqf = cell_particles(i,j,k)%particles(m)%weight * xn

         !Check rime splintering
         IF (config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmax) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmid) .and. (r_k .ge. 12.0e-6_real64)) THEN !Do rime splintering if temperature between -3 and -5 degrees Celsius and droplet size > 24 um
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmax) / (-2._real64), 0.0_real64) * cell_particles(i,j,k)%particles(m)%weight * xn / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(m)%mass_water = cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(m)%rimed_mass = cell_particles(i,j,k)%particles(m)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(m)%density = ((cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(m)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(m)%mass_water
               remphi = cell_particles(i,j,k)%particles(m)%axis_c / cell_particles(i,j,k)%particles(m)%axis_a
               remphi = (cell_particles(i,j,k)%particles(m)%weight * (cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(m)%weight = INT(cell_particles(i,j,k)%particles(m)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(m)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(m)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(m)%axis_c = cell_particles(i,j,k)%particles(m)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag

         ELSEIF(config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmid) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmin) .and. (r_k .ge. 12.0e-6_real64)) THEN !Ditto for temperature between -5 and -8 degrees Celsius
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmin) / (3._real64), 0.0_real64) * cell_particles(i,j,k)%particles(m)%weight * xn / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(m)%mass_water = cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(m)%rimed_mass = cell_particles(i,j,k)%particles(m)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
               !No update of freezing temperature or IN/CCN mass; assume pure water in fragments
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(m)%density = ((cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(m)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(m)%mass_water
               remphi = cell_particles(i,j,k)%particles(m)%axis_c / cell_particles(i,j,k)%particles(m)%axis_a
               remphi = (cell_particles(i,j,k)%particles(m)%weight * (cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(m)%weight = INT(cell_particles(i,j,k)%particles(m)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(m)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(m)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(m)%axis_c = cell_particles(i,j,k)%particles(m)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag
         ENDIF
       ELSE
          cell_particles(i,j,k)%particles(m)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(m)%weight * xm + cell_particles(i,j,k)%particles(m)%weight * xrn, KIND=real64 ) != cell_particles(i,j,k)%particles(m)%weight * ( xm + xrn )
          cell_particles(i,j,k)%particles(n)%rimed_mass  = REAL( cell_particles(i,j,k)%particles(n)%rimed_mass - cell_particles(i,j,k)%particles(m)%weight * xrn, KIND=real64 )
          cell_particles(i,j,k)%particles(m)%cold_fraction = 1.0_real64
          dqf = cell_particles(i,j,k)%particles(m)%weight * xm

         !Check rime splintering
         IF (config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmax) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmid) .and. (r_k .ge. 12.0e-6_real64)) THEN !Do rime splintering if temperature between -3 and -5 degrees Celsius and droplet size > 24 um
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmax) / (-2._real64), 0.0_real64) * cell_particles(i,j,k)%particles(m)%weight * xm / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(m)%mass_water = cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(m)%rimed_mass = cell_particles(i,j,k)%particles(m)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(m)%density = ((cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(m)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(m)%mass_water
               remphi = cell_particles(i,j,k)%particles(m)%axis_c / cell_particles(i,j,k)%particles(m)%axis_a
               remphi = (cell_particles(i,j,k)%particles(m)%weight * (cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(m)%weight = INT(cell_particles(i,j,k)%particles(m)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(m)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(m)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(m)%axis_c = cell_particles(i,j,k)%particles(m)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag

         ELSEIF(config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmid) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmin) .and. (r_k .ge. 12.0e-6_real64)) THEN !Ditto for temperature between -5 and -8 degrees Celsius
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmin) / (3._real64), 0.0_real64) * cell_particles(i,j,k)%particles(m)%weight * xn / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(m)%mass_water = cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(m)%rimed_mass = cell_particles(i,j,k)%particles(m)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
               !No update of freezing temperature or IN/CCN mass; assume pure water in fragments
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(m)%density = ((cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(m)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(m)%mass_water
               remphi = cell_particles(i,j,k)%particles(m)%axis_c / cell_particles(i,j,k)%particles(m)%axis_a
               remphi = (cell_particles(i,j,k)%particles(m)%weight * (cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(m)%weight = INT(cell_particles(i,j,k)%particles(m)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(m)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(m)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(m)%axis_c = cell_particles(i,j,k)%particles(m)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag
         ENDIF
       ENDIF

!
!-- If the weighting factors are equal or the droplets of the same superdroplet collide,
!-- the resultant droplet and aerosol mass is distributed evenly on the two interacting
!-- computational particles.
    ELSEIF ( cell_particles(i,j,k)%particles(n)%weight .EQ. cell_particles(i,j,k)%particles(m)%weight )  THEN

       cell_particles(i,j,k)%particles(n)%weight = FLOOR( cell_particles(i,j,k)%particles(n)%weight / 2.0_real64, KIND=8 )
       cell_particles(i,j,k)%particles(m)%weight = cell_particles(i,j,k)%particles(m)%weight - cell_particles(i,j,k)%particles(n)%weight

       cell_particles(i,j,k)%particles(n)%mass_water = ( xn + xm ) * cell_particles(i,j,k)%particles(n)%weight
       cell_particles(i,j,k)%particles(m)%mass_water = ( xn + xm ) * cell_particles(i,j,k)%particles(m)%weight

       cell_particles(i,j,k)%particles(n)%mass_aero = ( xsn + xsm ) * cell_particles(i,j,k)%particles(n)%weight
       cell_particles(i,j,k)%particles(m)%mass_aero = ( xsn + xsm ) * cell_particles(i,j,k)%particles(m)%weight

       cell_particles(i,j,k)%particles(n)%in_surface_area = (xin + xim) * cell_particles(i,j,k)%particles(n)%weight
       cell_particles(i,j,k)%particles(m)%in_surface_area = (xin + xim) * cell_particles(i,j,k)%particles(m)%weight
      !
      !--    If true, particle n and m will get IN due to this interaction
         IF ( ABS(cell_particles(i,j,k)%particles(n)%particle_type) .EQ. 2  .OR.  ABS(cell_particles(i,j,k)%particles(m)%particle_type) .EQ. 2 )  THEN ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
            cell_particles(i,j,k)%particles(n)%particle_type = -2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
            cell_particles(i,j,k)%particles(m)%particle_type = -2 ! > 0: liquid, < 0: ice; |2|: with IN, |1|: without IN
            IF (.not. config_state%flag_escapein) THEN
               DO intype = 1,4
                  sfc_in = cell_particles(i,j,k)%particles(n)%in_surface_area(intype) / REAL(cell_particles(i,j,k)%particles(n)%weight, KIND=real64)
                  cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
                  cell_particles(i,j,k)%particles(m)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(m)%freezing_temperature, t_frz(intype, sfc_in, parallel_state%parallel%rank+1))
               ENDDO
            ELSE
               cell_particles(i,j,k)%particles(n)%freezing_temperature = MAX(cell_particles(i,j,k)%particles(n)%freezing_temperature, cell_particles(i,j,k)%particles(m)%freezing_temperature)
               cell_particles(i,j,k)%particles(m)%freezing_temperature = cell_particles(i,j,k)%particles(n)%freezing_temperature
            ENDIF
         ELSE
         !Both particles homogeneously nuclated
            cell_particles(i,j,k)%particles(n)%particle_type = -1
            cell_particles(i,j,k)%particles(m)%particle_type = -1
         ENDIF
!
!--    Update of monomer number
       IF ( n .EQ. j_int )  THEN
          cell_particles(i,j,k)%particles(n)%n_monomer = cell_particles(i,j,k)%particles(n)%n_monomer
          cell_particles(i,j,k)%particles(m)%n_monomer = cell_particles(i,j,k)%particles(n)%n_monomer
       ELSE
          cell_particles(i,j,k)%particles(n)%n_monomer = cell_particles(i,j,k)%particles(m)%n_monomer
          cell_particles(i,j,k)%particles(m)%n_monomer = cell_particles(i,j,k)%particles(m)%n_monomer
       ENDIF
!
!--    Update of rimed water mass
       IF ( n .EQ. j_int )  THEN
          cell_particles(i,j,k)%particles(m)%rimed_mass  = ( xrn + xm ) * cell_particles(i,j,k)%particles(n)%weight
          cell_particles(i,j,k)%particles(n)%rimed_mass  = ( xrn + xm ) * cell_particles(i,j,k)%particles(m)%weight
          dqf = xm * ( cell_particles(i,j,k)%particles(m)%weight + cell_particles(i,j,k)%particles(n)%weight )

         !Check rime splintering
         IF (config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmax) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmid) .and. (r_k .ge. 12.0e-6_real64)) THEN !Do rime splintering if temperature between -3 and -5 degrees Celsius and droplet size > 24 um
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmax) / (-2._real64), 0.0_real64) * 2.0_real64 * cell_particles(i,j,k)%particles(n)%weight * xm / critmass !Double this since we've previously halved particle n's multiplicity.
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(n)%mass_water = cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(n)%rimed_mass = cell_particles(i,j,k)%particles(n)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(n)%density = ((cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(n)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(n)%mass_water
               remphi = cell_particles(i,j,k)%particles(n)%axis_c / cell_particles(i,j,k)%particles(n)%axis_a
               remphi = (cell_particles(i,j,k)%particles(n)%weight * (cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(n)%weight = INT(cell_particles(i,j,k)%particles(n)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(n)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(n)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(n)%axis_c = cell_particles(i,j,k)%particles(n)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag

         ELSEIF(config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmid) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmin) .and. (r_k .ge. 12.0e-6_real64)) THEN !Ditto for temperature between -5 and -8 degrees Celsius
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmin) / (3._real64), 0.0_real64) * 2.0_real64 * cell_particles(i,j,k)%particles(n)%weight * xm / critmass !Double this since we've previously halved particle n's multiplicity.
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(n)%mass_water = cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(n)%rimed_mass = cell_particles(i,j,k)%particles(n)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
               !No update of freezing temperature or IN/CCN mass; assume pure water in fragments
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(n)%density = ((cell_particles(i,j,k)%particles(n)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(n)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(n)%mass_water
               remphi = cell_particles(i,j,k)%particles(n)%axis_c / cell_particles(i,j,k)%particles(n)%axis_a
               remphi = (cell_particles(i,j,k)%particles(n)%weight * (cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%axis_c * cell_particles(i,j,k)%particles(n)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(n)%weight = INT(cell_particles(i,j,k)%particles(n)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(n)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(n)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(n)%weight * cell_particles(i,j,k)%particles(n)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(n)%axis_c = cell_particles(i,j,k)%particles(n)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag
         ENDIF
       ELSE
          cell_particles(i,j,k)%particles(m)%rimed_mass  = ( xrm + xn ) * cell_particles(i,j,k)%particles(n)%weight
          cell_particles(i,j,k)%particles(n)%rimed_mass  = ( xrm + xn ) * cell_particles(i,j,k)%particles(m)%weight
          dqf = xn * ( cell_particles(i,j,k)%particles(m)%weight + cell_particles(i,j,k)%particles(n)%weight )

         !Check rime splintering
         IF (config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmax) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmid) .and. (r_k .ge. 12.0e-6_real64)) THEN !Do rime splintering if temperature between -3 and -5 degrees Celsius and droplet size > 24 um
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmax) / (-2._real64), 0.0_real64) * 2.0_real64 * cell_particles(i,j,k)%particles(m)%weight * xn / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(m)%mass_water = cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(m)%rimed_mass = cell_particles(i,j,k)%particles(m)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(m)%density = ((cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(m)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(m)%mass_water
               remphi = cell_particles(i,j,k)%particles(m)%axis_c / cell_particles(i,j,k)%particles(m)%axis_a
               remphi = (cell_particles(i,j,k)%particles(m)%weight * (cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(m)%weight = INT(cell_particles(i,j,k)%particles(m)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(m)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(m)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(m)%axis_c = cell_particles(i,j,k)%particles(m)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag

         ELSEIF(config_state%switch_rs .and. (fields%tabs_LCM%values(i,j,k) .le. rstmid) .and. (fields%tabs_LCM%values(i,j,k) .ge. rstmin) .and. (r_k .ge. 12.0e-6_real64)) THEN !Ditto for temperature between -5 and -8 degrees Celsius
            realnfrag = MAX((fields%tabs_LCM%values(i,j,k) - rstmin) / (3._real64), 0.0_real64) * 2.0_real64 * cell_particles(i,j,k)%particles(m)%weight * xn / critmass
            Nfrag = INT(realnfrag, KIND=8)
            MinN = MINLOC(cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%mass_water, mask = (cell_particles(i,j,k)%particles(1:cell_particles(i,j,k)%count)%particle_type .lt. 0), dim = 1) !Assign splinters to smallest ice particle in gridbox
            IF (MinN .gt. 0) THEN !Matching particle found in gridbox
               cell_particles(i,j,k)%particles(m)%mass_water = cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%mass_water = cell_particles(i,j,k)%particles(MinN)%mass_water + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(m)%rimed_mass = cell_particles(i,j,k)%particles(m)%rimed_mass - REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%rimed_mass = cell_particles(i,j,k)%particles(MinN)%rimed_mass + REAL(Nfrag * fragmass, KIND=real64)
               cell_particles(i,j,k)%particles(MinN)%weight = INT(cell_particles(i,j,k)%particles(MinN)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(MinN)%axis_c = (3.0_real64 * cell_particles(i,j,k)%particles(MinN)%mass_water  / (4.0_real64 * cell_particles(i,j,k)%particles(MinN)%weight * rho_ice * pi))**(1._real64/3._real64) !Set all particles to be isomorphic; should be okay if small
               cell_particles(i,j,k)%particles(MinN)%axis_a = cell_particles(i,j,k)%particles(MinN)%axis_c
               cell_particles(i,j,k)%particles(MinN)%density = rho_ice
               !No update of freezing temperature or IN/CCN mass; assume pure water in fragments
            ELSE !No matching particle found - assign to particle n
               cell_particles(i,j,k)%particles(m)%density = ((cell_particles(i,j,k)%particles(m)%mass_water - REAL(Nfrag * fragmass, KIND=real64))*cell_particles(i,j,k)%particles(m)%density + REAL(Nfrag * fragmass, KIND=real64)*rho_ice) / cell_particles(i,j,k)%particles(m)%mass_water
               remphi = cell_particles(i,j,k)%particles(m)%axis_c / cell_particles(i,j,k)%particles(m)%axis_a
               remphi = (cell_particles(i,j,k)%particles(m)%weight * (cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2)*remphi + Nfrag * fragradius**3 * 1.0_real64) / (cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%axis_c * cell_particles(i,j,k)%particles(m)%axis_a**2 + Nfrag * fragradius**3)
               cell_particles(i,j,k)%particles(m)%weight = INT(cell_particles(i,j,k)%particles(m)%weight + Nfrag, KIND=8)
               cell_particles(i,j,k)%particles(m)%axis_a = (3.0_real64 * cell_particles(i,j,k)%particles(m)%mass_water / (remphi * 4.0_real64 * pi * cell_particles(i,j,k)%particles(m)%weight * cell_particles(i,j,k)%particles(m)%density))**(1._real64/3._real64)
               cell_particles(i,j,k)%particles(m)%axis_c = cell_particles(i,j,k)%particles(m)%axis_a*remphi
            ENDIF
            fields%rime_splinter_number%values(i,j,k) = fields%rime_splinter_number%values(i,j,k) + Nfrag
            fields%rs_prof%values(1,1,k) = fields%rs_prof%values(1,1,k) + Nfrag
         ENDIF
       ENDIF
!
!--    Update of axes and densities
       cell_particles(i,j,k)%particles(m)%density  = REAL( rho_apparent, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%density  = REAL( rho_apparent, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%axis_a  = REAL( aaxis, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%axis_a  = REAL( aaxis, KIND=real64 )
       cell_particles(i,j,k)%particles(m)%axis_c  = REAL( caxis, KIND=real64 )
       cell_particles(i,j,k)%particles(n)%axis_c  = REAL( caxis, KIND=real64 )

!--    Update cold fraction of both particles
       cell_particles(i,j,k)%particles(n)%cold_fraction = 1.0_real64
       cell_particles(i,j,k)%particles(m)%cold_fraction = 1.0_real64

    ENDIF
!
!--    Riming and freezing profile
       fields%rim_prof%values(1,1,k) = fields%rim_prof%values(1,1,k) + dqf
       fields%frz_prof%values(1,1,k) = fields%frz_prof%values(1,1,k) + dqf
       fields%riming_mass%values(i,j,k) = fields%riming_mass%values(i,j,k) + dqf
!
!-- Compute change of temperature due to freezing
    fields%tabs_LCM%values(i,j,k)             = fields%tabs_LCM%values(i,j,k) + ( fac_fus * dqf ) / ( REAL(grid_state%dV(k), KIND=real64) * fields%density%values(1,1,k) )
    fields%absolute_supersaturation%values(i,j,k)      = fields%qv_LCM%values(i,j,k) - qsatw( fields%tabs_LCM%values(i,j,k), fields%pressure%values(1,1,k) ) !absolute supersaturation
    fields%last_temperature%values(i,j,k)   = fields%tabs_LCM%values(i,j,k) ! temperature at last timestep

    fields%relative_supersaturation%values(i,j,k)    = fields%absolute_supersaturation%values(i,j,k) / qsatw( fields%tabs_LCM%values(i,j,k), fields%pressure%values(1,1,k) ) !relative supersaturation

 END SUBROUTINE update_riming

 REAL(real64) FUNCTION T_surface(T_int,q_int,p_int,therco,diffelq)
!
!-- Estimate surface temperature of rimed ice crystal (no gas kinetic effects)
    USE iso_fortran_env, ONLY: real64
    USE lcm_parameters, ONLY: lsub => latent_heat_sublimation, rv, rgas
    USE lcm_saturation, ONLY: esati

    IMPLICIT NONE

    REAL(real64), INTENT(IN)  :: T_int, q_int, p_int,therco,diffelq
    REAL(real64)              :: esati_pre, e_a, supersat_ice, C_ice_pre, drho
!
!-- Get ambient supersaturation with respect to ice
    esati_pre    = esati( T_int )
    ! Saturation vapor pressure and ambient pressure are both Pa.
    e_a          = q_int * p_int / ( q_int + rgas / rv )
    supersat_ice = e_a / esati_pre - 1.0_real64
!
!-- Prefactor in diffusional growth equation
    C_ice_pre  = 1.0_real64 / ( rv * T_int / ( esati_pre * diffelq ) +  &
                         ( lsub / ( rv * T_int ) - 1.0_real64 ) * lsub /        &
                         ( therco * T_int )                              &
                      )
!
!-- Excess water vapor density abover surface (without gas kinetic effects)
    drho = C_ice_pre * supersat_ice / diffelq ! because dmdt = 4 * pi * C_pre * diff_coeff * f_vent * drho = 4 * pi * C_pre * G_pre * f_vent * supersat_ice <==> drho = G_pre * supersat_ice / diff_coeff
!
!-- Surface temperature
    T_surface = T_int + lsub * diffelq / therco * drho
    RETURN

 END FUNCTION T_surface

 REAL(real64) FUNCTION f_v_impact(N_Re, N_St)
    USE iso_fortran_env, ONLY: real64
!
!-- Calculate impact velocity of liquid droplets on ice crystal (riming) following Rasmussen and Heymsfield (1985, JAS)
    IMPLICIT NONE

    REAL(real64), INTENT(IN) :: N_Re, N_St
    REAL(real64)             :: f_v_impact_300, f_v_impact_100,        &
                        f_v_impact_30, f_v_impact_10, WW


    WW = LOG10(N_St)

    IF ( N_Re .GT. 300.0_real64 )  THEN

       f_v_impact = 0.356_real64  + 0.4738_real64 * WW - 0.1233_real64  * WW**2 - 0.1618_real64 * WW**3 + 0.08087_real64 * WW**4
       IF ( N_St .GT. 10.0_real64 )  f_v_impact = 0.63_real64
       IF ( N_St .LT. 0.1_real64 )   f_v_impact = 0.0_real64

    ELSEIF ( N_Re .GT. 100.0_real64  .AND.  N_Re .LE. 300.0_real64 )  THEN

       f_v_impact_300 = 0.356_real64  + 0.4738_real64 * WW - 0.1233_real64  * WW**2 - 0.1618_real64 * WW**3 + 0.08087_real64 * WW**4
       IF ( N_St .GT. 10.0_real64 )  f_v_impact_300 = 0.63_real64
       IF ( N_St .LT. 0.1_real64 )   f_v_impact_300 = 0.0_real64

       f_v_impact_100 = 0.3272_real64 + 0.4907_real64 * WW - 0.09452_real64 * WW**2 - 0.1906_real64 * WW**3 + 0.07105_real64 * WW**4
       IF ( N_St .GT. 10.0_real64 )  f_v_impact_100 = 0.61_real64
       IF ( N_St .LT. 0.1_real64 )   f_v_impact_100 = 0.0_real64

       f_v_impact = f_v_impact_100 + ( f_v_impact_300 - f_v_impact_100 ) / 200.0_real64  * ( N_Re - 100.0_real64 )

    ELSEIF ( N_Re .GT. 30.0_real64  .AND.  N_Re .LE. 100.0_real64 )  THEN

       f_v_impact_100 = 0.3272_real64 + 0.4907_real64 * WW - 0.09452_real64 * WW**2 - 0.1906_real64 * WW**3 + 0.07105_real64 * WW**4
       IF ( N_St .GT. 10.0_real64 )  f_v_impact_100 = 0.61_real64
       IF ( N_St .LT. 0.1_real64 )   f_v_impact_100 = 0.0_real64

       f_v_impact_30  = 0.2927_real64 + 0.5085_real64 * WW - 0.03453_real64 * WW**2 - 0.2184_real64 * WW**3 + 0.03595_real64 * WW**4
       IF ( N_St .GT. 10.0_real64 )  f_v_impact_30 = 0.59_real64
       IF ( N_St .LT. 0.1_real64 )   f_v_impact_30 = 0.0_real64

       f_v_impact = f_v_impact_30 + ( f_v_impact_100 - f_v_impact_30 ) / 70.0_real64  * ( N_Re - 30.0_real64 )

    ELSEIF ( N_Re .GT. 10.0_real64  .AND.  N_Re .LE. 30.0_real64 )  THEN

       f_v_impact_30 = 0.3272_real64 + 0.4907_real64 * WW - 0.09452_real64 * WW**2 - 0.1906_real64 * WW**3 + 0.07105_real64 * WW**4
       IF ( N_St .GT. 10.0_real64 )  f_v_impact_30 = 0.59_real64
       IF ( N_St .LT. 0.1_real64 )   f_v_impact_30 = 0.0_real64

       f_v_impact_10 = 0.1701_real64 + 0.7246_real64 * WW + 0.2257_real64  * WW**2 - 1.13_real64   * WW**3 + 0.5756_real64  * WW**4
       IF ( N_St .GT. 10.0_real64 )  f_v_impact_10 = 0.57_real64
       IF ( N_St .LT. 0.4_real64 )   f_v_impact_10 = 0.0_real64

       f_v_impact = f_v_impact_10 + ( f_v_impact_30 - f_v_impact_10 ) / 20.0_real64  * ( N_Re - 10.0_real64 )

    ELSE ! ELSEIF ( N_Re .LE. 10.0 )  THEN

       f_v_impact = 0.1701_real64 + 0.7246_real64 * WW + 0.2257_real64  * WW**2 - 1.13_real64   * WW**3 + 0.5756_real64  * WW**4
       IF ( N_St .GT. 10.0_real64 )  f_v_impact = 0.57_real64
       IF ( N_St .LT. 0.4_real64 )   f_v_impact = 0.0_real64

    ENDIF

    f_v_impact = MAX( f_v_impact, 0.0_real64 )

    RETURN

 END FUNCTION f_v_impact

 REAL(real64) FUNCTION rho_rime_HP85(T_surface_int,v_impact_int,radius_int)
    USE iso_fortran_env, ONLY: real64
!
!-- Rime density following Heymsfield and Pflaum (1985, JAS), Eqns. (13), (15), and (16)
!-- T_parcel, q_parcel, p_env: must be provided
    IMPLICIT NONE

    REAL(real64), INTENT(IN) :: T_surface_int, v_impact_int, radius_int
    REAL(real64)             :: AA
!
!-- Parameter describes impact of rimed particles on density: the larger the droplets, the higher the density; the higher the impact velocity, the higher the density
    AA  = ( -1.0_real64 ) * ( radius_int * 1.0E6_real64 ) * v_impact_int / ( T_surface_int - 273.15_real64 )   ! in [ µm * m/s / °C ] (13)

    IF ( T_surface_int - 273.15_real64 .GT. -5.0_real64  .OR.  AA .GT. 1.60_real64 )  THEN
       AA = MIN( AA, 3.5_real64 )  ! limiter as suggested by Shima et al. (2020) to avoid too small densities for temperatures close to zero, also supported by measurements presented in Pflaum and Pruppacher (1979)
       rho_rime_HP85 = EXP( -0.03115_real64 - 1.7030_real64 * AA + 0.9116_real64 * AA**2 - 0.1224_real64 * AA**3 ) ! (16)
    ELSE
       rho_rime_HP85 = 0.30_real64 * AA**0.44_real64  ! (15)  -> see Fig. 5
    ENDIF
    rho_rime_HP85 = rho_rime_HP85 * 1000.0_real64 ! from g/cm^3 to kg/m^3
    rho_rime_HP85 = MAX( MIN( rho_rime_HP85, 910.0_real64 ), 100.0_real64 ) ! limit values as suggested by Heymsfield and Pflaum (1985, JAS)

    RETURN

 END FUNCTION rho_rime_HP85

 REAL(real64) FUNCTION E_BG74(pp,N_Re,N_St)
    USE iso_fortran_env, ONLY: real64
!
!-- Collision efficiencies by Beard and Grover (1974, JAS)
    USE lcm_parameters, ONLY: pi

    IMPLICIT NONE

    REAL(real64), INTENT(IN) :: pp, N_Re, N_St
    REAL(real64)             :: FF, GG, N_St0, ZZ, HH, y_c0
!
!-- Characteristic Stokes number
    FF    = LOG(N_Re)
    GG    = -0.1007_real64 - 0.358_real64 * FF + 0.0261_real64 * FF**2
    N_St0 = EXP(GG)
!
!-- Collision efficiency
    ZZ     = LOG(N_St/N_St0)
    HH     = 0.1465_real64 + 1.302_real64 * ZZ - 0.607_real64 * ZZ**2 + 0.293_real64 * ZZ**3
    y_c0   = MAX( 2.0_real64 / pi * ATAN(HH), 0.0_real64 )
    E_BG74 = ( y_c0 + pp )**2 / ( 1.0_real64 + pp )**2

    RETURN

 END FUNCTION E_BG74

 REAL(real64) FUNCTION E_EM17_plates(N_Re_in,N_Fr)
    USE iso_fortran_env, ONLY: real64
!
!-- Riming efficiencies for plates by Erfani and Mitchell (2017, ACP)
    IMPLICIT NONE

    REAL(real64), INTENT(IN) :: N_Re_in, N_Fr
    REAL(real64)             :: N_Fr_crit, E_EM17, N_Fr_thres, N_Re
!
!-- Bound Reynolds number
    N_Re = MIN( MAX( N_Re_in, 2.0_real64 ), 120.0_real64 )
!
!-- Critical mixed Froude number
    IF ( N_Re .GT. 1.0_real64  .AND.  N_Re .LE. 10.0_real64 )  THEN
       N_Fr_crit = 1.250_real64 * N_Re**(-0.350_real64)
    ELSEIF ( N_Re .GT. 10.0_real64  .AND.  N_Re .LE. 40.0_real64 )  THEN
       N_Fr_crit = 1.072_real64 * N_Re**(-0.301_real64)
    ELSEIF ( N_Re .GT. 40.0_real64  .AND.  N_Re .LE. 120.0_real64 )  THEN
       N_Fr_crit = 0.356_real64 * N_Re**(-0.003_real64)
    ENDIF
!
!-- Threshold mixed Froude number
    N_Fr_thres = -5.07E-10_real64 * N_Re**5 + 1.73E-7_real64 * N_Re**4 - 2.17E-5_real64 * N_Re**3 + 0.0013_real64 * N_Re**2 - 0.037_real64 * N_Re + 0.8355_real64
!
!-- Collision efficiency
    IF ( N_Fr .GE. 0.01_real64  .AND.  N_Fr .LE. 0.35_real64  .AND.  N_Re .GT. 2.0_real64  .AND.  N_Re .LE. 120.0_real64 )  THEN
       E_EM17 = ( 0.787_real64 * N_Fr**0.988_real64 ) * ( 0.263_real64 * LOG( N_Re ) - 0.264_real64 )
    ELSEIF ( N_Fr .GE. 0.35_real64  .AND.  N_Fr .LE. N_Fr_thres  .AND.  N_Re .GT. 2.0_real64  .AND.  N_Re .LE. 120.0_real64 )  THEN
       E_EM17 = ( 0.7475_real64 * LOG10( N_Fr ) + 0.620_real64 ) * ( 0.263_real64 * LOG( N_Re ) - 0.264_real64 )
    ELSEIF ( N_Fr .GT. N_Fr_thres  .AND.  N_Fr .LT. 35.0_real64  .AND.  N_Re .GE. 1.0_real64  .AND.  N_Re .LE. 120.0_real64 )  THEN
       E_EM17 = SQRT( MAX( 0.0_real64, 1.0_real64 - 1.0_real64 / 5.0_real64 * ( LOG10( N_Fr / N_Fr_crit ) - SQRT(5.0_real64) )**2 ) )
    ELSE
       E_EM17 = 0.0_real64
    ENDIF

    E_EM17_plates = E_EM17

    RETURN

 END FUNCTION E_EM17_plates

 REAL(real64) FUNCTION E_EM17_columns(N_Re_in, N_Fr)
    USE iso_fortran_env, ONLY: real64
!
!-- Riming efficiencies for columns by Erfani and Mitchell (2017, ACP)
    IMPLICIT NONE

    REAL(real64), INTENT(IN) :: N_Re_in, N_Fr
    REAL(real64)             :: N_Fr_crit, N_Fr_thres, rrr, E_EM17, N_Re
!
!-- Bound Reynolds number
    N_Re = MIN( MAX( N_Re_in, 0.2_real64 ), 20.0_real64 )
!
!-- Critical mixed Froude number
    IF ( N_Re .GE. 0.2_real64  .AND.  N_Re .LE. 1.7_real64 )  THEN
       N_Fr_crit = 0.7797_real64 * N_Re**(-0.009_real64)
    ELSEIF ( N_Re .GT. 1.7_real64  .AND.  N_Re .LE. 20.0_real64 )  THEN
       N_Fr_crit = 1.0916_real64 * N_Re**(-0.635_real64)
    ENDIF
!
!-- Threshold mixed Froude number
    IF ( N_Re .GE. 0.2_real64  .AND.  N_Re .LE. 2.0_real64 )  THEN
       N_Fr_thres = 0.0251_real64 * N_Re**2 - 0.0144_real64 * N_Re + 0.811_real64
    ELSEIF ( N_Re .GT. 2.0_real64  .AND.  N_Re .LE. 20.0_real64 )  THEN
       N_Fr_thres = -0.0003_real64 * N_Re**3 + 0.0124_real64 * N_Re**2 - 0.1634_real64 * N_Re + 1.0075_real64
    ENDIF
!
!-- r parameter related to the major radius of the ellipse (typo in Eqn. (19) -> switch lines)
    IF ( N_Re .GE. 0.2_real64  .AND.  N_Re .LE. 1.7_real64 )  THEN
       rrr = 0.7422_real64 * N_Re**0.2111_real64
    ELSEIF ( N_Re .GT. 1.7_real64  .AND.  N_Re .LE. 20.0_real64 )  THEN
       rrr = 0.8025_real64 * N_Re**0.0604_real64
    ENDIF
!
!-- Collision efficiency
    IF ( N_Fr .GE. 0.01_real64  .AND.  N_Fr .LE. N_Fr_thres  .AND.  N_Re .GE. 0.2_real64  .AND.  N_Re .LE. 3.0_real64 )  THEN
       E_EM17 = ( 0.787_real64 * N_Fr**0.988_real64 ) * ( -0.0121_real64 * N_Re**2 + 0.1297_real64 * N_Re + 0.0598_real64 )
    ELSEIF ( N_Fr .GE. 0.01_real64  .AND.  N_Fr .LE. N_Fr_thres  .AND.  N_Re .GT. 3.0_real64  .AND.  N_Re .LE. 20.0_real64 )  THEN
       E_EM17 = ( 0.787_real64 * N_Fr**0.988_real64 ) * ( -0.0005_real64 * N_Re**2 + 0.1028_real64 * N_Re + 0.0359_real64 )
    ELSEIF ( N_Fr .GT. N_Fr_thres  .AND.  N_Fr .LT. 20.0_real64  .AND.  N_Re .GE. 0.2_real64  .AND.  N_Re .LE. 20.0_real64 )  THEN
       E_EM17 = rrr * SQRT( MAX( 0.0_real64, 1.0_real64 - 1.0_real64 / 3.5_real64 * ( LOG10( N_Fr / N_Fr_crit ) - SQRT(3.5_real64) )**2 ) )
    ELSE
       E_EM17 = 0.0_real64
    ENDIF

    E_EM17_columns = E_EM17

    RETURN

 END FUNCTION E_EM17_columns

 SUBROUTINE coll_energy(Ds, Dl, Vs, Vl, CKE, St, Sc, W1, W2, DelSsig)
    USE iso_fortran_env, ONLY: real64
   !Calculate several variables related to particle collision which are used by the breakup calculation routine
   !The definition and calculation of these variables comes from Low and List, 1982:
   !Collision, Coalescence and Breakup of Raindrops. Parts I and II (referred to below as LL82)
   USE lcm_parameters, ONLY: pi
   USE lcm_parameters, ONLY: rho_liq
   IMPLICIT NONE
   REAL(real64), INTENT(IN) :: Ds, Dl, Vs, Vl
   REAL(real64), INTENT(OUT) :: CKE, St, Sc, W1, W2, DelSsig
   REAL(real64)              :: sigma = 0.0728_real64 !Water surface tension, J/m^2
   !Ds is the small particle diameter, in m
   !Dl is the large particle diameter, in m
   !Vs is the small particle terminal velocity, in m/s
   !Vl is the large particle terminal velocity, in m/s
   !CKE is the collision kinetic energy, in J - Eq. 3.1 in LL82 Part I
   !St is the total surface energy of the two particles - Eq. 4.2 in LL82 Part I
   !Sc is the coalesced surface energy of the two particles - Eq. 4.3 in LL82 Part I
   !W1 is the Weber number, the ratio of collision kinetic energy to the coalesced surface energy (unitless) - Eq. 4.33 in LL82 Part II
   !W2 is an alternative Weber number, instead being the ratio of collision kinetic energy to
   !the total surface energy (of the two separate particles) - Eq. 4.42 in LL82 Part II
   !DelSsig is the difference between the Total surface energy and the Coalesced surface energy - Eq. 4.1 in LL82 Part I
   !Sigma is the water surface tension constant of 7.82 * 10**(-2) J/m^2 - LL82 Part I
   !Consider using a temperature-dependent sigma here instead - B. Ascher 30.05.2025

   CKE = (pi*rho_liq / 12) * (Ds**3 * Dl**3) / (Ds**3 + Dl**3)* (Vl - Vs)**2
   St = pi * sigma * (Ds**2 + Dl**2)
   Sc = pi * sigma * (Ds**3 + Dl**3)**(2._real64/3._real64)
   DelSsig = St - Sc
   W1 = CKE / Sc
   W2 = CKE / St

 END SUBROUTINE coll_energy

 REAL(real64) FUNCTION ecoal_seifert(Ds, Dl, Vs, Vl)
    USE iso_fortran_env, ONLY: real64
 !Calculate the coalescence efficiency according to Eq. (1) of Seifert et al. (2005)
 USE lcm_parameters, ONLY: pi
 REAL(real64), INTENT(IN) :: Ds, Dl, Vs, Vl
 REAL(real64), PARAMETER  :: sigma = 76.1_real64-0.155_real64*(293.15_real64-273.15_real64)
 REAL(real64)             :: N_w, U, gg, p, xx, rs
   rs = 50._real64*Ds
   p  = Ds/Dl
   U = 100._real64*abs(Vs-Vl)
   N_w = rs * U**2 / sigma
   gg  = 2**(3._real64/2._real64)/(6._real64*pi) * p**4 * (1._real64+ p) / ((1._real64+p**2)*(1._real64+p**3))
   xx  = N_w**(0.5_real64) * gg
   ecoal_seifert = max(0.767_real64 - 10.14_real64 * xx,0.0_real64)
   RETURN
 END FUnCTION ecoal_seifert


 SUBROUTINE breakup_fractions(Ds, Dl, CKE, St, Sc, W1, W2, DelSsig, Ff, Fs, Fd, Rf, Rs, Rd)
    USE iso_fortran_env, ONLY: real64
 !Calculate which fraction of breakups are filament, sheet, or disk breakups as defined in Low and List, 1982 Part I
 !Also calculate the number of fragments released by each type of breakup
   IMPLICIT NONE
   REAL(real64), INTENT(IN) :: Ds, Dl, CKE, St, Sc, W1, W2, DelSsig
   REAL(real64), INTENT(OUT) :: Ff, Fs, Fd, Rf, Rs, Rd
   REAL(real64) :: Dlcm, Dscm, Ff1, Ff2, Ds0, astar, bstar

   !Fraction of filament breakups - Eqs 4.40, 4.41 in LL82 Part I
   IF (CKE .GE. 0.893E-6_real64) THEN
      Rf = 1.11E-4_real64 * CKE**(-0.654_real64)
   ELSE
      Rf = 1.0_real64
   ENDIF

   !Fraction of sheet breakups - Eqs 4.43, 4.44 in LL82 Part I
   IF (W2 .ge. 0.86_real64) THEN
      Rs = 0.685_real64 * (1 - EXP(-1.63_real64 * (W2 - 0.86_real64)))
   ELSE
      Rs = 0
   ENDIF

   !Fraction of disk breakups - Eqs 4.45, 4.46 in LL82 Part I
   Rd = 1.0_real64 - MIN(Rf + Rs, 1.0_real64)

   !Convert droplet diameters to centimeters for use in fragment number calculations
   Dlcm = Dl * 100._real64
   Dscm = Ds * 100._real64

   Ff1 = MAX((-2.25E4_real64*(Dlcm - 0.403_real64)**2 - 37.9_real64)*(Dscm)**2.5_real64 + 9.67_real64*(Dlcm + 0.170_real64)**2 + 4.95_real64, 2.0_real64) !LL82 Part I Eq. 3.3
   !Number of fragments from a filament collision if the small droplet size is above some critical value
   astar = 1.02E4_real64
   bstar = 2.83_real64
   Ff2 = astar * Dscm**bstar + 2 !LL82 Part I Eq. 3.4
   !Number of fragments from a filament collision if the small droplet size is below some critical value
   Ds0 = ((Ff1-2.0_real64)/astar)**(1/bstar) !Find the critical small droplet size - LL82 Part I Eq. 3.5

   IF (Dscm .ge. Ds0) THEN
      Ff = Ff1
   ELSE
      Ff = Ff2
   ENDIF

   Fs = MAX(5.0_real64*ERF((St - 2.53E-6_real64)/1.85E-6_real64)+6, 2.0_real64) !Number of fragments from a sheet collision - LL82 Part I Eq. 3.7

   Fd = MAX(297.5_real64 + 23.7_real64*LOG(CKE), 2.0_real64) !Number of fragments from a disk collision - LL82 Part I Eq. 3.9

END SUBROUTINE breakup_fractions

SUBROUTINE breakup_mcfarquhar(Ds0, Dl0, Vs, Vl, CKE, St, Sc, W1, W2, DelSsig, Ff, Fs, Fd, Rf, Rs, Rd, Mults, Multf, Ms1, Ml1, Mf)
   USE iso_fortran_env, ONLY: real64
   USE lcm_particle_state, ONLY: ERFI => inverse_error_function_approx
   !Calculate weighting factors and masses of the small, large, and new (if necessary) particles based on McFarquhar (2004)
   !Referred to below as M2004
   USE lcm_parameters, ONLY: rho_liq
   USE lcm_random, ONLY: randomu
   use lcm_parameters, ONLY: pi
   USE lcm_parallel_state, ONLY: parallel_state
   IMPLICIT NONE
   ! INTEGER, INTENT(IN) :: sind, lind !sind are small, large particle indices, respectively. May be unnecessary in this function
   REAL(real64), INTENT(IN)    :: Ds0, Dl0, Vs, Vl, CKE, St, Sc, W1, W2, DelSsig, Ff, Fs, Fd, Rf, Rs, Rd
   INTEGER(KIND=8), INTENT(OUT):: Mults, Multf
   REAL(real64), INTENT(OUT)   :: Ms1, Ml1, Mf
   REAL(real64)                :: Dscm, Dlcm, Ds, Dl, Df,          &
                          Multl, Dscm_new, Dlcm_new, Dfcm, &
                          mulnf, sigmalnf, hlnf,           &
                          mulns, sigmalns, hlns,           &
                          mulnd, sigmalnd, hlnd,           &
                          musf, sigmasf, hsf,              &
                          muls, sigmals, hls,              &
                          muld, sigmald, hld,              &
                          Dcoal3
   REAL(real64)                :: x_rand
   INTEGER             :: nancheckcount

   !First, figure out which type of collision we're dealing with
      Ds = Ds0
      Dl = Dl0

      Dscm = Ds * 100._real64 !Droplet diameter needs to be in centimeters, because M2004 uses cm
      Dlcm = Dl * 100._real64 !Ditto

      ! CALL coll_energy(Ds, Dl, Vs, Vl, CKE, St, Sc, W1, W2, DelSsig)
      ! CALL breakup_fractions(Ds, Dl, CKE, St, Sc, W1, W2, DelSsig, Ff, Fs, Fd, Rf, Rs, Rd)
      nancheckcount = 0
      IF (randomu(parallel_state%parallel%rank+1) .LE. Rf) THEN !Do filament collisions
         mulnf = -3.884_real64 + 1.15_real64*(1 - EXP(-6.60E6_real64*DelSsig)) !M2004 Eq. 17
         sigmalnf = 0.478_real64 - 0.105_real64*(W1 -1.546_real64)**2 !M2004 Eq. 18
         sigmalnf = MAX(sigmalnf, 0.186_real64)
         !Actually, we don't need to calculate Hln, do we, since we already have Ff, Fs, Fd?
         musf = Dscm !M2004 Eq. 19
         Hsf = 54.1_real64*W1**(-0.851_real64) + 10.4_real64 !M2004 Eq. 20
         sigmasf = 1.0_real64/(sqrt(2._real64*pi)*Hsf) !M2004 Eq. 11

         Dlcm_new = -1.0_real64
         DO WHILE(Dlcm_new .LE. 0.0_real64)
            x_rand = randomu(parallel_state%parallel%rank+1)
            Dfcm = EXP((sqrt(2.0_real64)*sigmalnf)*MIN( MAX( ERFI( 2.0_real64 * x_rand - 1.0_real64 ), -2.0_real64 ), 2.0_real64 )+mulnf)
            nancheckcount = nancheckcount + 1
            IF (nancheckcount .GT. 10) Dfcm = Dfcm * 0.9_real64**(nancheckcount-10)
            !After 10 iterations, begin artificially reducing fragment size so that we have a nonzero large droplet size
            x_rand = randomu(parallel_state%parallel%rank+1)
            Dscm_new = (sqrt(2.0_real64)*sigmasf)*MIN( MAX( ERFI( 2.0_real64 * x_rand - 1.0_real64 ), -2.0_real64 ), 2.0_real64 )+musf
            Dcoal3 = (Dscm**3 + Dlcm**3)
            Dlcm_new = (Dcoal3 - MIN(Dfcm**3*(INT(Ff-2.0_real64)) + Dscm_new**3, Dcoal3))**(1.0_real64/3.0_real64)
         END DO

         Mults = 1
         Multl = 1 !Do we even need to keep track of this? Maybe not. Multl is always 1
         Multf = INT(Ff-2.0_real64)



         !At the end of the filament collison, have 3 superdroplets
         !1. The only slightly changed large droplets - same number as were involved in collision
         !2. The slightly changed small droplets - same number as were involved in collision
         !3. The fragments - some number of droplets probably between 2 and 10
         !So, if we want to return the large droplets to their original superdroplet, there shouldn't be a change in multiplicity
         !compared to before the collision. We'll just need to adjust the mass (mean radius) of those droplets slightly. Ditto
         !for the small droplets
         !For the filaments, though, we should see if we can find particles within the gridbox with similar masses
         !However, Fabian noted that, while this approach is probably better for droplet size distributions, it's bad for
         !Aerosol, and we might be better served following De Jong et al. (2023)'s approach, where they combined all fragments
         !together into a single superparticle with an average radius. This approach overestimates the fragment sizes, but is better
         !for aerosol conservation. Might be best for now to set a user-controlled flag which determines which method to use.
         !'B.Ascher 02.06.2025

      ELSEIF (randomu(parallel_state%parallel%rank+1) .LE. Rs) THEN !Do sheet collisions
         mulns = -3.65_real64 + 0.51_real64*W1
         sigmalns = 0.279_real64 + 1.91E4_real64*CKE
         !sigmals = -0.00612 + 8.65E-4*(Dlcm/Dscm) + 3.84E4*DelSsig !This actually doesn't matter, since we're
         !Going to just consider the large droplet mass as "whatever is left over"
         Dlcm_new = -1.0_real64
         DO WHILE(Dlcm_new .LE. 0.0_real64)
            x_rand = randomu(parallel_state%parallel%rank+1)
            Dfcm = EXP((sqrt(2.0_real64)*sigmalns)*MIN( MAX( ERFI( 2.0_real64 * x_rand - 1.0_real64 ), -2.0_real64 ), 2.0_real64 )+mulns)
            nancheckcount = nancheckcount + 1
            IF (nancheckcount .GT. 10) Dfcm = Dfcm * 0.9_real64**(nancheckcount-10)
            !After 10 iterations, begin artificially reducing fragment size so that we have a nonzero large droplet size
            Dcoal3 = (Dscm**3 + Dlcm**3)
            Dlcm_new = (Dcoal3 - MIN(MAX(INT(Fs-1.0_real64), 1)*Dfcm**3, Dcoal3))**(1._real64/3._real64)
            Dscm_new = 0.0_real64 !No new small droplets; since we need to output their size, just set it to zero
         END DO

         Mults = 0 !Small droplet completely destroyed
         Multf = MAX(INT(Fs-1.0_real64), 1) !Number of fragments is one large drop plus a bunch of small droplets
         !Need to have at least one 'small' fragment to prevent divide by zero errors
         Multl = 1
      ELSE !Do disk collisions
         mulnd = -2.905_real64 + 1.224_real64 * (Dscm / Dlcm)
         sigmalnd = 0.0049_real64 + 2.131_real64 * Dlcm - 2.986_real64 * Dscm
         Dlcm_new = -1.0_real64 !Just consider the large droplet mass as "whatever is left over" from the collision
         DO WHILE(Dlcm_new .LE. 0.0_real64)
            x_rand = randomu(parallel_state%parallel%rank+1)
            Dfcm = EXP((sqrt(2.0_real64)*sigmalnd)*MIN( MAX( ERFI( 2.0_real64 * x_rand - 1.0_real64 ), -2.0_real64 ), 2.0_real64 )+mulnd)
            nancheckcount = nancheckcount + 1
            IF (nancheckcount .GT. 10) Dfcm = Dfcm * 0.9_real64**(nancheckcount-10)
            !After 10 iterations, begin artificially reducing fragment size so that we have a nonzero large droplet size
            Dcoal3 = (Dscm**3 + Dlcm**3)
            Dlcm_new = (Dcoal3 - MIN(MAX(INT(Fs-1.0_real64), 1)*Dfcm**3, Dcoal3))**(1._real64/3._real64)
            Dscm_new = 0.0_real64 !No new small droplets; since we need to output their size, just set it to zero
         END DO

         Mults = 0 !Small droplet completely destroyed by collision
         Multf = MAX(INT(Fs-1.0_real64), 1)!Number of fragments is one large drop plus a bunch of small droplets
         !Need to have at least one 'small' fragment to prevent divide by zero errors
         Multl = 1
      ENDIF

      Ds = Dscm_new / 100._real64
      Dl = Dlcm_new / 100._real64
      Df = Dfcm / 100._real64

      Ms1 = pi/6._real64 * rho_liq * (Ds)**3
      Ml1 = pi/6._real64 * rho_liq * (Dl)**3
      Mf = pi/6._real64 * rho_liq * (Df)**3

   END SUBROUTINE breakup_mcfarquhar

END MODULE lcm_collision
