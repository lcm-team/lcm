!> Port of SAM micro_coll.f90 lines 1-193, retaining SAM names and layout.
!! Reference commit: d19664a04378bd35552f529326369fc45b297495
!! Helper bodies will follow micro_collision in the same order as SAM.
!! Incomplete source port: not included in the build or called by lcm_advance.
!! Caller must skip empty cells, as SAM micro_proc does before micro_collision.
MODULE lcm_collision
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


 ! Helpers will be implemented here, after the driver, in pinned SAM order.

END MODULE lcm_collision
