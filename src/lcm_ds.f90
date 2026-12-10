MODULE lcm_ds
    IMPLICIT NONE
    PRIVATE
    PUBLIC :: ds_phillips, ds_lachapelle, ds_lauber, ds2

CONTAINS

    !Drop shattering from heterogeneous freezing parameterized by Phillips et al. (2018)
    SUBROUTINE ds_phillips(i,j,k, n, temp, nfrag_tot, nfrag_b)
    USE iso_fortran_env, ONLY: real64
    USE lcm_parameters, ONLY: pi, rho_liq
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_random, ONLY: randomu
    USE lcm_parallel_state, ONLY: parallel_state

    IMPLICIT NONE
    INTEGER, INTENT(IN)  :: i,j,k,n
    REAL(real64), INTENT(IN)     :: temp !Diameter of the drop and temperature of the gridbox
    INTEGER, INTENT(OUT) :: nfrag_tot, nfrag_b
    INTEGER              :: nfrag_s !Number of 'large' and 'small' fragments which are emitted from the drop during freezing
    REAL(real64)                 :: chi, logdiam, beta, logzeta, zeta, logeta, eta_ds, t0_ds, &
                            zeta_big, eta_big, t0_big, xi, omega, tempc, diam !Variables used in droplet fragment number parameterization
    !REAL, PARAMETER      :: cpl = 4200 !J/kg/K, specific heat of water as defined in Phillips et al. (2018), Appendix B
    REAL(real64)                 :: realntot, realnbig, x_rand !Probabilistically assign fractions of fragments
    REAL(real64)                :: mindiff, tinymass, phi !Find difference in size between small ice fragments and other ice particles in the grid box
    INTEGER             :: MinN, p, oldmultiplicity

    nfrag_tot = 0
    nfrag_b = 0
    nfrag_s = 0
    tempc = temp-273.15_real64
    diam = (6._real64*cell_particles(i,j,k)%particles(n)%mass_water/(pi*cell_particles(i,j,k)%particles(n)%weight*rho_liq))**(1._real64/3._real64)*1000._real64 !Diameter of the freezing drop in mm, calculated only from liquid mass (drops are large enough that aerosol size should be irrelevant)
    !First, find dependency of several variables on droplet diameter (in mm)
    xi = (MIN(diam, 0.06_real64) - 0.05_real64)/0.01_real64 !Linearly interpolate droplet fragmentation number between 50um and 60um droplet diameters as in Eq. 1
    omega = (MAX(tempc, -6._real64) + 3._real64)/(-3._real64) !Linearly interpolate droplet fragmentation number based on temperature between -6 C and -3 C as in Eq. 1
    oldmultiplicity = cell_particles(i,j,k)%particles(n)%weight
    IF (diam .lt. 0.4_real64) THEN
        chi = log10(MAX(diam, 0.06_real64))
        beta = 0
        logzeta = 2.4268_real64*chi**3 + 3.3274_real64*chi**2 + 2.0783_real64*chi + 1.2927_real64
        logeta = 0.1242_real64*chi**3 - 0.2316_real64*chi**2 - 0.9874_real64*chi - 0.0827_real64
        t0_ds = -1.3999_real64*chi**3 - 5.3285_real64*chi**2 - 3.9847_real64*chi - 15.0332_real64
        zeta_big = -0.4651_real64*chi**3 - 1.1072_real64*chi**2 - 0.4539_real64*chi + 0.5137_real64
        eta_big = 28.5888_real64*chi**3 + 49.8504_real64*chi**2 + 22.4873_real64*chi + 8.0481_real64
        t0_big = 13.3588_real64*chi**3 + 15.7432_real64*chi**2 - 2.6543_real64*chi - 18.4875_real64
    ELSE
        chi = log10(MIN(diam, 1.6_real64))
        beta = -0.1839_real64*chi**2 - 0.2017_real64*chi - 0.0512_real64
        logzeta = 2.4268_real64*chi**3 + 3.3274_real64*chi**2 + 2.0783_real64*chi + 1.2927_real64
        logeta = 0.1242_real64*chi**3 - 0.2316_real64*chi**2 - 0.9874_real64*chi - 0.0827_real64
        t0_ds = -1.3999_real64*chi**3 - 5.3285_real64*chi**2 - 3.9847_real64*chi - 15.0332_real64
        zeta_big = -0.4651_real64*chi**3 - 1.1072_real64*chi**2 - 0.4539_real64*chi + 0.5137_real64
        eta_big = 28.5888_real64*chi**3 + 49.8504_real64*chi**2 + 22.4873_real64*chi + 8.0481_real64
        t0_big = 13.3588_real64*chi**3 + 15.7432_real64*chi**2 - 2.6543_real64*chi - 18.4875_real64

    ENDiF

    zeta = 10._real64**logzeta
    eta_ds = 10._real64**logeta

    realntot = (xi*omega)*((zeta*eta_ds**2)/((tempc-t0_ds)**2 + eta_ds**2) + beta*tempc)
    nfrag_tot = FLOOR(realntot)
    IF (randomu(parallel_state%parallel%rank+1) .lt. (realntot - nfrag_tot)) nfrag_tot = nfrag_tot + 1
    realnbig = MIN((xi*omega)*((zeta_big*eta_big**2)/((tempc-t0_big)**2 + eta_big**2)), realntot)
    nfrag_b = FLOOR(realnbig)
    IF (randomu(parallel_state%parallel%rank+1) .lt. (realnbig - nfrag_b)) nfrag_b = nfrag_b + 1

    END SUBROUTINE ds_phillips

    SUBROUTINE ds_lachapelle(i,j,k,n,temp,nfrag_tot) !Parameterization based on LaChapelle et al. (2024)
    USE iso_fortran_env, ONLY: real64
    USE lcm_parameters, ONLY: pi, rho_liq
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_random, ONLY: randomu
    USE lcm_parallel_state, ONLY: parallel_state

    IMPLICIT NONE
    INTEGER, INTENT(IN) :: i,j,k,n
    REAL(real64), INTENT(IN) :: temp
    INTEGER, INTENT(OUT) :: nfrag_tot

    REAL(real64) :: diam, nfrags, tempc
    !Diam is the spherical equivalent diameter of droplets, in micrometers
    !nfrags is the number of fragments produced by a shattering event. In this scheme, they're assumed to be monodispersive in size
    nfrag_tot = 0
    diam = 1.0E6_real64*((6*cell_particles(i,j,k)%particles(n)%mass_water/(pi*rho_liq*cell_particles(i,j,k)%particles(n)%weight))**(1._real64/3._real64))
    tempc = temp-273.16_real64 !Temperature of the gridbox in celsius
    IF (diam .ge. 100.0_real64) THEN!Only do fragmentation for droplets larger than 100 micron diameter
        nfrags = 2.5E-11_real64 * (MIN(diam, 3500._real64))**4 !Eq. 1 of Lachapelle et al. (2024), limiting maximum size for fragment calculation to 3500 microns
        nfrags = nfrags * (MAX(tempc, -6._real64) + 3._real64)/(-3._real64)
        nfrag_tot = FLOOR(nfrags)
        IF (randomu(parallel_state%parallel%rank+1) .lt. (nfrags - nfrag_tot)) nfrag_tot = nfrag_tot + 1
    ENDIF



    END SUBROUTINE ds_lachapelle

    SUBROUTINE ds_lauber(i,j,k,n,temp,nfrag_tot) !Parameterization based on Table 1 in Lauber et al. (2021)
    USE iso_fortran_env, ONLY: real64
    USE lcm_parameters, ONLY: pi, rho_liq
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_random, ONLY: randomu
    USE lcm_parallel_state, ONLY: parallel_state

    IMPLICIT NONE
    INTEGER, INTENT(IN) :: i,j,k,n
    REAL(real64), INTENT(IN) :: temp
    INTEGER, INTENT(OUT) :: nfrag_tot

    REAL(real64) :: diam, nfrags, psh, normfac, tempc
    tempc = temp-273.16_real64 !Temperature of gridbox in degrees celsius
    !Diam is the spherical equivalent diameter of droplets, in meters
    !nfrags is the number of fragments produced by a shattering event. In this scheme, they're assumed to be monodispersive in size
    nfrag_tot = 0
    diam = ((6*cell_particles(i,j,k)%particles(n)%mass_water/(pi*rho_liq*cell_particles(i,j,k)%particles(n)%weight))**(1._real64/3._real64))
    IF (diam .ge. 40.0E-6_real64) THEN!Only do fragmentation for droplets larger than 40 micron diameter
        psh = 4.4E6_real64*diam**2 !Eq. 4 of Lauber et al. (2021)
        IF (tempc .lt. -20.0_real64) THEN
            psh = psh*(1 + (tempc+20)/5) !Scale fragmentation probability linearly between -20C and -25 based on Keinert et al. (2020)
        ENDIF
        nfrags = 9.0E4_real64*diam*psh !Eq. 5 of Lauber et al. (2021)
        nfrag_tot = FLOOR(nfrags)
        IF (randomu(parallel_state%parallel%rank+1) .lt. (nfrags - nfrag_tot)) nfrag_tot = nfrag_tot + 1
        !Note: Though Lauber et al. (2021) does also explore a parameterization with psh = 1 and nfrags = 2.2*10**5*diam, I've elected to stick to the first
        !estimates, because Keinert et al. (2020) did not show such high breakup probabilities even in moving airflow, and such high fragment numbers are at odds with previous studies.
    ENDIF

    END SUBROUTINE ds_lauber

    SUBROUTINE ds2(i,j,k,m,n,temp,nfrag_tot,nfrag_liq) !Parameterization of "mode 2" droplet shattering based on Eqs. 6-7 in Phillips et al. (2018)
    USE iso_fortran_env, ONLY: real64
    USE lcm_parameters, ONLY: pi, rho_liq, lfus => latent_heat_fusion
    USE lcm_particle_state, ONLY: cell_particles
    USE lcm_random, ONLY: randomu
    USE lcm_parallel_state, ONLY: parallel_state

    IMPLICIT NONE
    INTEGER, INTENT(IN) :: i,j,k,m,n !Note that here, m is the index of the ice particle and n is the index of the liquid particle
    REAL(real64), INTENT(IN) :: temp
    INTEGER, INTENT(OUT) :: nfrag_tot, nfrag_liq
    REAL(real64), PARAMETER :: cw = 4.22e3_real64 !J/kg/K, specific heat capacity of water. Note that this is not quite accurate, as the specific heat capacity depends on supercooling (Holton et al. (2013)), but will do for these purposes.
    REAL(real64), PARAMETER :: gamma_liq = 0.073_real64 !J/m^2, surface tension of liquid water. Given in Table B1 of Phillips et al. (2018)
    REAL(real64), PARAMETER :: critde = 0.2_real64 !Critical dimensionless energy (DE, the ratio of collision kinetic energy to surface energy). Below this value of DE, no fragmentation will take place
    REAL(real64) :: diam_liq, x_m, x_n, cke, de, phi, f, v_m, v_n, realn_ice, realn_liq, tempc
    INTEGER :: nfrag_ice
    tempc = temp-273.15_real64
    f = -1*tempc*cw/lfus !Mass fraction of a supercooled droplet which freezes due to "stage 1" freezing upon contact with the larger ice particle
    phi = MIN(4.0_real64*f, 1.0_real64) !Fraction of ejected secondary droplets which freeze vs remain supercooled.
    x_n = cell_particles(i,j,k)%particles(n)%mass_water / cell_particles(i,j,k)%particles(n)%weight !Mass per particle of the liquid droplet
    x_m = cell_particles(i,j,k)%particles(m)%mass_water / cell_particles(i,j,k)%particles(m)%weight !Mass per particle of the ice crystal
    diam_liq = 2.0_real64 * (3._real64*x_n / (4._real64 * pi * rho_liq))**(1._real64/3._real64) !Diameter of the liquid droplet, in m
    ! diam_ice = 2.0 * MAX(particle(m)%var(iCXS), particle(m)%var(iAXS))
    v_n = cell_particles(i,j,k)%particles(n)%w_sedi !Sedimentation velocity of thte liquid droplet, in m/s
    v_m = cell_particles(i,j,k)%particles(m)%w_sedi !Sedimentation velocity of the ice crystal, in m/s
    cke = 0.5_real64*(x_n*x_m)/(x_n+x_m)*(v_n - v_m)**2 !Collision kinetic energy, in J
    de = CKE / (pi * gamma_liq * diam_liq**2) !Dimensionless energy, unitless. Ratio of CKE to surface energy of the supercooled droplet
    realn_ice = 3.0_real64*phi*(1.0_real64-f)*MAX(DE-critde, 0.0_real64)
    realn_liq = 3.0_real64*(1.0_real64-phi)*(1.0_real64-f)*MAX(DE-critde, 0.0_real64)
    nfrag_ice = FLOOR(realn_ice)
    nfrag_liq = FLOOR(realn_liq)
    IF (randomu(parallel_state%parallel%rank+1) .lt. (realn_ice - nfrag_ice)) nfrag_ice = nfrag_ice + 1
    IF (randomu(parallel_state%parallel%rank+1) .lt. (realn_liq - nfrag_liq)) nfrag_liq = nfrag_liq + 1
    nfrag_tot = nfrag_liq + nfrag_ice
    END SUBROUTINE ds2

END MODULE lcm_ds
