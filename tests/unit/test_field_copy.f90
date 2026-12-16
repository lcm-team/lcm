program test_field_copy
   use iso_fortran_env, only: real64
   use lcm_host_interface, only: fields, lcm_set_field, &
      lcm_coupling_none, lcm_coupling_in, lcm_coupling_out, lcm_coupling_inout
   use lcm_grid_state, only: lcm_set_grid
   use lcm_types, only: lcm_grid_t, lcm_init_grid, lcm_var_t

   implicit none

   type(lcm_grid_t) :: grid
   type(lcm_var_t) :: temperature_field = lcm_var_t( &
      var_name="temperature", long_name="Air temperature", units="K", &
      dimensions=[character(len=8) :: "x", "y", "z"])
   type(lcm_var_t) :: surface = lcm_var_t( &
      var_name="example_surface", long_name="Example horizontal surface field", units="K", &
      dimensions=[character(len=8) :: "x", "y", ""])
   real(real64) :: u_face(3,2,2)
   real(real64) :: v_face(2,3,2)
   real(real64) :: w_face(2,2,3)
   real(real64) :: temperature(2,2,2)
   real(real64) :: qv(2,2,2)
   real(real64) :: pressure(2), density(2), dry_density(2,2,2)
   real(real64) :: static_energy(2,2,2), liquid(2,2,2)
   real(real64) :: strided_temperature(4,2,2)
   real(real64), allocatable :: temporary_temperature(:,:,:)

   ! Metadata exists before storage is supplied; allocation defines readiness.
   call assert_true(.not. allocated(temperature_field%values), "temperature initially absent")
   call assert_true(temperature_field%var_name == "temperature", "temperature name")
   call assert_true(temperature_field%units == "K", "temperature units")
   call assert_true(temperature_field%long_name == "Air temperature", "temperature description")
   call assert_true(all(temperature_field%dimensions == [character(len=8) :: "x","y","z"]), &
                    "volume physical dimensions")
   call assert_true(all(fields%pressure%dimensions == [character(len=8) :: "","","z"]), &
                    "profile physical dimension")
   call assert_true(all(fields%u%dimensions == [character(len=8) :: "x_face","y","z"]), &
                    "u staggering")
   call assert_true(all(fields%v%dimensions == [character(len=8) :: "x","y_face","z"]), &
                    "v staggering")
   call assert_true(all(fields%w%dimensions == [character(len=8) :: "x","y","z_face"]), &
                    "w staggering")
   call assert_true(all(temperature_field%expected_shape == -1), "field initially unconfigured")
   call assert_true(temperature_field%coupling_way == lcm_coupling_none, "arbitrary field has no host exchange")
   temperature_field%coupling_way = lcm_coupling_inout
   call assert_true(fields%qv_host%coupling_way == lcm_coupling_in, "host vapor is an input snapshot")
   call assert_true(fields%qv_LCM%coupling_way == lcm_coupling_out, "working vapor is available for feedback")
   call assert_true(fields%condensation_mass%coupling_way == lcm_coupling_none, "diagnostic has no default host exchange")
   call assert_true(.not. allocated(fields%qv_LCM%values), "working vapor initially absent")
   call assert_true(.not. allocated(fields%condensation_mass%values), "diagnostic initially absent")
   call configure_grid()
   temperature_field%expected_shape = [2,2,2]
   call assert_true(all(fields%u%expected_shape == [3,2,2]), "configured u staggering")
   call assert_true(all(fields%v%expected_shape == [2,3,2]), "configured v staggering")
   call assert_true(all(fields%w%expected_shape == [2,2,3]), "configured w staggering")
   call assert_true(all(temperature_field%expected_shape == [2,2,2]), "configured volume size")
   call assert_true(all(fields%pressure%expected_shape == [1,1,2]), "configured profile size")
   call assert_true(all(fields%qv_LCM%expected_shape == [2,2,2]), "configured working-field size")
   call assert_true(all(fields%condensation_mass%expected_shape == [2,2,2]), "configured diagnostic size")
   call assert_true(all(fields%reference_temperature%expected_shape == [1,1,2]), "configured reference temperature")
   call assert_true(fields%reference_temperature%units == "K", "reference temperature units")
   call assert_true(all(fields%reference_temperature%dimensions == [character(len=8) :: "","","z"]), &
                    "reference temperature profile dimension")
   call assert_true(.not. allocated(fields%dry_air_density%values), "setup leaves optional input absent")

   u_face = 1.0_real64
   v_face = 2.0_real64
   w_face = 3.0_real64
   temperature = 280.0_real64
   qv = 0.008_real64

   ! Each field keeps the shape required by the particle velocity interpolator.
   call lcm_set_field(fields%u, u_face)
   call lcm_set_field(fields%v, v_face)
   call lcm_set_field(fields%w, w_face)
   call lcm_set_field(fields%qv_host, qv)
   call lcm_set_field(temperature_field, temperature)

   call assert_true(allocated(fields%u%values), "u supplied")
   call assert_true(allocated(fields%v%values), "v supplied")
   call assert_true(allocated(fields%w%values), "w supplied")
   call assert_true(allocated(temperature_field%values), "temperature supplied")
   call assert_true(allocated(fields%qv_host%values), "qv supplied")

   call assert_true(all(shape(fields%u%values) == [3, 2, 2]), "u shape")
   call assert_true(all(shape(fields%v%values) == [2, 3, 2]), "v shape")
   call assert_true(all(shape(fields%w%values) == [2, 2, 3]), "w shape")
   call assert_true(all(shape(temperature_field%values) == [2, 2, 2]), &
                    "temperature shape")
   call assert_true(all(shape(fields%qv_host%values) == [2, 2, 2]), "qv shape")

   pressure = [100000.0_real64, 98000.0_real64]
   density = [1.2_real64, 1.1_real64]
   dry_density = 1.0_real64
   static_energy = 300.0_real64
   liquid = 0.001_real64
   call lcm_set_field(fields%pressure, reshape(pressure, [1,1,size(pressure)]))
   call lcm_set_field(fields%density, reshape(density, [1,1,size(density)]))
   call assert_true(all(shape(fields%pressure%values) == [1,1,2]), "pressure profile storage")
   call assert_true(all(shape(fields%density%values) == [1,1,2]), "density profile storage")
   call lcm_set_field(fields%dry_air_density, dry_density)
   call lcm_set_field(fields%static_energy_host, static_energy)
   call lcm_set_field(fields%cloud_liquid, liquid)

   ! Changes to host memory are invisible until another explicit copy.
   u_face = -1.0_real64
   v_face = -2.0_real64
   w_face = -3.0_real64
   temperature = -280.0_real64
   qv = -0.008_real64
   pressure = 0.0_real64
   density = 0.0_real64
   dry_density = 0.0_real64
   static_energy = 0.0_real64
   liquid = 0.0_real64
   call assert_true(all(fields%u%values == 1.0_real64), "u independent of host")
   call assert_true(all(fields%v%values == 2.0_real64), "v independent of host")
   call assert_true(all(fields%w%values == 3.0_real64), "w independent of host")
   call assert_true(all(temperature_field%values == 280.0_real64), "temperature independent of host")
   call assert_true(all(fields%qv_host%values == 0.008_real64), "qv independent of host")
   call assert_true(.not. allocated(fields%qv_LCM%values), "copying input does not allocate working vapor")
   call assert_true(.not. allocated(fields%condensation_mass%values), "copying input does not allocate diagnostics")
   call assert_true(all(fields%pressure%values(1,1,:) == [100000.0_real64, 98000.0_real64]), "pressure independent of host")
   call assert_true(all(fields%density%values(1,1,:) == [1.2_real64, 1.1_real64]), "density independent of host")
   call assert_true(all(fields%dry_air_density%values == 1.0_real64), "dry density independent of host")
   call assert_true(all(fields%static_energy_host%values == 300.0_real64), "static energy independent of host")
   call assert_true(all(fields%cloud_liquid%values == 0.001_real64), "liquid independent of host")

   call lcm_set_field(fields%u, u_face)
   call lcm_set_field(fields%v, v_face)
   call lcm_set_field(fields%w, w_face)
   call lcm_set_field(fields%qv_host, qv)
   call lcm_set_field(fields%pressure, reshape(pressure, [1,1,size(pressure)]))
   call lcm_set_field(fields%density, reshape(density, [1,1,size(density)]))
   call assert_true(all(fields%u%values == -1.0_real64), "u explicitly updated")
   call assert_true(all(fields%v%values == -2.0_real64), "v explicitly updated")
   call assert_true(all(fields%w%values == -3.0_real64), "w explicitly updated")
   call assert_true(all(fields%qv_host%values == -0.008_real64), "qv explicitly updated")
   call assert_true(all(fields%pressure%values == 0.0_real64), "pressure explicitly updated")
   call assert_true(all(fields%density%values == 0.0_real64), "density explicitly updated")
   call assert_true(all(temperature_field%values == 280.0_real64), "other field unchanged")

   ! The host can release its arrays and pass noncontiguous sections or expressions.
   allocate(temporary_temperature(2,2,2))
   temporary_temperature = 281.0_real64
   call lcm_set_field(temperature_field, temporary_temperature)
   deallocate(temporary_temperature)
   call assert_true(all(temperature_field%values == 281.0_real64), "input lifetime independent")
   strided_temperature = 282.0_real64
   call lcm_set_field(temperature_field, strided_temperature(1:4:2,:,:))
   strided_temperature = 0.0_real64
   call assert_true(all(temperature_field%values == 282.0_real64), "noncontiguous input copied")
   call lcm_set_field(temperature_field, temperature_field%values + 1.0_real64)
   call assert_true(all(temperature_field%values == 283.0_real64), "temporary expression copied")

   ! Hosts explicitly pack profiles into the same rank-3 storage convention.
   pressure = [91000.0_real64, 90000.0_real64]
   call lcm_set_field(fields%pressure, reshape(pressure, [1,1,2]))
   pressure = 0.0_real64
   call assert_true(all(fields%pressure%values(1,1,:) == [91000.0_real64, 90000.0_real64]), &
                    "packed profile independent of host")
   call lcm_set_field(fields%pressure, reshape(pressure, [1,1,size(pressure)]))
   call assert_true(all(fields%pressure%values == 0.0_real64), "reshaped profile updates same storage")

   call assert_true(all(temperature_field%expected_shape == [2,2,2]), "updates preserve configured shape")
   call assert_true(temperature_field%units == "K", "updates preserve units")
   call assert_true(temperature_field%coupling_way == lcm_coupling_inout, "updates preserve coupling direction")
   call assert_true(temperature_field%long_name == "Air temperature", "updates preserve description")
   call assert_true(all(fields%pressure%dimensions == [character(len=8) :: "","","z"]), &
                    "updates preserve physical dimensions")
   call assert_true(count(len_trim(fields%pressure%dimensions) > 0) == 1, &
                    "writer sees one physical profile dimension")

   ! Selection is by object, not var_name; the same routine supports a surface field.
   surface%expected_shape = [2,2,1]
   call lcm_set_field(surface, temperature(:,:,1:1))
   call assert_true(all(shape(surface%values) == [2,2,1]), "configured surface shape")
   call assert_true(all(surface%values == temperature(:,:,1:1)), "arbitrary variable copied")
   call assert_true(surface%var_name == "example_surface", "copy preserves arbitrary name")

contains

   subroutine configure_grid()
      real(real64) :: dz(2)
      real(real64) :: z_center(2)
      real(real64) :: z_face(3)

      dz = [100.0_real64, 100.0_real64]
      z_center = [50.0_real64, 150.0_real64]
      z_face = [0.0_real64, 100.0_real64, 200.0_real64]

      call lcm_init_grid(grid, 2, 2, 2, 4, 4, &
                         2, 3, 2, 3, 10.0_real64, 20.0_real64, &
                         z_center, z_face, dz, 0, 0, 0, 1, 1, 1)
      call lcm_set_grid(grid)
   end subroutine configure_grid

   subroutine assert_true(condition, message)
      logical, intent(in) :: condition
      character(len=*), intent(in) :: message

      if (.not. condition) then
         error stop "assertion failed: " // message
      endif
   end subroutine assert_true

end program test_field_copy
