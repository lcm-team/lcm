!> Contains netCDF4-output routines
!>
module lcm_output
   use iso_fortran_env, only: real32, real64, int64
   use mpi_f08, only: MPI_Wtime, MPI_Gather, MPI_Cart_coords, MPI_Barrier,          &
                      MPI_SUCCESS, MPI_REAL, MPI_INFO_NULL
   use netcdf, only: nf90_strerror, nf90_inq_varid, nf90_var_par_access,            &
                     nf90_create, nf90_open, nf90_close, nf90_def_dim,              &
                     nf90_put_att, nf90_def_var, nf90_def_var_fill, nf90_put_var,   &
                     NF90_NOERR, NF90_NETCDF4, NF90_WRITE, NF90_COLLECTIVE,         &
                     NF90_GLOBAL, NF90_FLOAT, NF90_NOFILL

   use lcm_types,          only: lcm_output_t, lcm_grid_t, lcm_var_t, lcm_list_fields_t
   use lcm_config_state,   only: config_state
   use lcm_grid_state,     only: grid_state
   use lcm_host_fields,    only: list_host_fields, list_diag_fields
   use lcm_parallel_state, only: parallel_state, lcm_parallel_t
   use lcm_microphysics_state, only: lcm_calc_diag_field

   implicit none

   private

   public :: lcm_write_global_3d_fields

contains

   !> This is the main routine for global 3d output of eulerian fields.
   !> First communicates the data from the subdomains intranode-wise to the node heads.
   !> Then from root process creates the netCDF4 file and defines the dims, vars, attrs.
   !> At last I/O writes fields data to disk (single precision) in parallel from all node heads.
   !> The result is a single file for the global fields for one time step.
   subroutine lcm_write_global_3d_fields(config_out3d, outspeed, current_lcm_step, time_step, time_elapsed)
      type(lcm_output_t), intent(in) :: config_out3d
      character(4), intent(in) :: outspeed
      integer, intent(in)      :: current_lcm_step
      real(real64), intent(in) :: time_step
      real(real64), intent(in) :: time_elapsed

      character(40) :: filename = ''
      character(30) :: varname_out = ''
      logical :: found_var
      integer :: ncid, dimid_x_c, dimid_x_e, dimid_y_c, dimid_y_e, dimid_z_fl, dimid_z_hl
      integer :: m, n, k, rank_i, len_node_x, len_global_x, len_global_y, len_global_z
      integer :: num_out_fields, num_calc_fields, nhours, nminutes, nseconds, ierr
      integer(int64) :: elapsed_seconds
      real(real32)   :: fill_value
      real(real64)   :: start_time, end_time
      type(lcm_list_fields_t) :: list_out_fields(99)
      type(lcm_list_fields_t) :: list_calc_fields(99)

      if (parallel_state%intranode%dimensions(2) * grid_state%grid%ny_local      &
            /= grid_state%grid%ny_global) then
         error stop 'intranode dimensions are not set up correctly'
      endif


      !> search all output variables that are in namelist settings

      num_out_fields = 0
      num_calc_fields = 0

      do m = 1, size(config_out3d%variables)
         varname_out = trim(config_out3d%variables(m))
         if (len(trim(varname_out)) > 0) then
            found_var = .false.

            do n = 1, size(list_host_fields)
               if (trim(list_host_fields(n)%p%var_name) == trim(varname_out)) then
                  found_var = .true.
                  num_out_fields = num_out_fields + 1
                  list_out_fields(num_out_fields)%p => list_host_fields(n)%p
               endif
            enddo

            do n = 1, size(list_diag_fields)
               if (trim(list_diag_fields(n)%p%var_name) == trim(varname_out)) then
                  found_var = .true.
                  num_out_fields = num_out_fields + 1
                  num_calc_fields = num_calc_fields + 1
                  list_out_fields(num_out_fields)%p => list_diag_fields(n)%p
                  list_calc_fields(num_calc_fields)%p => list_diag_fields(n)%p
               endif
            enddo

            if (.not. found_var .and. parallel_state%global%rank == 0) then
               print *, 'LCM could not find a var_name specified in the out3d%variables: ',  &
                        trim(varname_out)
            endif
         endif
      enddo
      if (parallel_state%global%rank == 0) then
         !print *, 'num_out_fields:', num_out_fields
         do n = 1, num_out_fields
            print *, 'putting out: ', trim(list_out_fields(n)%p%var_name)
         enddo
      endif


      !> calculate diagnostic local fields

      do n = 1, num_calc_fields
         call lcm_calc_diag_field(list_calc_fields(n)%p, grid_state%grid)
      enddo


      !> do intranode MPI communication of subdomain data

      !start_time = MPI_Wtime()

      do n = 1, num_out_fields
         call comm_intranode_3d_field(parallel_state%intranode, grid_state%grid, list_out_fields(n)%p)
      enddo

      !end_time = MPI_Wtime()
      !if (parallel_state%intranode%rank == 0) then
      !   print *, 'finished gathering intranode data in', end_time - start_time, 's'
      !endif


      !> from here on only internode processes (=node heads) execute
      if (parallel_state%intranode%rank /= 0) return

      elapsed_seconds = int(time_elapsed, kind=int64)

      if (trim(config_out3d%filename_type) == 'hms') then
         nhours   = int(elapsed_seconds / 3600)
         nminutes = int(elapsed_seconds / 60) - nhours * 60
         nseconds = mod(elapsed_seconds, 60)
         write (filename,'(a,a,a,i2.2,a,i2.2,a,i2.2,a,a)') 'lcm_out3d_', outspeed, '_', &
                  nhours, 'h', nminutes, 'm', nseconds, 's', '.nc'
      elseif (trim(config_out3d%filename_type) == 'sec') then
         write (filename,'(a,a,a,i5.5,a,a)') 'lcm_out3d_', outspeed, '_', &
                  elapsed_seconds, 's', '.nc'
      endif

      print *, 'writing to netcdf4 file now to filename: ', trim(filename)

      len_node_x   = parallel_state%intranode%dimensions(1) * grid_state%grid%nx_local
      len_global_x = grid_state%grid%nx_global
      len_global_y = grid_state%grid%ny_global
      len_global_z = grid_state%grid%nz

      fill_value = -999.0_real32

      !> root process creates the netCDF4 file and defines the dims, vars, attrs...

      if (parallel_state%internode%rank == 0) then
         call nc_wrap(nf90_create(path=trim(filename), cmode=NF90_NETCDF4, ncid=ncid))

         !> write dimensions

         call nc_wrap(nf90_def_dim(ncid=ncid, name='nx_c', len=len_global_x,   dimid=dimid_x_c))
         call nc_wrap(nf90_def_dim(ncid=ncid, name='nx_e', len=len_global_x+1, dimid=dimid_x_e))
         call nc_wrap(nf90_def_dim(ncid=ncid, name='ny_c', len=len_global_y,   dimid=dimid_y_c))
         call nc_wrap(nf90_def_dim(ncid=ncid, name='ny_e', len=len_global_y+1, dimid=dimid_y_e))
         call nc_wrap(nf90_def_dim(ncid=ncid, name='nz_fl', len=len_global_z,   dimid=dimid_z_fl))
         call nc_wrap(nf90_def_dim(ncid=ncid, name='nz_hl', len=len_global_z+1, dimid=dimid_z_hl))


         !> write global attributes

         call nc_def_global_attr(ncid, 'title', 'Output file of 3d fields created from LCM')
         call nc_def_global_attr(ncid, 'source', 'DALES-LCM')
         call nc_def_global_attr(ncid, 'institution',                   &
           'Institut für Meteorologie | Freie Universität Berlin')
         call nc_def_global_attr(ncid, 'lcm_step', content_int=current_lcm_step)
         call nc_def_global_attr(ncid, 'elapsed_time_sec', content_real64=time_elapsed)
         call nc_def_global_attr(ncid, 'last_time_step_sec', content_real64=time_step)
         call nc_def_global_attr(ncid, 'Conventions', 'CF-1.13')


         !> create variables and their attributes

         do n = 1, num_out_fields
            call nc_def_var(ncid=ncid,                                  &
                            xtype=NF90_FLOAT,                           &
                            ndims=3,                                    &
                            dimids=[dimid_x_c, dimid_y_c, dimid_z_fl],  &
                            var_name=list_out_fields(n)%p%var_name,       &
                            long_name=list_out_fields(n)%p%long_name,     &
                            units=list_out_fields(n)%p%units)
         enddo

         call nc_wrap(nf90_close(ncid))
      endif

      !> synchronize all internode processes to make sure one process does not attempt below
      !> to write before the above creation of the file by the root process
      call MPI_Barrier(parallel_state%internode%communicator, ierr)
      if (ierr /= MPI_SUCCESS) then
         error stop 'LCM failed to synchronize internode processes after netcdf file creation'
      endif


      !> write variable values to created variables in parallel with all node heads

      !start_time = MPI_Wtime()

      call nc_wrap(nf90_open(path=trim(filename), mode=NF90_WRITE, ncid=ncid,    &
                             comm=parallel_state%internode%communicator%MPI_Val, &
                             info=MPI_INFO_NULL%MPI_Val))

      do n = 1, num_out_fields
         call nc_write_var3d(ncid, list_out_fields(n)%p,                     &
                             parallel_state%internode%rank, len_node_x,    &
                             len_global_x, len_global_y, len_global_z)
         if (allocated(list_out_fields(n)%p%values_nodewise_agg)) &
            deallocate(list_out_fields(n)%p%values_nodewise_agg)
      enddo

      call nc_wrap(nf90_close(ncid))

      !end_time = MPI_Wtime()
      !print *, 'finished writing from node head to file in', end_time - start_time, 's'

   end subroutine lcm_write_global_3d_fields

   !> wrapper routine for defining global netcdf attributes
   !> when calling this routine, if not specified with a keyword,
   !> the default is string content
   subroutine nc_def_global_attr(ncid, name, content_str, content_int,  &
                                 content_real32, content_real64)
      integer, intent(in)                :: ncid
      character(*), intent(in)           :: name
      character(*), intent(in), optional :: content_str
      integer, intent(in), optional      :: content_int
      real(real32), intent(in), optional :: content_real32
      real(real64), intent(in), optional :: content_real64

      if (present(content_str)) then
         call nc_wrap(nf90_put_att(ncid=ncid, varid=NF90_GLOBAL, &
                                   name=trim(name),              &
                                   values=content_str))
      elseif (present(content_int)) then
         call nc_wrap(nf90_put_att(ncid=ncid, varid=NF90_GLOBAL, &
                                   name=trim(name),              &
                                   values=content_int))
      elseif (present(content_real32)) then
         call nc_wrap(nf90_put_att(ncid=ncid, varid=NF90_GLOBAL, &
                                   name=trim(name),              &
                                   values=content_real32))
      elseif (present(content_real64)) then
         call nc_wrap(nf90_put_att(ncid=ncid, varid=NF90_GLOBAL, &
                                   name=trim(name),              &
                                   values=content_real64))
      endif
   end subroutine nc_def_global_attr

   !> wrapper routine for defining a netcdf variable and filling its attributes
   subroutine nc_def_var(ncid, xtype, ndims, dimids,     &
                         var_name, long_name, units)
      integer, intent(in)                :: ncid
      integer, intent(in)                :: xtype
      integer, intent(in)                :: ndims
      integer, intent(in)                :: dimids(ndims)
      character(*), intent(in)           :: var_name
      character(*), intent(in)           :: long_name
      character(*), intent(in)           :: units
      integer :: varid

      call nc_wrap(nf90_def_var(ncid=ncid, varid=varid,   &
                                name=var_name,            &
                                xtype=xtype,              &
                                !> dimensions have to be flipped (Fortran <--> C order):
                                dimids=dimids(ndims:1:-1)))
      call nc_wrap(nf90_put_att(ncid=ncid, varid=varid,   &
                                name='long_name',         &
                                values=long_name))
      call nc_wrap(nf90_put_att(ncid=ncid, varid=varid,   &
                                name='units',             &
                                values=units))
      call nc_wrap(nf90_def_var_fill(ncid, varid, NF90_NOFILL, 0.0_real64))
   end subroutine nc_def_var

   !> wrapper routine for writing 3d values to a netcdf variable
   !> optionally prints out minimal level-wise stats
   subroutine nc_write_var3d(ncid, variable, position_node_x, len_node_x,                &
                             len_global_x, len_global_y, len_global_z, lprint_level_stats)
      integer, intent(in)            :: ncid
      type(lcm_var_t), intent(inout) :: variable
      integer, intent(in)            :: position_node_x, len_node_x
      integer, intent(in)            :: len_global_x, len_global_y, len_global_z
      logical, intent(in), optional  :: lprint_level_stats
      integer                        :: k, varid

      call nc_wrap(nf90_inq_varid(ncid, variable%var_name, varid))
      call nc_wrap(nf90_var_par_access(ncid, varid, NF90_COLLECTIVE))

      call nc_wrap(nf90_put_var(ncid=ncid, varid=varid,                                         &
                                !> dimensions have to be flipped (Fortran <--> C order):
                                values=reshape(variable%values_nodewise_agg,                    &
                                               shape=[len_global_z, len_global_y, len_node_x],  &
                                               order=[3, 2, 1]),                                &
                                start=[1, 1, position_node_x*len_node_x+1],                     &
                                count=[len_global_z, len_global_y, len_node_x]))

      if (present(lprint_level_stats)) then
         if (lprint_level_stats) then
            do k = 1, len_global_z
               print *, 'k=', k,                                              &
                        'min=', minval(variable%values_nodewise_agg(:,:,k)),  &
                        'max=', maxval(variable%values_nodewise_agg(:,:,k)),  &
                        'mean=', sum(variable%values_nodewise_agg(:,:,k))/    &
                           (real(len_node_x, kind=real32)                     &
                            *real(len_global_y, kind=real32))
            enddo
         endif
      endif

      deallocate(variable%values_nodewise_agg)
   end subroutine nc_write_var3d

   !> wrapper routine for handling of netcdf errors
   !> if error detected, prints out error message and stops LCM
   subroutine nc_wrap(status)
      integer, intent(in) :: status

      if(status /= NF90_NOERR) then
         error stop trim(nf90_strerror(status))
      endif
   end subroutine nc_wrap

   !> This routine communicates the data from all subdomains inside a node to the node head.
   !> Works with MPI_Gather() with a 1d buffer and a following unpacking algorithm.
   !> Optimized for low memory usage
   subroutine comm_intranode_3d_field(intranode, localgrid, variable)
      type(lcm_parallel_t), intent(in) :: intranode
      type(lcm_grid_t), intent(in)     :: localgrid
      type(lcm_var_t), intent(inout)   :: variable
      real(real32), allocatable  :: node_buffer1d(:)
      real(real32), allocatable  :: dummy_recv(:)
      integer      :: n_local, ierr, rank_i, start_x, end_x, start_y, end_y, offset_flat
      integer      :: coords_i(2)

      n_local = size(variable%values)

      if (intranode%rank == 0) then
         allocate(node_buffer1d(n_local*intranode%size))
         if (.not. allocated(variable%values_nodewise_agg)) then
            allocate(variable%values_nodewise_agg(                   &
                        intranode%dimensions(1)*localgrid%nx_local,  &
                        intranode%dimensions(2)*localgrid%ny_local,  &
                        localgrid%nz))
         endif

         call MPI_Gather(real(variable%values, kind=real32), n_local, MPI_REAL,  &
                         node_buffer1d, n_local, MPI_REAL,                       &
                         0, intranode%communicator, ierr)
         if (ierr /= MPI_SUCCESS) then
            error stop 'LCM failed to gather the intranode field3d on intranode rank 0'
         endif

         !> unpack the 1d buffer data into the large intranode 3d array
         do rank_i = 0, intranode%size - 1
            call MPI_Cart_coords(intranode%communicator, rank_i, 2, coords_i, ierr)
            if (ierr /= MPI_SUCCESS) then
               error stop 'LCM failed to get the intranode cartesian ' //        &
                          'coordinates on intranode rank 0'
            endif

            start_x = coords_i(1) * localgrid%nx_local + 1
            end_x = (coords_i(1) + 1) * localgrid%nx_local

            start_y = coords_i(2) * localgrid%ny_local + 1
            end_y = (coords_i(2) + 1) * localgrid%ny_local
            offset_flat = rank_i * n_local

            variable%values_nodewise_agg(start_x:end_x, start_y:end_y, :) = reshape( &
               node_buffer1d(offset_flat + 1 : offset_flat + n_local),               &
               shape=[localgrid%nx_local, localgrid%ny_local, localgrid%nz],         &
               order=[1, 2, 3] )
         enddo

      else
         allocate(dummy_recv(n_local))
         call MPI_Gather(real(variable%values, kind=real32), n_local, MPI_REAL,  &
                         dummy_recv, n_local, MPI_REAL,                          &
                         0, intranode%communicator, ierr)
         if (ierr /= MPI_SUCCESS) then
            error stop 'LCM failed to gather the intranode field3d on intranode rank /= 0'
         endif
      endif
   end subroutine comm_intranode_3d_field

end module lcm_output
