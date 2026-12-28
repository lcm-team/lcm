!> Contains netCDF4-output routines
!>
module lcm_output
   use iso_fortran_env, only: real32, real64, int64, output_unit
   use mpi_f08, only: MPI_Gather, MPI_Cart_coords, MPI_Barrier, MPI_Request,           &
                      MPI_Isend, MPI_Irecv, MPI_Wait, MPI_Waitall, MPI_Cart_rank,      &
                      MPI_SUCCESS, MPI_REAL, MPI_INFO_NULL, MPI_REQUEST_NULL,          &
                      MPI_STATUSES_IGNORE, MPI_STATUS_IGNORE
   use netcdf, only: nf90_strerror, nf90_inq_varid, nf90_var_par_access,               &
                     nf90_create, nf90_open, nf90_close, nf90_enddef, nf90_def_dim,    &
                     nf90_put_att, nf90_def_var, nf90_def_var_fill, nf90_put_var,      &
                     NF90_NOERR, NF90_NETCDF4, NF90_WRITE, NF90_COLLECTIVE,            &
                     NF90_GLOBAL, NF90_FLOAT, NF90_DOUBLE, NF90_NOFILL

   use lcm_types,          only: lcm_output_t, lcm_grid_t, lcm_var_t, lcm_list_fields_t
   use lcm_config_state,   only: config_state
   use lcm_grid_state,     only: grid_state
   use lcm_fields,         only: list_fields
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
   subroutine lcm_write_global_3d_fields(config_out3d, outspeed, time_elapsed)
      type(lcm_output_t), intent(in) :: config_out3d
      character(4), intent(in) :: outspeed
      real(real64), intent(in) :: time_elapsed

      character(40) :: filename = ''
      character(30) :: varname_out = ''
      logical :: found_var, found_x_edge, found_y_edge, found_half_level
      integer :: ncid, dimid_t, dimid_x, dimid_y, dimid_z
      integer :: dimid_x_center, dimid_x_edge, dimid_y_center, dimid_y_edge, dimid_z_fl, dimid_z_hl
      integer :: m, n, p, k
      integer :: rank_i, len_node_x, len_global_x, len_global_y, len_global_z, coordid
      integer :: num_out_fields, num_calc_fields, num_coords, nhours, nminutes, nseconds, ierr
      integer(int64) :: elapsed_seconds
      real(real64)   :: start_time, end_time
      type(lcm_list_fields_t) :: list_out_fields(99)
      type(lcm_list_fields_t) :: list_calc_fields(99)

      if (parallel_state%intranode%dimensions(2) * grid_state%grid%ny_local /= grid_state%grid%ny_global) then
         error stop 'intranode dimensions are not set up correctly'
      endif


      !> search all output variables that are in namelist settings

      found_x_edge = .false.
      found_y_edge = .false.
      found_half_level = .false.

      num_out_fields = 0
      num_calc_fields = 0

      do m = 1, size(config_out3d%variables)
         varname_out = trim(config_out3d%variables(m))
         if (len(trim(varname_out)) > 0) then
            found_var = .false.

            do n = 1, size(list_fields)
               if (trim(list_fields(n)%p%var_name) == trim(varname_out)) then
                  found_var = .true.
                  num_out_fields = num_out_fields + 1
                  list_out_fields(num_out_fields)%p => list_fields(n)%p
                  list_calc_fields(num_calc_fields)%p => list_fields(n)%p

                  if (trim(list_fields(n)%p%dimensions(1)) == 'x_edge') then
                     found_x_edge = .true.
                  endif
                  if (trim(list_fields(n)%p%dimensions(2)) == 'y_edge') then
                     found_y_edge = .true.
                  endif
                  if (trim(list_fields(n)%p%dimensions(3)) == 'half_level') then
                     found_half_level = .true.
                  endif
               endif
            enddo

            if (.not. found_var .and. parallel_state%global%rank == 0) then
               print *, 'LCM could not find a var_name specified in the out3d%variables: ', trim(varname_out)
            endif
         endif
      enddo
      !if (parallel_state%global%rank == 0) then
      !   print *, 'num_out_fields:', num_out_fields
      !   do n = 1, num_out_fields
      !      print *, 'putting out: ', trim(list_out_fields(n)%p%var_name)
      !   enddo
      !endif

      !> calculate diagnostic local fields

      do n = 1, num_calc_fields
         call lcm_calc_diag_field(list_calc_fields(n)%p, grid_state%grid)
      enddo


      !> do intranode MPI communication of subdomain data
      do n = 1, num_out_fields
         call comm_intranode_3d_field(parallel_state%intranode, list_out_fields(n)%p)
      enddo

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
         write (filename,'(a,a,a,i5.5,a,a)') 'lcm_out3d_', outspeed, '_', elapsed_seconds, 's', '.nc'
      endif

      print *, 'writing to netcdf4 file now to filename: ', trim(filename)

      !> root process creates the netCDF4 file and defines the dims, vars, attrs...

      if (parallel_state%internode%rank == 0) then
         call nc_wrap(nf90_create(path=trim(filename), cmode=NF90_NETCDF4, ncid=ncid))

         !> write dimensions

         call nc_wrap(nf90_def_dim(ncid=ncid, name='time', len=1, dimid=dimid_t))

         call nc_wrap(nf90_def_dim(ncid=ncid, name='x_center', len=grid_state%grid%nx_global, dimid=dimid_x_center))
         if (found_x_edge) then
            call nc_wrap(nf90_def_dim(ncid=ncid, name='x_edge', len=grid_state%grid%nx_global + 1, dimid=dimid_x_edge))
         endif

         call nc_wrap(nf90_def_dim(ncid=ncid, name='y_center', len=grid_state%grid%ny_global, dimid=dimid_y_center))
         if (found_y_edge) then
            call nc_wrap(nf90_def_dim(ncid=ncid, name='y_edge', len=grid_state%grid%ny_global + 1, dimid=dimid_y_edge))
         endif

         call nc_wrap(nf90_def_dim(ncid=ncid, name='full_level', len=grid_state%grid%nz, dimid=dimid_z_fl))
         if (found_half_level) then
            call nc_wrap(nf90_def_dim(ncid=ncid, name='half_level', len=grid_state%grid%nz + 1, dimid=dimid_z_hl))
         endif


         !> create coordinate variables and their attributes

         call nc_def_var(ncid=ncid, xtype=NF90_DOUBLE, ndims=1, dimids=[dimid_t], var_name='time',   &
                         long_name='Time since start of simulation', units='s')

         call nc_def_var(ncid=ncid, xtype=NF90_FLOAT, ndims=1, dimids=[dimid_x_center], var_name='x_center',   &
                         long_name='Horizontal distance of cell centers in x-direction from domain border', units='m')
         if (found_x_edge) then
            call nc_def_var(ncid=ncid, xtype=NF90_FLOAT, ndims=1, dimids=[dimid_x_edge], var_name='x_edge',    &
                            long_name='Horizontal distance of cell edges in x-direction from domain border', units='m')
         endif

         call nc_def_var(ncid=ncid, xtype=NF90_FLOAT, ndims=1, dimids=[dimid_y_center], var_name='y_center',   &
                         long_name='Horizontal distance of cell centers in y-direction from domain border', units='m')
         if (found_y_edge) then
            call nc_def_var(ncid=ncid, xtype=NF90_FLOAT, ndims=1, dimids=[dimid_y_edge], var_name='y_edge',    &
                            long_name='Horizontal distance of cell edges in y-direction from domain border', units='m')
         endif

         call nc_def_var(ncid=ncid, xtype=NF90_FLOAT, ndims=1, dimids=[dimid_z_fl], var_name='full_level',     &
                         long_name='Height above ground of full levels (cell centers)', units='m')
         if (found_half_level) then
            call nc_def_var(ncid=ncid, xtype=NF90_FLOAT, ndims=1, dimids=[dimid_z_hl], var_name='half_level',  &
                            long_name='Height above ground of half levels (cell top & bottom)', units='m')
         endif


         !> write global attributes

         call nc_def_global_attr(ncid, 'title', 'Output file of 3d fields created from LCM')
         call nc_def_global_attr(ncid, 'source', 'DALES-LCM')
         call nc_def_global_attr(ncid, 'institution', 'Institut für Meteorologie | Freie Universität Berlin')
         !call nc_def_global_attr(ncid, 'Conventions', 'CF-1.13')


         !> create variables and their attributes

         do n = 1, num_out_fields
            if (trim(list_out_fields(n)%p%dimensions(1)) == 'x_center') then
               dimid_x = dimid_x_center
            elseif (trim(list_out_fields(n)%p%dimensions(1)) == 'x_edge') then
               dimid_x = dimid_x_edge
            endif
            if (trim(list_out_fields(n)%p%dimensions(2)) == 'y_center') then
               dimid_y = dimid_y_center
            elseif (trim(list_out_fields(n)%p%dimensions(2)) == 'y_edge') then
               dimid_y = dimid_y_edge
            endif
            if (trim(list_out_fields(n)%p%dimensions(3)) == 'full_level') then
               dimid_z = dimid_z_fl
            elseif (trim(list_out_fields(n)%p%dimensions(3)) == 'half_level') then
               dimid_z = dimid_z_hl
            endif

            call nc_def_var(ncid=ncid, xtype=NF90_FLOAT, ndims=3, dimids=[dimid_x, dimid_y, dimid_z],          &
                            var_name=list_out_fields(n)%p%var_name, long_name=list_out_fields(n)%p%long_name,  &
                            units=list_out_fields(n)%p%units)
         enddo


         !> write coordinates values from root

         call nc_wrap(nf90_enddef(ncid))

         call nc_wrap(nf90_inq_varid(ncid, 'time', coordid))
         call nc_wrap(nf90_put_var(ncid=ncid, varid=coordid, start=[1], count=[1], values=[time_elapsed]))

         call nc_wrap(nf90_inq_varid(ncid, 'x_center', coordid))
         call nc_wrap(nf90_put_var(ncid=ncid, varid=coordid, start=[1], count=[grid_state%grid%nx_global],        &
                                   values=arange_step(start=grid_state%grid%dx/2, step=grid_state%grid%dx,        &
                                                      num=grid_state%grid%nx_global)))
         if (found_x_edge) then
            call nc_wrap(nf90_inq_varid(ncid, 'x_edge', coordid))
            call nc_wrap(nf90_put_var(ncid=ncid, varid=coordid, start=[1], count=[grid_state%grid%nx_global+1],   &
                                      values=arange_step(start=0.0_real64, step=grid_state%grid%dx,               &
                                                         num=grid_state%grid%nx_global+1)))
         endif

         call nc_wrap(nf90_inq_varid(ncid, 'y_center', coordid))
         call nc_wrap(nf90_put_var(ncid=ncid, varid=coordid, start=[1], count=[grid_state%grid%ny_global],        &
                                   values=arange_step(start=grid_state%grid%dy/2, step=grid_state%grid%dy,        &
                                                      num=grid_state%grid%ny_global)))
         if (found_y_edge) then
            call nc_wrap(nf90_inq_varid(ncid, 'y_edge', coordid))
            call nc_wrap(nf90_put_var(ncid=ncid, varid=coordid, start=[1], count=[grid_state%grid%ny_global+1],   &
                                      values=arange_step(start=0.0_real64, step=grid_state%grid%dy,               &
                                                         num=grid_state%grid%ny_global+1)))
         endif

         call nc_wrap(nf90_inq_varid(ncid, 'full_level', coordid))
         call nc_wrap(nf90_put_var(ncid=ncid, varid=coordid, start=[1], count=[grid_state%grid%nz],        &
                                   values=grid_state%grid%z_center))
         if (found_half_level) then
            call nc_wrap(nf90_inq_varid(ncid, 'half_level', coordid))
            call nc_wrap(nf90_put_var(ncid=ncid, varid=coordid, start=[1], count=[grid_state%grid%nz+1],   &
                                      values=grid_state%grid%z_face))
         endif

         call nc_wrap(nf90_close(ncid))
      endif

      !> synchronize all internode processes to make sure one process does not attempt below
      !> to write before the above creation of the file by the root process
      call MPI_Barrier(parallel_state%internode%communicator, ierr)
      if (ierr /= MPI_SUCCESS) then
         error stop 'LCM failed to synchronize internode processes after netcdf file creation'
      endif


      !> write variable values to created variables in parallel with all node heads

      call nc_wrap(nf90_open(path=trim(filename), mode=NF90_WRITE, ncid=ncid,    &
                             comm=parallel_state%internode%communicator%MPI_Val, &
                             info=MPI_INFO_NULL%MPI_Val))

      do n = 1, num_out_fields
         call nc_write_var3d(ncid, list_out_fields(n)%p, grid_state%grid,        &
                             parallel_state%intranode, parallel_state%internode)

         if (allocated(list_out_fields(n)%p%values_nodewise_agg)) then
            print *, 'values_nodewise_agg still allocated!'
            deallocate(list_out_fields(n)%p%values_nodewise_agg)
         endif
      enddo

      call nc_wrap(nf90_close(ncid))

   end subroutine lcm_write_global_3d_fields

   !> wrapper routine for defining global netcdf attributes
   !> when calling this routine, if not specified with a keyword,
   !> the default is string content
   subroutine nc_def_global_attr(ncid, name, content_str, content_int, content_real32, content_real64)
      integer, intent(in)                :: ncid
      character(*), intent(in)           :: name
      character(*), intent(in), optional :: content_str
      integer, intent(in), optional      :: content_int
      real(real32), intent(in), optional :: content_real32
      real(real64), intent(in), optional :: content_real64

      if (present(content_str)) then
         call nc_wrap(nf90_put_att(ncid=ncid, varid=NF90_GLOBAL, name=trim(name), values=content_str))
      elseif (present(content_int)) then
         call nc_wrap(nf90_put_att(ncid=ncid, varid=NF90_GLOBAL, name=trim(name), values=content_int))
      elseif (present(content_real32)) then
         call nc_wrap(nf90_put_att(ncid=ncid, varid=NF90_GLOBAL, name=trim(name), values=content_real32))
      elseif (present(content_real64)) then
         call nc_wrap(nf90_put_att(ncid=ncid, varid=NF90_GLOBAL, name=trim(name), values=content_real64))
      endif
   end subroutine nc_def_global_attr

   !> wrapper routine for defining a netcdf variable and filling its attributes
   subroutine nc_def_var(ncid, xtype, ndims, dimids, var_name, long_name, units)
      integer, intent(in)                :: ncid
      integer, intent(in)                :: xtype
      integer, intent(in)                :: ndims
      integer, intent(in)                :: dimids(ndims)
      character(*), intent(in)           :: var_name
      character(*), intent(in)           :: long_name
      character(*), intent(in)           :: units
      integer :: varid

      call nc_wrap(nf90_def_var(ncid=ncid, varid=varid, name=trim(var_name), xtype=xtype,    &
                                !> dimensions have to be flipped (Fortran <--> C order):
                                dimids=dimids(ndims:1:-1)))
      call nc_wrap(nf90_put_att(ncid=ncid, varid=varid, name='long_name', values=trim(long_name)))
      call nc_wrap(nf90_put_att(ncid=ncid, varid=varid, name='units', values=trim(units)))
      call nc_wrap(nf90_def_var_fill(ncid, varid, NF90_NOFILL, 0.0_real32))
   end subroutine nc_def_var

   !> wrapper routine for writing 3d values to a netcdf variable
   !> optionally prints out minimal level-wise stats
   subroutine nc_write_var3d(ncid, variable, grid, intranode, internode, lprint_level_stats)
      integer, intent(in)              :: ncid
      type(lcm_var_t), intent(inout)   :: variable
      type(lcm_grid_t), intent(in)     :: grid
      type(lcm_parallel_t), intent(in) :: intranode, internode
      logical, intent(in), optional    :: lprint_level_stats
      integer                   :: k, varid, lim_x, len_global_y, len_global_z, len_node_x, end_x

      len_node_x = intranode%dimensions(1) * grid%nx_local

      if (trim(variable%dimensions(1)) == 'x_center') then
         end_x = len_node_x
         lim_x = ubound(variable%values_nodewise_agg,1)
      elseif (trim(variable%dimensions(1)) == 'x_edge') then
         if (internode%rank == internode%size-1) then
            end_x = len_node_x + 1
            lim_x = ubound(variable%values_nodewise_agg,1)
         else
            end_x = len_node_x
            lim_x = ubound(variable%values_nodewise_agg,1) - 1
         endif
      endif
      if (trim(variable%dimensions(2)) == 'y_center') then
         len_global_y = grid%ny_global
      elseif (trim(variable%dimensions(2)) == 'y_edge') then
         len_global_y = grid%ny_global + 1
      endif
      if (trim(variable%dimensions(3)) == 'full_level') then
         len_global_z = grid%nz
      elseif (trim(variable%dimensions(3)) == 'half_level') then
         len_global_z = grid%nz + 1
      endif

      call nc_wrap(nf90_inq_varid(ncid, trim(variable%var_name), varid))
      call nc_wrap(nf90_var_par_access(ncid, varid, NF90_COLLECTIVE))

      call nc_wrap(nf90_put_var(ncid=ncid, varid=varid,                                      &
                                !> dimensions have to be flipped (Fortran <--> C order):
                                values=reshape(variable%values_nodewise_agg(:lim_x, :, :),   &
                                               shape=[len_global_z, len_global_y, end_x],    &
                                               order=[3, 2, 1]),                             &
                                start=[1, 1, internode%rank*len_node_x+1],                   &
                                count=[len_global_z, len_global_y, end_x]))

      if (present(lprint_level_stats)) then
         if (lprint_level_stats) then
            do k = 1, len_global_z
               print *, 'k=', k,                                              &
                        'min=', minval(variable%values_nodewise_agg(:,:,k)),  &
                        'max=', maxval(variable%values_nodewise_agg(:,:,k)),  &
                        'mean=', sum(variable%values_nodewise_agg(:,:,k))/    &
                           (real(len_node_x, kind=real32)*real(len_global_y, kind=real32))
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
   subroutine comm_intranode_3d_field(intranode, variable)
      type(lcm_parallel_t), intent(in) :: intranode
      type(lcm_var_t), intent(inout)   :: variable
      type(MPI_Request)              :: request_send
      type(MPI_Request), allocatable :: request_recv(:)
      real(real32), allocatable  :: node_buffer1d(:), dummy_recv(:), send_buffer(:,:), recv_buffer(:,:,:)
      integer :: n3d_local, ierr, rank_i, edge_x, start_x, end_x, edge_y, start_y, end_y, offset_flat
      integer :: i, edge_comm_size, rank_shift, coords_i(2), send_rank, nz, lim_x, lim_y, add_x, add_y

      if (trim(variable%dimensions(1)) == 'x_center') then
         lim_x = ubound(variable%values,1)
         add_x = 0
      elseif (trim(variable%dimensions(1)) == 'x_edge') then
         lim_x = ubound(variable%values,1)-1
         add_x = 1
      endif
      if (trim(variable%dimensions(2)) == 'y_center') then
         lim_y = ubound(variable%values,2)
         add_y = 0
      elseif (trim(variable%dimensions(2)) == 'y_edge') then
         lim_y = ubound(variable%values,2)-1
         add_y = 1
      endif

      n3d_local = size(variable%values(:lim_x,:lim_y,:))
      nz = ubound(variable%values,3)

      !>----------------------------------------------------------------------------------------------------------------
      !> communicate and unpack the regular intranode 3d data (same shape for centered and staggered variables)

      if (intranode%rank == 0) then
         allocate(node_buffer1d(n3d_local*intranode%size))
         if (.not. allocated(variable%values_nodewise_agg)) then
            allocate(variable%values_nodewise_agg(                &
                        intranode%dimensions(1)*lim_x + add_x,    &
                        intranode%dimensions(2)*lim_y + add_y,    &
                        nz))
         endif
         variable%values_nodewise_agg(:,:,:) = -999.0_real32

         call MPI_Gather(real(variable%values(:lim_x,:lim_y,:), kind=real32), n3d_local, MPI_REAL,  &
                         node_buffer1d, n3d_local, MPI_REAL, 0, intranode%communicator, ierr)
         if (ierr /= MPI_SUCCESS) then
            error stop 'LCM failed to gather the intranode field3d on intranode rank 0'
         endif

         !> unpack the 1d buffer data into the large intranode 3d array
         do rank_i = 0, intranode%size - 1
            call MPI_Cart_coords(intranode%communicator, rank_i, 2, coords_i, ierr)
            if (ierr /= MPI_SUCCESS) then
               error stop 'LCM failed to get the intranode cartesian coordinates on intranode rank 0'
            endif

            start_x = coords_i(1) * lim_x + 1
            end_x = (coords_i(1) + 1) * lim_x

            start_y = coords_i(2) * lim_y + 1
            end_y = (coords_i(2) + 1) * lim_y
            offset_flat = rank_i * n3d_local

            variable%values_nodewise_agg(start_x:end_x, start_y:end_y, :) = reshape( &
               node_buffer1d(offset_flat + 1 : offset_flat + n3d_local),             &
               shape=[lim_x, lim_y, nz], order=[1, 2, 3])
         enddo
         deallocate(node_buffer1d)

      else
         allocate(dummy_recv(n3d_local))
         call MPI_Gather(real(variable%values(:lim_x,:lim_y,:), kind=real32), n3d_local, MPI_REAL,  &
                         dummy_recv, n3d_local, MPI_REAL, 0, intranode%communicator, ierr)
         if (ierr /= MPI_SUCCESS) then
            error stop 'LCM failed to gather the intranode field3d on intranode rank /= 0'
         endif
         deallocate(dummy_recv)
      endif

      !>----------------------------------------------------------------------------------------------------------------
      !> additionally communicate and unpack the intranode last x-row if x-staggered

      if (trim(variable%dimensions(1)) == 'x_edge') then
         edge_x = ubound(variable%values_nodewise_agg, 1)

         if (intranode%coordinates(1) == intranode%dimensions(1) - 1) then
            if (intranode%rank == 0) then
               variable%values_nodewise_agg(edge_x,:lim_y,:) = real(variable%values(lim_x+1,:,:), kind=real32)
            else
               allocate(send_buffer(lim_y, nz))
               send_buffer(:,:) = real(variable%values(lim_x+1,:,:), kind=real32)
               request_send = MPI_REQUEST_NULL
               call MPI_Isend(send_buffer, lim_y*nz, MPI_REAL, dest=0, tag=1,                      &
                              comm=intranode%communicator, request=request_send, ierror=ierr)
               if (ierr /= MPI_SUCCESS) then
                  error stop 'LCM failed in comm_intranode_3d_field: Isend'
               endif
               call MPI_Wait(request_send, MPI_STATUS_IGNORE, ierr)
               if (ierr /= MPI_SUCCESS) then
                  error stop 'LCM failed in comm_intranode_3d_field: Wait'
               endif
               deallocate(send_buffer)
            endif
         endif

         if (intranode%rank == 0) then
            if (intranode%coordinates(1) == intranode%dimensions(1) - 1) then
               !> root rank is also participating in last data row of node
               edge_comm_size = intranode%dimensions(2) - 1
               rank_shift = 1
            else
               edge_comm_size = intranode%dimensions(2)
               rank_shift = 0
            endif
            allocate(request_recv(edge_comm_size))
            allocate(recv_buffer(lim_y, nz, edge_comm_size))

            do i = 1, edge_comm_size
               coords_i = [intranode%dimensions(1) - 1, i - 1 + rank_shift]
               call MPI_Cart_rank(intranode%communicator, coords_i, send_rank, ierr)
               if (ierr /= MPI_SUCCESS) then
                  error stop 'LCM failed in comm_intranode_3d_field: Cart_rank'
               endif

               request_recv(i) = MPI_REQUEST_NULL
               call MPI_Irecv(recv_buffer(:,:,i), lim_y*nz, MPI_REAL, source=send_rank, tag=1,     &
                              comm=intranode%communicator, request=request_recv(i), ierror=ierr)
               if (ierr /= MPI_SUCCESS) then
                  error stop 'LCM failed in comm_intranode_3d_field: IRecv'
               endif
            enddo
            call MPI_Waitall(edge_comm_size, request_recv, MPI_STATUSES_IGNORE, ierr)
            if (ierr /= MPI_SUCCESS) then
               error stop 'LCM failed in comm_intranode_3d_field: Waitall'
            endif

            do i = 1, edge_comm_size
               coords_i = [intranode%dimensions(1) - 1, i - 1 + rank_shift]
               start_y = coords_i(2) * lim_y + 1
               end_y = (coords_i(2) + 1) * lim_y
               variable%values_nodewise_agg(edge_x,start_y:end_y,:) = recv_buffer(:,:,i)
            enddo
            deallocate(request_recv, recv_buffer)
         endif
      endif

      !>----------------------------------------------------------------------------------------------------------------
      !> additionally communicate and unpack the intranode last y-row if y-staggered

      if (trim(variable%dimensions(2)) == 'y_edge') then
         edge_y = ubound(variable%values_nodewise_agg, 2)

         if (intranode%coordinates(2) == intranode%dimensions(2) - 1) then
            if (intranode%rank == 0) then
               variable%values_nodewise_agg(:lim_x,edge_y,:) = real(variable%values(:,lim_y+1,:), kind=real32)
            else
               allocate(send_buffer(lim_x, nz))
               send_buffer(:,:) = real(variable%values(:,lim_y+1,:), kind=real32)
               request_send = MPI_REQUEST_NULL
               call MPI_Isend(send_buffer, lim_x*nz, MPI_REAL, dest=0, tag=1,                      &
                              comm=intranode%communicator, request=request_send, ierror=ierr)
               if (ierr /= MPI_SUCCESS) then
                  error stop 'LCM failed in comm_intranode_3d_field: Isend'
               endif
               call MPI_Wait(request_send, MPI_STATUS_IGNORE, ierr)
               if (ierr /= MPI_SUCCESS) then
                  error stop 'LCM failed in comm_intranode_3d_field: Wait'
               endif
               deallocate(send_buffer)
            endif
         endif

         if (intranode%rank == 0) then
            if (intranode%coordinates(2) == intranode%dimensions(2) - 1) then
               !> root rank is also participating in last data row of node
               edge_comm_size = intranode%dimensions(1) - 1
               rank_shift = 1
            else
               edge_comm_size = intranode%dimensions(1)
               rank_shift = 0
            endif
            allocate(request_recv(edge_comm_size))
            allocate(recv_buffer(lim_x, nz, edge_comm_size))

            do i = 1, edge_comm_size
               coords_i = [i - 1 + rank_shift, intranode%dimensions(2) - 1]
               call MPI_Cart_rank(intranode%communicator, coords_i, send_rank, ierr)
               if (ierr /= MPI_SUCCESS) then
                  error stop 'LCM failed in comm_intranode_3d_field: Cart_rank'
               endif

               request_recv(i) = MPI_REQUEST_NULL
               call MPI_Irecv(recv_buffer(:,:,i), lim_x*nz, MPI_REAL, source=send_rank, tag=1,     &
                              comm=intranode%communicator, request=request_recv(i), ierror=ierr)
               if (ierr /= MPI_SUCCESS) then
                  error stop 'LCM failed in comm_intranode_3d_field: IRecv'
               endif
            enddo
            call MPI_Waitall(edge_comm_size, request_recv, MPI_STATUSES_IGNORE, ierr)
            if (ierr /= MPI_SUCCESS) then
               error stop 'LCM failed in comm_intranode_3d_field: Waitall'
            endif

            do i = 1, edge_comm_size
               coords_i = [i - 1 + rank_shift, intranode%dimensions(2) - 1]
               start_x = coords_i(1) * lim_x + 1
               end_x = (coords_i(1) + 1) * lim_x
               variable%values_nodewise_agg(start_x:end_x,edge_y,:) = recv_buffer(:,:,i)
            enddo
            deallocate(request_recv, recv_buffer)
         endif
      endif

   end subroutine comm_intranode_3d_field

   pure function arange_step(start, step, num) result(array)
      real(real64), intent(in)  :: start, step
      integer, intent(in)       :: num
      real(real32), allocatable :: array(:)
      integer :: i

      allocate(array(num))
      do i = 1, num
         array(i) = real(start, kind=real32) + real(i-1, kind=real32) * real(step, kind=real32)
      enddo
   end function arange_step

end module lcm_output
