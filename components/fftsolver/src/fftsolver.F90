!> Pressure solver which uses a tridiagonal algorithm operating on the pressure terms in Fourier space. It uses the pencil FFT
!! module for 3D FFTs in pencil decomposition. These use FFTW for the actual FFT kernel.
module fftsolver_mod
  use datadefn_mod, only : DEFAULT_PRECISION
  use grids_mod, only : X_INDEX, Y_INDEX, Z_INDEX
  use state_mod, only : model_state_type
  use monc_component_mod, only : component_descriptor_type
  use pencil_fft_mod, only : initialise_pencil_fft, finalise_pencil_fft, perform_forward_3dfft, perform_backwards_3dfft, &
                           & perform_forward_3dfft_cd, perform_backwards_3dfft_cd
  use communication_types_mod, only : halo_communication_type, neighbour_description_type, field_data_wrapper_type
  use halo_communication_mod, only : copy_buffer_to_field, copy_field_to_buffer, perform_local_data_copy_for_field, &
       init_halo_communication, finalise_halo_communication, blocking_halo_swap, get_single_field_per_halo_cell
  use registry_mod, only : is_component_enabled
  use logging_mod, only : LOG_ERROR, log_master_log, LOG_INFO, log_master_newline
  use mpi, only : MPI_REQUEST_NULL, MPI_STATUSES_IGNORE,MPI_Wtime, mpi_comm_rank, mpi_comm_type_shared, mpi_info_null, &
                   & MPI_COMM_SPLIT_TYPE, mpi_comm_size
  use optionsdatabase_mod, only : options_get_integer, options_get_logical, options_get_real
  use conversions_mod, only : conv_to_string
#ifdef CUDA
  use cudafor
  use cudecomp
#endif

  implicit none

#ifndef TEST_MODE
  private
#endif

  integer, private :: nforward, nback, ntotal, nsolve
  real(kind=DEFAULT_PRECISION), private :: tforward, tback, ttotal, tsolve, t_model_start


  real(kind=DEFAULT_PRECISION), dimension(:), allocatable :: cos_x, cos_y
  real(kind=DEFAULT_PRECISION) :: PI
  real(kind=DEFAULT_PRECISION), dimension(:,:,:), allocatable :: pt
  integer :: fourier_space_sizes(3)
  type(halo_communication_type), save :: halo_swap_state

  ! filter for immersed boundary
  logical :: filter_enabled     ! activate filter
  real(kind=DEFAULT_PRECISION), dimension(:,:,:), allocatable :: tmp_filt
  real(kind=DEFAULT_PRECISION), dimension(:,:,:), allocatable :: pf
  real(kind=DEFAULT_PRECISION), dimension(:,:), allocatable :: filter_coefs
  integer :: kmax

#ifdef CUDECOMP
  !real(kind=DEFAULT_PRECISION), dimension(:), allocatable, device :: cos_x_d, cos_y_d
  !real(kind=DEFAULT_PRECISION), dimension(:), allocatable, device :: cza_d, czg_d, czh_d, czb_d

  real(kind=DEFAULT_PRECISION), dimension(512), constant :: cos_x_d, cos_y_d
  real(kind=DEFAULT_PRECISION), dimension(512), constant :: cza_d, czg_d, czh_d, czb_d
  real(kind=DEFAULT_PRECISION), dimension(:,:,:), allocatable, device :: s1_d, b1_d
#endif

  public fftsolver_get_descriptor
contains

  !> Descriptor of this component for registration
  !! @returns The fft solver component descriptor
  type(component_descriptor_type) function fftsolver_get_descriptor()
    fftsolver_get_descriptor%name="fftsolver"
    fftsolver_get_descriptor%version=0.1
    fftsolver_get_descriptor%initialisation=>initialisation_callback
    fftsolver_get_descriptor%timestep=>timestep_callback
    fftsolver_get_descriptor%finalisation=>finalisation_callback
  end function fftsolver_get_descriptor

#ifdef CUDA
  !> Ensure processes are attached to 'correct' gpu
  !! Find total number of gpus on node.
  !! find total number of mpi ranks on node.
  !! Ensure that mpi ranks are equally distributed
  !! amongst the available gpus.
  !! - this version of the code just divides the
  !!   ranks across the gpus. This does not take into
  !!   account numa regions etc.
  !! - This is suboptimal, as eg on AIRE
  !!   procs 0-5 have no gpu, 6 - 11 have 1 gpu,
  !!   procs 12 - 17 have 1 gpu, and 18-23 have 1 gpu. 
  !!   Need to look at process binding, and affinity
  subroutine allocate_gpus(dev_num, current_state)
    integer, intent(out) :: dev_num
    type(model_state_type), intent(inout) :: current_state
    integer :: world_size, world_rank
    integer :: nDevices
    integer :: local_rank, local_size, istat, local_comm, i
    integer :: istat, ierr
    type (cudaDeviceProp) :: prop

    istat = cudaGetDeviceCount(nDevices)
    call cuda_error()
    call MPI_COMM_SIZE(current_state%parallel%monc_communicator, world_size, istat)
    call MPI_Comm_rank(current_state%parallel%monc_communicator, world_rank, istat)
    call MPI_COMM_SPLIT_TYPE(current_state%parallel%monc_communicator, &
                            &MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, local_comm, ierr)
    call MPI_COMM_RANK(local_comm, local_rank, ierr)
    
    dev_num = modulo(local_rank, nDevices)

    print *, "Number of CUDA - capable devices :", nDevices
    if (local_rank==0) then
      do i = 0, nDevices -1
        istat = cudaGetDeviceProperties ( prop , i )
        print *,"Device:", i,", name:", trim ( prop%name )
      end do
    end if
    call cuda_error()

  end subroutine allocate_gpus
#endif

  !> This initialisation callback sets up the pencil fft module, allocates data for the fourier space pressure term (might be
  !! different size than p) and populates cos x and y
  subroutine initialisation_callback(current_state)
    type(model_state_type), target, intent(inout) :: current_state

    integer :: i, my_y_start, my_x_start, gpu, ierr, istat, rank
    
    ! filter for immersed boundary
    integer :: j, x_size, y_size
    real(kind=DEFAULT_PRECISION) :: tmp1, tmp2, tmp3, fn, ff, cutoff
    logical :: l_tmp

#ifdef CUDA
    call MPI_Comm_rank(current_state%parallel%monc_communicator, rank, istat)
    call allocate_gpus(gpu, current_state)
    print *, "###DEBUG### rank:", rank, ", gpu id:",gpu
    ierr = cudaSetDevice(gpu)
    call cuda_error()
#endif

    if (.not. is_component_enabled(current_state%options_database, "diverr")) then
      call log_master_log(LOG_ERROR, "The FFT solver component requires the diverr component to be enabled")
    end if 

    PI=4.0_DEFAULT_PRECISION*atan(1.0_DEFAULT_PRECISION)

    fourier_space_sizes=initialise_pencil_fft(current_state, my_y_start, my_x_start)

    call init_halo_communication(current_state, get_single_field_per_halo_cell, halo_swap_state, 1, .false.)

    allocate(pt(fourier_space_sizes(Z_INDEX), fourier_space_sizes(Y_INDEX), fourier_space_sizes(X_INDEX)))

#ifdef U_ACTIVE
    allocate(cos_x(fourier_space_sizes(X_INDEX)))
    do i=1, fourier_space_sizes(X_INDEX)
      cos_x(i)=(2.0_DEFAULT_PRECISION/(current_state%global_grid%configuration%horizontal%dx*&
           current_state%global_grid%configuration%horizontal%dx))&
           *(cos(2.0_DEFAULT_PRECISION*PI*real(((i-1)+(my_x_start-1))/2, kind=DEFAULT_PRECISION)/&
           real(current_state%global_grid%size(X_INDEX), kind=DEFAULT_PRECISION))-1.0_DEFAULT_PRECISION)
    end do 
#ifdef CUDA
    !allocate(cos_x_d(fourier_space_sizes(X_INDEX)))
    cos_x_d(1:fourier_space_sizes(X_INDEX)) = cos_x(1:fourier_space_sizes(X_INDEX))
#endif
#endif

#ifdef V_ACTIVE
    allocate(cos_y(fourier_space_sizes(Y_INDEX)))
    do i=1, fourier_space_sizes(Y_INDEX)
      cos_y(i)=(2.0_DEFAULT_PRECISION/(current_state%global_grid%configuration%horizontal%dy*&
           current_state%global_grid%configuration%horizontal%dy))&
           *(cos(2.0_DEFAULT_PRECISION*PI*real(((i-1)+(my_y_start-1))/2, kind=DEFAULT_PRECISION)/&
           real(current_state%global_grid%size(Y_INDEX), kind=DEFAULT_PRECISION))-1.0_DEFAULT_PRECISION)
    end do    
#ifdef CUDA
    !allocate(cos_y_d(fourier_space_sizes(Y_INDEX)))
    cos_y_d(1:fourier_space_sizes(Y_INDEX)) = cos_y(1:fourier_space_sizes(Y_INDEX))
#endif
#endif
    current_state%psrce_x_hs_send_request=MPI_REQUEST_NULL
    current_state%psrce_y_hs_send_request=MPI_REQUEST_NULL
    current_state%psrce_x_hs_recv_request=MPI_REQUEST_NULL
    current_state%psrce_y_hs_recv_request=MPI_REQUEST_NULL

    ! filter for immersed boundary
    filter_enabled=.false.
    if (current_state%immersed%ib_enabled) then
      l_tmp=options_get_logical(current_state%options_database, "filter_enabled")
      if(l_tmp)filter_enabled=options_get_logical(current_state%options_database, "p_filter_enabled")
  
      if (filter_enabled) then
        y_size=current_state%local_grid%size(Y_INDEX) + current_state%local_grid%halo_size(Y_INDEX) * 2
        x_size=current_state%local_grid%size(X_INDEX) + current_state%local_grid%halo_size(X_INDEX) * 2
        allocate(tmp_filt(current_state%local_grid%size(Z_INDEX), y_size, x_size))
        allocate(pf(fourier_space_sizes(Z_INDEX), fourier_space_sizes(Y_INDEX), fourier_space_sizes(X_INDEX)))
  
        cutoff=options_get_real(current_state%options_database, "f_cutoff")
        fn=options_get_real(current_state%options_database, "f_order")
        kmax=options_get_integer(current_state%options_database, "f_kmax")
        if (kmax .eq. -1) kmax = fourier_space_sizes(Z_INDEX)
        ff = real(current_state%global_grid%size(X_INDEX), kind=DEFAULT_PRECISION)/cutoff
        allocate(filter_coefs(fourier_space_sizes(Y_INDEX), fourier_space_sizes(X_INDEX)))
        do i=1, fourier_space_sizes(X_INDEX)
          do j=1, fourier_space_sizes(Y_INDEX)
            tmp1=real(((i-1)+(my_x_start-1)), kind=DEFAULT_PRECISION)
            tmp2=real(((j-1)+(my_y_start-1)), kind=DEFAULT_PRECISION)
            tmp3 = sqrt(tmp1*tmp1 + tmp2*tmp2)
            filter_coefs(j,i) = 1.0_DEFAULT_PRECISION/(1.0_DEFAULT_PRECISION + (tmp3 /ff)**(2.0_DEFAULT_PRECISION*fn))
          end do
        end do
      end if ! filter_enabled
  end if

#ifdef CUDA
    allocate(s1_d(fourier_space_sizes(Z_INDEX), fourier_space_sizes(Y_INDEX), fourier_space_sizes(X_INDEX)))
    allocate(b1_d(fourier_space_sizes(Z_INDEX), fourier_space_sizes(Y_INDEX), fourier_space_sizes(X_INDEX)))
    cza_d(1:fourier_space_sizes(Z_INDEX)) = current_state%global_grid%configuration%vertical%cza(1:fourier_space_sizes(Z_INDEX))
    czb_d(1:fourier_space_sizes(Z_INDEX)) = current_state%global_grid%configuration%vertical%czb(1:fourier_space_sizes(Z_INDEX))
    czg_d(1:fourier_space_sizes(Z_INDEX)) = current_state%global_grid%configuration%vertical%czg(1:fourier_space_sizes(Z_INDEX))
    czh_d(1:fourier_space_sizes(Z_INDEX)) = current_state%global_grid%configuration%vertical%czh(1:fourier_space_sizes(Z_INDEX))
#endif

    nforward = 0
    nback = 0
    ntotal = 0
    tforward = 0 
    tback = 0 
    ttotal = 0
    nsolve = 0
    tsolve = 0

    t_model_start = MPI_Wtime()

  end subroutine initialisation_callback  

  !> Timestep call back, which will transform to Fourier space, do a tridiagonal solve and then back into time space
  !! @param current_state The current model state
  subroutine timestep_callback(current_state)
    type(model_state_type), target, intent(inout) :: current_state
    integer ipi, ipj, ipk
    integer :: start_loc(3), end_loc(3), i, ii
    real(kind=DEFAULT_PRECISION) :: tstart, tstop, t1, t2
#ifdef CUDA
    real(kind=DEFAULT_PRECISION), allocatable, device, dimension(:,:,:) :: real_d, spec_d
#endif
    do i=1,3
      start_loc(i)=current_state%local_grid%local_domain_start_index(i)
      end_loc(i)=current_state%local_grid%local_domain_end_index(i)
    end do

    call complete_psrce_calculation(current_state, current_state%local_grid%halo_size(Y_INDEX), &
         current_state%local_grid%halo_size(X_INDEX))

#ifdef FFT_TEST_MODE
    current_state%p%data=real(current_state%parallel%my_rank, kind=8) + 1.d0
#endif

    tstart = MPI_Wtime()
#ifdef CUDA
    ! allocate gpu arrays
    allocate(real_d(start_loc(Z_INDEX):end_loc(Z_INDEX), start_loc(Y_INDEX):end_loc(Y_INDEX), start_loc(X_INDEX):end_loc(X_INDEX)))
    allocate(spec_d(size(pt, 1), size(pt, 2), size(pt, 3)))
    ! move data to gpu
    real_d = current_state%p%data(start_loc(Z_INDEX):end_loc(Z_INDEX), start_loc(Y_INDEX):end_loc(Y_INDEX), start_loc(X_INDEX):end_loc(X_INDEX))
    ! do forward 3dfft on gpu
    call perform_forward_3dfft_cd(current_state, real_d, spec_d)
#ifndef GPUTRIDIAG
    ! move data to ram
    pt = spec_d
#endif
#else
    call perform_forward_3dfft(current_state, current_state%p%data(start_loc(Z_INDEX):end_loc(Z_INDEX), &
         start_loc(Y_INDEX):end_loc(Y_INDEX), start_loc(X_INDEX):end_loc(X_INDEX)), pt)
#endif
    t1 = MPI_Wtime()
    tforward = tforward + (t1 - tstart)
    nforward = nforward + 1

    t1 = MPI_Wtime()
#ifndef FFT_TEST_MODE
#ifdef GPUTRIDIAG
    ii = cudaDeviceSynchronize()
    t1 = MPI_Wtime()
    call tridiagonal_solver_g(current_state, spec_d, fourier_space_sizes)
    ii = cudaDeviceSynchronize()
#else
    call tridiagonal_solver(current_state, pt, fourier_space_sizes)
#endif
#endif
    t2 = MPI_Wtime()
    tsolve = tsolve + (t2 - t1)
    nsolve = nsolve + 1
    ! Here it is complex space, distributed as needed. The other option is real space but with +1 for the last process in Y
    ! as require that complex number - not sure the best approach. We can extract the values here from complex anyway so
    ! worth trying that first. Operating on the size of pt rather than grid sizes. Downside of real space xform is then we have +1
    ! in the forwards transformation 
    
    t1 = MPI_Wtime()
#ifdef CUDA
#ifndef GPUTRIDIAG
    ! move data to gpu
    spec_d = pt
#endif
    ! do backward 3d fft on gpu
    call perform_backwards_3dfft_cd(current_state, spec_d, real_d)
    ! move data back to ram
    current_state%p%data(start_loc(Z_INDEX):end_loc(Z_INDEX),start_loc(Y_INDEX):end_loc(Y_INDEX), start_loc(X_INDEX):end_loc(X_INDEX)) =&
        & real_d(start_loc(Z_INDEX):end_loc(Z_INDEX),start_loc(Y_INDEX):end_loc(Y_INDEX), start_loc(X_INDEX):end_loc(X_INDEX))
    deallocate(real_d, spec_d)
#else
    call perform_backwards_3dfft(current_state, pt, current_state%p%data(start_loc(Z_INDEX):end_loc(Z_INDEX), &
         start_loc(Y_INDEX):end_loc(Y_INDEX), start_loc(X_INDEX):end_loc(X_INDEX)))   
#endif
    tstop = MPI_Wtime()
    tback = tback + (tstop - t1)
    nback = nback + 1
    ttotal = ttotal + (tstop - tstart)
    ntotal = ntotal + 1


    ! p filter
    if (filter_enabled) then
      call perform_forward_3dfft(current_state, current_state%p%data(start_loc(Z_INDEX):end_loc(Z_INDEX), &
           start_loc(Y_INDEX):end_loc(Y_INDEX), start_loc(X_INDEX):end_loc(X_INDEX)), pt)
      do ipi=1,fourier_space_sizes(X_INDEX)
        do ipj=1,fourier_space_sizes(Y_INDEX)
          do ipk=1,kmax
            pf(ipk,ipj,ipi) = pt(ipk,ipj,ipi)*filter_coefs(ipj, ipi)
          end do
        end do
      end do
     
    ! back to real space and merge fields
      call perform_backwards_3dfft(current_state, pf, tmp_filt(start_loc(Z_INDEX):end_loc(Z_INDEX), &
             start_loc(Y_INDEX):end_loc(Y_INDEX), start_loc(X_INDEX):end_loc(X_INDEX)))   
        do ipi=start_loc(X_INDEX),end_loc(X_INDEX)
          do ipj=start_loc(Y_INDEX),end_loc(Y_INDEX)
            do ipk=1,kmax
              current_state%p%data(ipk,ipj,ipi) = current_state%p%data(ipk,ipj,ipi)*current_state%immersed%ibprox(ipk,ipj,ipi) +&
                                      tmp_filt(ipk,ipj,ipi)*(1.0_DEFAULT_PRECISION-current_state%immersed%ibprox(ipk,ipj,ipi))
            end do
          end do
        end do
        current_state%p%data = tmp_filt
      end if ! end filter


#ifdef FFT_TEST_MODE
    if (current_state%parallel%my_rank == 1) then
      write(*,*) current_state%parallel%my_rank, current_state%p%data(:,3,3)
    end if
#endif

    call blocking_halo_swap(current_state, halo_swap_state, copy_p_to_halo_buffer, &
         perform_local_data_copy_for_p, copy_halo_buffer_to_p)
    
  end subroutine timestep_callback  

  !> Called at MONC finalisation, will call to the pencil fft module to clean itself up and free the pressure term
  !! @param current_state The current model state
  subroutine finalisation_callback(current_state)
    type(model_state_type), target, intent(inout) :: current_state
    real(kind=DEFAULT_PRECISION) :: t_per_fftsolve, t_per_backward, t_per_forward, t_per_trisolve
    real(kind=DEFAULT_PRECISION) :: total_time
    integer :: total_steps

    total_time = MPI_Wtime() - t_model_start

    call finalise_pencil_fft(current_state%parallel%monc_communicator)
    deallocate(pt)
    if (allocated(cos_x)) deallocate(cos_x)
    if (allocated(cos_y)) deallocate(cos_y)
    t_per_fftsolve = ttotal / ntotal
    t_per_trisolve = tsolve / nsolve
    t_per_forward = tforward / nforward
    t_per_backward = tback / nback
#ifdef CUDA
    call log_master_log(LOG_INFO, "Using GPU for FFT solve and transpose")
#else
    call log_master_log(LOG_INFO, "Using CPU for FFT solve and transpose")
#endif
#ifdef GPUTRIDIAG
    call log_master_log(LOG_INFO, "Using GPU for tridiagonal solve")
#else
    call log_master_log(LOG_INFO, "Using CPU for tridiagonal solve")
#endif
    call log_master_log(LOG_INFO, "Total time in simulation ="//trim(conv_to_string(total_time))//" s")
    call log_master_log(LOG_INFO, "Total time in FFT solves ="//trim(conv_to_string(ttotal))//" s")
    call log_master_log(LOG_INFO, "Time per FFT solve ="//trim(conv_to_string(t_per_fftsolve))//" s")
    call log_master_log(LOG_INFO, "Time per forward FFT ="//trim(conv_to_string(t_per_forward))//" s")
    call log_master_log(LOG_INFO, "Time per backward FFT ="//trim(conv_to_string(t_per_backward))//" s")
    call log_master_log(LOG_INFO, "Time per tridiagonal FFT ="//trim(conv_to_string(t_per_trisolve))//" s")
  end subroutine finalisation_callback

  !> Completes the psrce calculation by waiting on all outstanding psrce communications to complete and then combine the
  !! received values with the P field for U and V
  !! @param current_state The current model state
  !! @param y_halo_size The halo size in the Y dimension
  !! @param x_halo_size The halo size in the X dimension
  subroutine complete_psrce_calculation(current_state, y_halo_size, x_halo_size)
    type(model_state_type), target, intent(inout) :: current_state
    integer, intent(in) :: y_halo_size, x_halo_size

    integer :: ierr, combined_handles(2), i, j, k

    combined_handles(1)=current_state%psrce_x_hs_recv_request
    combined_handles(2)=current_state%psrce_y_hs_recv_request
    call mpi_waitall(2, combined_handles, MPI_STATUSES_IGNORE, ierr)

    do j=current_state%local_grid%local_domain_start_index(Y_INDEX), current_state%local_grid%local_domain_end_index(Y_INDEX)
      do k=2,current_state%local_grid%size(Z_INDEX)
#ifdef U_ACTIVE
        current_state%p%data(k,j,x_halo_size+1)=current_state%p%data(k,j,x_halo_size+1)-&
               current_state%psrce_recv_buffer_x(k-1,j-x_halo_size)
#endif
#ifdef V_ACTIVE
        if (j .gt. y_halo_size+1) current_state%p%data(k, j, x_halo_size+1)=current_state%p%data(k, j, x_halo_size+1)-&
             current_state%global_grid%configuration%horizontal%cy * current_state%sv%data(k, j-1, x_halo_size+1)
#endif
      end do
    end do
      
#ifdef V_ACTIVE
    do i=current_state%local_grid%local_domain_start_index(X_INDEX), current_state%local_grid%local_domain_end_index(X_INDEX)
      do k=2,current_state%local_grid%size(Z_INDEX)
        current_state%p%data(k,y_halo_size+1,i)=current_state%p%data(k,y_halo_size+1,i)-&
             current_state%psrce_recv_buffer_y(k-1,i-y_halo_size)
      end do
    end do
#endif

    combined_handles(1)=current_state%psrce_x_hs_send_request
    combined_handles(2)=current_state%psrce_y_hs_send_request
    call mpi_waitall(2, combined_handles, MPI_STATUSES_IGNORE, ierr)
  end subroutine complete_psrce_calculation 
  
  !> The tridiagonal solver which runs in Fourier space on the pressure terms. Note that because we are going
  !! from n reals to n/2+1 complex numbers (and into their reals for this solver) then there might be more data 
  !! in the pressure term than in p. Therefore use the space sizes which are provided as an argument to this
  !! procedure rather than the current state local grid dimensions
  !! @param current_state The current model state
  !! @param pressure_term The pressure term in Fourier space
  !! @param fourier_space_sizes The size of the pressure term in each dimension
  subroutine tridiagonal_solver(current_state, pressure_term, fourier_space_sizes)
    type(model_state_type), target, intent(inout) :: current_state
    real(kind=DEFAULT_PRECISION), dimension(:,:,:), intent(inout) :: pressure_term
    integer, intent(in) :: fourier_space_sizes(3)

    integer :: i, j, k, j_start
    real(kind=DEFAULT_PRECISION) :: b(fourier_space_sizes(Z_INDEX)), b1(fourier_space_sizes(Z_INDEX)),   &
        s(fourier_space_sizes(Z_INDEX)), s1(fourier_space_sizes(Z_INDEX)), cij
    
    do i=1,fourier_space_sizes(X_INDEX)
      j_start=merge(3, 1, current_state%local_grid%start(Y_INDEX) ==1 .and. current_state%local_grid%start(X_INDEX) == 1 &
           .and. i .lt. 3)
      do j=j_start,fourier_space_sizes(Y_INDEX)

        cij=cos_x(i)+cos_y(j)        
        b(2)=cij-current_state%global_grid%configuration%vertical%cza(2)
        b1(2)=1.0_DEFAULT_PRECISION/b(2)
        s1(2)=pressure_term(2,j,i)

        do k=3,fourier_space_sizes(Z_INDEX)
           b(k)=cij+current_state%global_grid%configuration%vertical%czg(k)
           b1(k)=1.0_DEFAULT_PRECISION/(b(k)-current_state%global_grid%configuration%vertical%czh(k)*b1(k-1))
           s1(k)=pressure_term(k,j,i)-current_state%global_grid%configuration%vertical%czb(k)*s1(k-1)*b1(k-1)
        end do

        pressure_term(fourier_space_sizes(Z_INDEX),j,i)=s1(fourier_space_sizes(Z_INDEX))* b1(fourier_space_sizes(Z_INDEX))

        do k=fourier_space_sizes(Z_INDEX)-1,2,-1
          pressure_term(k,j,i)=(s1(k)-current_state%global_grid%configuration%vertical%cza(k)*&
               pressure_term(k+1,j,i))*b1(k)
        end do                
      end do
    end do    

    ! Handle the zero wavenumber, which will only be on processes where the X and Y  dimension starts at 1
    if (current_state%local_grid%start(Y_INDEX) == 1 .and. current_state%local_grid%start(X_INDEX) == 1) then
      do i=1,2
        do j=1,2
          s(2)=pressure_term(2,j,i)
          pressure_term(1,j,i)=0.0_DEFAULT_PRECISION
          pressure_term(2,j,i)=0.0_DEFAULT_PRECISION
          do k=3, fourier_space_sizes(Z_INDEX)
            s(k)=pressure_term(k,j,i)
            pressure_term(k,j,i)=(s(k-1)-current_state%global_grid%configuration%vertical%czg(k-1)*pressure_term(k-1,j,i)-&
                 current_state%global_grid%configuration%vertical%czb(k-1)*pressure_term(k-2,j,i))/&
                 current_state%global_grid%configuration%vertical%cza(k-1)
          end do          
        end do        
      end do           
    end if
  end subroutine tridiagonal_solver

#ifdef CUDA
  !> Does the tridiagonal solve on the gpu.
  !! pressure_term_d layout should be (in monc dimensions): Z, Yhat, Xhat,
  !! with Z from 1 to nz, Yhat from 1 to ny, and Xhat from 1 to nx.
  !! Within this subroutine, x and z are sometimes mixed, as Z is contiguous in monc, but 
  !! cuda calls the contiguous dimension X
  !! cos_x_d, cos_y_d, cza_d, czb_d, czg_d, and czh_d are constant arrays held on the gpu,
  !! declared and initialised in this module
  attributes(global) subroutine gpu_solve(pressure_term_d, nx, ny, nz, startX, startY)
    implicit none
    real(kind=DEFAULT_PRECISION), dimension(:,:,:), intent(inout) :: pressure_term_d
    integer, value :: nx, ny, nz, startX, startY

    integer :: i, j, k, j_start
    real(kind=DEFAULT_PRECISION) :: cij_d, s_prev, s_curr

    ! x and z are mixed up a bit, because x is the first index of a cuda array, but that first index
    ! is Z for the monc arrays we are acting on
    i = blockDim%z * (blockIdx%z-1) + threadIdx%z
    j = blockDim%y * (blockIdx%y-1) + threadIdx%y

    if (i >= startX .and. i <= nx ) then
      j_start = merge(3, 1, startY == 1 .and.  startX == 1 .and. i .lt. 3)
      if ( j >= j_start .and. j <= ny) then
        cij_d = cos_x_d(i) + cos_y_d(j)
        b1_d(2, j, i) = 1.0_DEFAULT_PRECISION/(cij_d - cza_d(2))
        s1_d(2, j, i) = pressure_term_d(2,j,i)
        do k=3, nz
          b1_d(k, j, i)=1.0_DEFAULT_PRECISION/( (cij_d+czg_d(k)) -czh_d(k)*b1_d(k-1, j, i))
          s1_d(k, j, i)=pressure_term_d(k,j,i)-czb_d(k)*s1_d(k-1, j, i)*b1_d(k-1, j, i)
        end do

        pressure_term_d( nz, j, i) = s1_d(nz, j, i) * b1_d(nz, j, i)

        do k = nz-1, 2, -1
          pressure_term_d(k, j, i) = (s1_d(k, j, i) - cza_d(k)*pressure_term_d(k+1, j, i)) * b1_d(k, j, i)
        end do
      end if
    end if 

    if (startY == 1 .and. startX == 1) then
      if ( (i==1 .or. i==2) .and. (j==1 .or. j==2)) then
        s_prev = pressure_term_d(2,j,i)
        pressure_term_d(1,j,i) = 0.0_DEFAULT_PRECISION
        pressure_term_d(2,j,i) = 0.0_DEFAULT_PRECISION
        do k=3, nz
          s_curr = pressure_term_d(k, j, i)
          pressure_term_d(k, j, i) = (s_prev - czg_d(k-1) * pressure_term_d(k-1, j, i) - &
                                     & czb_d(k-1) * pressure_term_d(k-2,j,i)) / cza_d(k-1)
          s_prev = s_curr
        end do
      end if
    end if
        
  end subroutine gpu_solve
#endif

#ifdef CUDA
  subroutine cuda_error()
    integer :: ierrSync, ierrAsync
    ierrSync = cudaGetLastError ()
    ierrAsync = cudaDeviceSynchronize ()
    if ( ierrSync /= cudaSuccess ) then
      print *, 'Sync kernel error :', trim ( cudaGetErrorString ( ierrSync ))
    end if
    if ( ierrAsync /= cudaSuccess ) then
      print *, 'Async kernel error :', trim ( cudaGetErrorString ( ierrAsync ))
    end if
  end subroutine cuda_error

  !> The GPU Version of tridiagonal solver which runs in Fourier space on the pressure terms. Note that because we are going
  !! from n reals to n/2+1 complex numbers (and into their reals for this solver) then there might be more data 
  !! in the pressure term than in p. Therefore use the space sizes which are provided as an argument to this
  !! procedure rather than the current state local grid dimensions
  !!
  !! This subroutine moves data to gpu and calls the device subroutine
  !! gpu_solve, which does that acutal calculation
  !!
  !! @param current_state The current model state
  !! @param pressure_term The pressure term in Fourier space
  !! @param fourier_space_sizes The size of the pressure term in each dimension
  subroutine tridiagonal_solver_g(current_state, pressure_term_d, fourier_space_sizes)
    type(model_state_type), target, intent(inout) :: current_state
    real(kind=DEFAULT_PRECISION), dimension(:,:,:), intent(inout), device :: pressure_term_d
    integer, intent(in) :: fourier_space_sizes(3)
    integer :: i, j, k, j_start, ierrSync, ierrAsync

    type(dim3) :: grid, tBlock

    tBlock = dim3(1, 16, 16)
    grid = dim3(1, (fourier_space_sizes(Y_INDEX)+tBlock%y-1) / tBlock%y, &
                   (fourier_space_sizes(X_INDEX)+tBlock%z-1) / tBlock%z )

    call gpu_solve<<<grid, tBlock >>>(pressure_term_d, fourier_space_sizes(X_INDEX), fourier_space_sizes(Y_INDEX), fourier_space_sizes(Z_INDEX),&
                             & current_state%local_grid%start(X_INDEX), current_state%local_grid%start(Y_INDEX))
    call cuda_error()

  end subroutine tridiagonal_solver_g
#endif

  !> Copies the p field data to halo buffers for a specific process in a dimension and halo cell
  !! @param current_state The current model state
  !! @param neighbour_descriptions Description of the neighbour halo swapping status
  !! @param dim Dimension to copy from
  !! @param source_index The source index of the dimension we are reading from in the prognostic field
  !! @param pid_location Location of the neighbouring process in the local stored data structures
  !! @param current_page The current (next) buffer page to copy into
  !! @param source_data Optional source data which is read from
  subroutine copy_p_to_halo_buffer(current_state, neighbour_description, dim, source_index, &
       pid_location, current_page, source_data)
    type(model_state_type), intent(inout) :: current_state
    integer, intent(in) :: dim, pid_location, source_index
    integer, intent(inout) :: current_page(:)
    type(neighbour_description_type), intent(inout) :: neighbour_description
    type(field_data_wrapper_type), dimension(:), intent(in), optional :: source_data

    call copy_field_to_buffer(current_state%local_grid, neighbour_description%send_halo_buffer, current_state%p%data, &
         dim, source_index, current_page(pid_location))

    current_page(pid_location)=current_page(pid_location)+1
  end subroutine copy_p_to_halo_buffer

  !! @param dim The dimension we receive for
  !! @param target_index The target index for the dimension we are receiving for
  !! @param neighbour_location The location in the local neighbour data stores of this neighbour
  !! @param current_page The current, next, halo swap page to read from (all previous have been read and copied already)
  !! @param source_data Optional source data which is written into
  subroutine copy_halo_buffer_to_p(current_state, neighbour_description, dim, target_index, &
       neighbour_location, current_page, source_data)
    type(model_state_type), intent(inout) :: current_state
    integer, intent(in) :: dim, target_index, neighbour_location
    integer, intent(inout) :: current_page(:)
    type(neighbour_description_type), intent(inout) :: neighbour_description
    type(field_data_wrapper_type), dimension(:), intent(in), optional :: source_data

    call copy_buffer_to_field(current_state%local_grid, neighbour_description%recv_halo_buffer, current_state%p%data, &
         dim, target_index, current_page(neighbour_location))

    current_page(neighbour_location)=current_page(neighbour_location)+1
  end subroutine copy_halo_buffer_to_p

  !> Does local data copying for P variable halo swap
  !! @param current_state The current model state_mod
  !! @param source_data Optional source data which is written into
  subroutine perform_local_data_copy_for_p(current_state, halo_depth, involve_corners, source_data)
    type(model_state_type), intent(inout) :: current_state
    integer, intent(in) :: halo_depth
    logical, intent(in) :: involve_corners
    type(field_data_wrapper_type), dimension(:), intent(in), optional :: source_data

    call perform_local_data_copy_for_field(current_state%p%data, current_state%local_grid, &
         current_state%parallel%my_rank, halo_depth, involve_corners)
  end subroutine perform_local_data_copy_for_p
end module fftsolver_mod
