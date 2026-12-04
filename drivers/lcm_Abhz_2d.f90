! Post-process one saved Anderson or mean-field disorder seed.
! INPUTFILE must name the seed's saved `used.` input. Its model
! parameters, PREFIX and IDUM are read once; disorder and optional
! `params.restart` are then read from PREFIX/seed_IDUM. Command-line
! options select LCM_BACKEND=LAPACK or SCALAPACK, SOLUTION_KIND=free
! or mf, and optional LCM_MAP=true.
! The serial path runs with one process. The ScaLAPACK path uses the
! launched MPI ranks for one seed and writes results on rank zero.
program lcm_postprocess_Abhz
  USE COMMON
  USE BHZ_BUILD
  USE BHZ_SOLVE
  USE BHZ_LCM
  USE BHZ_LOCALIZER
  USE MPI
  USE, INTRINSIC :: iso_fortran_env, ONLY: output_unit
  implicit none

  type(sparse_zmatrix_csr),target  :: base_up,base_down,base_full
  type(sparse_zmatrix_csr),target  :: mf_up,mf_down,mf_full
  type(sparse_zmatrix_csr),pointer :: work_up=>null()
  type(sparse_zmatrix_csr),pointer :: work_down=>null()
  type(sparse_zmatrix_csr),pointer :: work_full=>null()
  type(scalapack_grid)             :: grid
  complex(8),allocatable           :: eigvec(:,:)
  real(8),allocatable              :: eigval(:),density(:)
  real(8),allocatable              :: params(:,:),marker_up(:,:),marker_down(:,:)
  real(8)                          :: chern(2),spin_chern
  integer                          :: ierr,rank,nproc,unit,status
  logical                          :: make_map,is_mf,exists,do_localizer
  character(len=16)                :: backend,solution_kind
  character(len=16)                :: output_boundary
  !
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,nproc,ierr)
  ! SciFortran input routines write progress messages on every rank.
  ! Keep worker ranks silent on standard output while preserving stderr.
  if(rank/=0)then
    close(output_unit)
    open(unit=output_unit,file="/dev/null",status="old",action="write",iostat=ierr)
    if(ierr/=0)error stop "lcm_postprocess_Abhz: cannot redirect worker output"
  endif
  !
  call parse_input_file(inputFILE,"")
  if(len_trim(inputFILE)==0) &
    error stop "lcm_postprocess_Abhz: INPUTFILE must name a saved used.* input"
  if(index(file_basename(trim(inputFILE)),"used.")/=1) &
    error stop "lcm_postprocess_Abhz: INPUTFILE must name a saved used.* input"
  inquire(file=trim(inputFILE),exist=exists)
  if(.not.exists) &
    error stop "lcm_postprocess_Abhz: saved seed input does not exist"
  call read_input(trim(inputFILE))
  backend       =to_lower(str(get_option("LCM_BACKEND","lapack")))
  solution_kind =to_lower(str(get_option("SOLUTION_KIND","free")))
  make_map      =parse_logical(get_option("LCM_MAP","false"))
  do_localizer  =parse_logical(get_option("LOCALIZER","true"))
  !
  select case(backend(1:1))
   case("l") ; backend="lapack"
   case("s") ; backend="scalapack"
   case default ; error stop "lcm_postprocess_Abhz: LCM_BACKEND must start with L or S"
  end select
  if(backend=="lapack".AND.nproc/=1)error stop "lcm_postprocess_Abhz: LAPACK backend requires one process"
  !
  select case(solution_kind(1:1))
   case("f") ; is_mf=.false.
   case("m") ; is_mf=.true.
   case default ;error stop "lcm_postprocess_Abhz: SOLUTION_KIND must be free or mf"
  end select
  !
  ! Enter the seed directory selected by PREFIX and IDUM from INPUTFILE.
  call set_seed_wd()
  !
  call TB_set_ei([1d0,0d0],[0d0,1d0])
  call TB_set_bk([pi2,0d0],[0d0,pi2])
  if(rank==0)then
    write(*,'(a,a)') "LCM post-processing backend: ",trim(backend)
    write(*,'(a,a)') "Solution source: ",trim(solution_kind)
    write(*,'(a,i0)') "Seed IDUM: ",idum
  endif
  !
  ! Build the seed Hamiltonian, adding the converged MF correction if
  ! requested. The saved disorder realization is read from this folder.
  select case(spin_blocks)
   case(1)
    call setup_Abhz(spH=base_up,spin=1,verbose=.false.)
    if(is_mf)then
      call read_mf_parameters(params)
      mf_up=build_mf_Abhz(base_up,params,1)
      work_up=>mf_up
    else
      work_up=>base_up
    endif
    !
    !
   case(2)
    call setup_Abhz(spH=base_up,spin=1,verbose=.false.)
    call setup_Abhz(spH=base_down,spin=-1,verbose=.false.)
    if(is_mf)then
      call read_mf_parameters(params)
      mf_up=build_mf_Abhz(base_up,params,1)
      mf_down=build_mf_Abhz(base_down,params,-1)
      work_up=>mf_up
      work_down=>mf_down
    else
      work_up=>base_up
      work_down=>base_down
    endif
    !
    !
   case(0)
    call setup_Abhz(spH=base_full,spin=0,verbose=.false.)
    if(is_mf)then
      call read_mf_parameters(params)
      mf_full=build_mf_Abhz(base_full,params,0)
      work_full=>mf_full
    else
      work_full=>base_full
    endif
    !
    !
   case default ; error stop "lcm_postprocess_Abhz: invalid SPIN_BLOCKS"
  end select
  !
  if(do_localizer.AND.rank==0)call write_localizer_scan()
  !
  ! Evaluate the same single-point invariant with the selected dense
  ! serial or distributed eigensolver. Optional outputs are site maps.
  if(backend=="lapack")then
    call calculate_lapack_chern()
    if(make_map)call LCM_SpinChern_marker(marker_up,marker_down)
  else
    call grid_init_scalapack(grid)
    if(make_map)then
      chern=LCM_SpinChern_numbers(grid,work_up,work_down,work_full, &
        marker_up,marker_down)
    else
      chern=LCM_SpinChern_numbers(grid,work_up,work_down,work_full)
    endif
    call grid_free_scalapack(grid)
  endif
  !
  if(rank==0)then
    spin_chern=0.5d0*(chern(1)-chern(2))
    call save_array("spin_chern.dat",chern)
    call save_array("spin_chern_combination.dat",spin_chern)
    call save_array("z2.dat",spin_chern)
    write(*,'(a,2(1x,es24.16))') "Spin Chern up/down:",chern
    write(*,'(a,es24.16)') "Spin Chern combination:",spin_chern
    if(make_map)call save_maps()
  endif
  !
  if(base_up%status)  call base_up%free()
  if(base_down%status)call base_down%free()
  if(base_full%status)call base_full%free()
  if(mf_up%status)    call mf_up%free()
  if(mf_down%status)  call mf_down%free()
  if(mf_full%status)  call mf_full%free()
  call free_Abhz_EigenSolution()
  call free_Abhz()
  call reset_seed_wd()
  call MPI_Finalize(ierr)
  if(ierr/=MPI_SUCCESS)error stop "lcm_postprocess_Abhz: MPI_Finalize failed"

contains

  ! Read a KEY=VALUE option from the command line.
  ! stripped from SciFortran ;-)
  function get_option(key,default) result(value)
    character(len=*),intent(in) :: key,default
    character(len=512)          :: value,argument,arg_key
    integer                     :: i,separator
    !
    value=default
    do i=1,command_argument_count()
      call get_command_argument(i,argument)
      separator=index(argument,"=")
      if(separator<2)cycle
      arg_key=to_upper(adjustl(argument(:separator-1)))
      if(trim(arg_key)==to_upper(trim(key)))value=adjustl(argument(separator+1:))
    enddo
  end function get_option


  ! Parse the logical command-line option LCM_MAP.
  function parse_logical(value) result(flag)
    character(len=*),intent(in) :: value
    logical                     :: flag
    character(len=16)           :: normalized
    !
    normalized=to_lower(trim(adjustl(value)))
    select case(trim(normalized))
     case("t","true","1","yes","y")
      flag=.true.
     case("f","false","0","no","n")
      flag=.false.
     case default
      error stop "lcm_postprocess_Abhz: invalid LCM_MAP value"
    end select
  end function parse_logical


  ! Load converged local [Tz,Sz] fields required by the MF Hamiltonian.
  subroutine read_mf_parameters(values)
    real(8),allocatable,intent(out) :: values(:,:)
    !
    inquire(file="params.restart",exist=exists)
    if(.not.exists) &
      error stop "lcm_postprocess_Abhz: params.restart is missing"
    allocate(values(Nlat,2))
    call read_array("params.restart",values)
  end subroutine read_mf_parameters


  ! Preserve the periodic spectral-localizer scan as an independent
  ! diagnostic beside the LCM post-processing result.
  subroutine write_localizer_scan()
    real(8),parameter   :: ratios(9) = [0.25d0,0.35d0,0.45d0,0.50d0,0.55d0,0.65d0,0.80d0,1d0,1.25d0]
    real(8),allocatable :: scan(:,:)
    real(8)             :: local_chern(2),bound,scale
    integer             :: n,i,reference
    !
    if(.not.bhz_pbc)then
      if(rank==0)write(*,*) "Periodic localizer skipped: BHZ_PBC=F"
      return
    endif
    !
    select case(spin_blocks)
     case(0)
      bound=localizer_scale_bound(work_full)
     case(1,2)
      bound=localizer_scale_bound(work_up)
      if(spin_blocks==2)bound=max(bound,localizer_scale_bound(work_down))
     case default ;error stop "write_localizer_scan: invalid SPIN_BLOCKS"
    end select
    if(.not.(bound>0d0))error stop "write_localizer_scan: zero automatic scale"

    n        =1
    reference=1
    if(localizer_scale==0d0)then
      n=size(ratios)
      reference=findloc(ratios,1d0,dim=1)
    endif
    allocate(scan(4,n))
    do i=1,n
      scale=localizer_scale
      if(localizer_scale==0d0)scale=ratios(i)*bound
      scan(1:2,i)=[scale/bound,scale]
      select case(spin_blocks)
       case(0)
        scan(3,i)=periodic_localizer_chern(work_full,4,1,scale)
        scan(4,i)=periodic_localizer_chern(work_full,4,2,scale)
       case(1,2)
        scan(3,i)=periodic_localizer_chern(work_up,2,1,scale)
        if(spin_blocks==1)then
          scan(4,i)=-scan(3,i)
        else
          scan(4,i)=periodic_localizer_chern(work_down,2,1,scale)
        endif
      end select
    enddo
    local_chern=scan(3:4,reference)
    if(rank==0)then
      open(newunit=unit,file="localizer_eta_scan.dat", &
        status="replace",action="write",iostat=status)
      if(status/=0) &
        error stop "write_localizer_scan: cannot open eta scan output"
      write(unit,'(a)') "# 1.eta_over_eta_auto 2.eta 3.C_up 4.C_down"
      do i=1,n
        write(unit,'(4(es24.16,1x))')scan(:,i)
      enddo
      close(unit)
      call save_array("localizer_spin_chern.dat",local_chern)
      call save_array("localizer_chern_total.dat",sum(local_chern))
      call save_array("localizer_spin_chern_combination.dat", &
        0.5d0*(local_chern(1)-local_chern(2)))
    endif
    deallocate(scan)
  end subroutine write_localizer_scan


  ! Solve the requested dense LAPACK eigensystems and evaluate LCM.
  subroutine calculate_lapack_chern()
    method="lapack"
    topology_method="single_point"
    select case(spin_blocks)
     case(1)
      call get_Abhz_EigenSolution(work_up,density,eigvec,eigval)
      call move_alloc(eigvec,U_up)
      call move_alloc(eigval,Ev_up)
     case(2)
      call get_Abhz_EigenSolution(work_up,density,eigvec,eigval)
      call move_alloc(eigvec,U_up)
      call move_alloc(eigval,Ev_up)
      call get_Abhz_EigenSolution(work_down,density,eigvec,eigval)
      call move_alloc(eigvec,U_down)
      call move_alloc(eigval,Ev_down)
     case(0)
      call get_Abhz_EigenSolution(work_full,density,eigvec,eigval)
      call move_alloc(eigvec,U)
      call move_alloc(eigval,E)
      Nocc=count_occupied_levels(E,"LCM post-processing")
      Sz=kron(eye(Nlat),GammaS)
    end select
    chern=LCM_SpinChern_numbers()
    if(allocated(density))deallocate(density)
  end subroutine calculate_lapack_chern


  ! Write the two physical spin maps and their half-difference.
  subroutine save_maps()
    real(8),allocatable :: marker_spin(:,:)
    !
    marker_spin=0.5d0*(marker_up-marker_down)
    output_boundary=merge("PBC","OBC",bhz_pbc)
    call splot3d(trim(output_boundary)//"_Local_Chern_Marker_up.dat", &
      dble(arange(1,Nx)),dble(arange(1,Ny)),marker_up)
    call splot3d(trim(output_boundary)//"_Local_Chern_Marker_down.dat", &
      dble(arange(1,Nx)),dble(arange(1,Ny)),marker_down)
    call splot3d(trim(output_boundary)//"_Local_SpinChern_Marker.dat", &
      dble(arange(1,Nx)),dble(arange(1,Ny)),marker_spin)
  end subroutine save_maps

end program lcm_postprocess_Abhz
