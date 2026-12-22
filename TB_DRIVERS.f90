MODULE TB_DRIVERS
  USE COMMON
  USE TB_BUILD
  USE TB_SOLVE
  USE TB_LCM
  USE TB_LOCALIZER
  implicit none
  private

  public :: run_tb
  public :: run_lcm

contains

  ! Solve one serial realization for DRIVER_MODEL (bhz or km).
  ! DEFAULT_FILE is used unless INPUTFILE is specified.
  ! Save input, disorder and polarizations under PREFIX/seed_IDUM.
  subroutine run_tb(driver_model,default_file)
    character(len=*),intent(in)      :: driver_model,default_file
    integer,parameter                :: Norb=2
    real(8)                          :: z2
    !
    real(8),dimension(:),allocatable :: dens_up,dens_down
    real(8),dimension(:),allocatable :: dens_full
    integer                          :: ilat,iorb,io
    type(sparse_zmatrix_csr),target  :: spHup,spHdown
    type(sparse_zmatrix_csr),target  :: spHfull
    real(8),allocatable              :: Nii(:,:,:),Tzii(:),Szii(:)

    !
    ! Read the model selected by the executable.
    call parse_input_file(inputFILE,default_file)
    call read_input(inputFILE,driver_model)

    ! Work in primitive-cell coordinates for both lattices.
    call TB_set_ei([1d0,0d0],[0d0,1d0])
    call TB_set_bk([pi2,0d0],[0d0,pi2])

    ! Clean Bloch reference.
    write(*,*) "Solve homogeneous model with Nk="//str(Nk)
    allocate(Hk(Nso,Nso,Nk))
    call TB_build_model(Hk,hk_model,Nso,[Nx,Ny])
    z2 = Bloch_SpinChern(Hk,[Nx,Ny])
    write(*,*)"Bloch spin Chern:",z2
    deallocate(Hk)


    ! Start the seed-local calculation.
    call set_seed_wd()

    ! Build and solve the selected spin representation.
    call start_timer()
    select case(spin_blocks)
     case(1,2)
      call setup_tb(spH=spHup,spin=1)
      call get_tb_EigenSolution(spHup,dens_up)
      if(spin_blocks==1)then
        allocate(dens_down,source=dens_up)
      else
        call setup_tb(spH=spHdown,spin=-1,verbose=.false.)
        call get_tb_EigenSolution(spHdown,dens_down)
      endif
     case(0)
      call setup_tb(spH=spHfull,spin=0)
      call get_tb_EigenSolution(spHfull,dens_full)
      allocate(dens_up(2*Nlat),dens_down(2*Nlat))
      do ilat=1,Nlat
        do iorb=1,Norb
          dens_up(iorb+(ilat-1)*Norb)   = dens_full(iorb+(ilat-1)*Nso)
          dens_down(iorb+(ilat-1)*Norb) = dens_full(iorb+Norb+(ilat-1)*Nso)
        enddo
      enddo
    end select
    !
    call save_input_file(file_basename(inputFILE))
    allocate(Nii(Nlat,2,2))
    do ilat=1,Nlat
      do iorb=1,2
        io = iorb+(ilat-1)*2
        Nii(ilat,1,iorb) = dens_up(io)
        Nii(ilat,2,iorb) = dens_down(io)
      enddo
    enddo
    Szii = 0.5d0*(sum(Nii(:,1,:),dim=2)-sum(Nii(:,2,:),dim=2))
    Tzii = 0.5d0*(sum(Nii(:,:,1),dim=2)-sum(Nii(:,:,2),dim=2))
    write(*,*)"E(Tz), sd(Tz):",get_mean(Tzii),get_sd(Tzii)
    write(*,*)"E(Sz), sd(Sz):",get_mean(Szii),get_sd(Szii)
    call save_array("sz_"//str(idum)//".dat",Szii)
    call save_array("tz_"//str(idum)//".dat",Tzii)
    !
    ! Release the seed and restore the calling directory.
    if(allocated(dens_up))deallocate(dens_up)
    if(allocated(dens_down))deallocate(dens_down)
    if(allocated(dens_full))deallocate(dens_full)
    if(spHup%status)call spHup%free()
    if(spHdown%status)call spHdown%free()
    if(spHfull%status)call spHfull%free()
    call free_tb_EigenSolution()
    call free_tb()
    !
    call reset_seed_wd()
    call stop_timer("IDUM: "//str(idum))
    write(*,*)""

  end subroutine run_tb


  ! Post-process a saved seed for DRIVER_MODEL (bhz or km).
  ! Mean-field input is restricted to BHZ. Rashba requires the full
  ! matrix and disables the spin-conserving localizer by default.
  ! INPUTFILE must name the seed's saved `used.` input. Its model
  ! parameters, PREFIX and IDUM are read once; disorder and optional
  ! `params.restart` are then read from PREFIX/seed_IDUM. Command-line
  ! options select LCM_BACKEND=LAPACK or SCALAPACK, SOLUTION_KIND=free
  ! or mf, and optional LCM_MAP=true.
  ! The serial path runs with one process. The ScaLAPACK path uses the
  ! launched MPI ranks for one seed and writes results on rank zero.
  subroutine run_lcm(driver_model)
    USE MPI
    USE, INTRINSIC :: iso_fortran_env, ONLY: output_unit
    character(len=*),intent(in)      :: driver_model
    character(len=512)               :: ref_map_path

    type(sparse_zmatrix_csr),target  :: base_up,base_down,base_full
    type(sparse_zmatrix_csr),target  :: mf_up,mf_down,mf_full
    type(sparse_zmatrix_csr),pointer :: work_up=>null()
    type(sparse_zmatrix_csr),pointer :: work_down=>null()
    type(sparse_zmatrix_csr),pointer :: work_full=>null()
    type(scalapack_grid)             :: grid
    real(8),allocatable              :: density(:)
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
      if(ierr/=0)error stop "run_lcm: cannot redirect worker output"
    endif
    !
    call parse_input_file(inputFILE,"")
    if(len_trim(inputFILE)==0) &
      error stop "run_lcm: INPUTFILE must name a saved used.* input"
    if(index(file_basename(trim(inputFILE)),"used.")/=1) &
      error stop "run_lcm: INPUTFILE must name a saved used.* input"
    inquire(file=trim(inputFILE),exist=exists)
    if(.not.exists) &
      error stop "run_lcm: saved seed input does not exist"
    call read_input(trim(inputFILE),driver_model)
    ref_map_path = trim(get_option("REF_MAP",""))
    backend       =to_lower(str(get_option("LCM_BACKEND","lapack")))
    solution_kind =to_lower(str(get_option("SOLUTION_KIND","free")))
    make_map      =parse_logical(get_option("LCM_MAP","false"))
    do_localizer  =parse_logical(get_option("LOCALIZER",merge("false","true ",km_rashba/=0d0)))
    if(do_localizer.and.km_rashba/=0d0) &
      error stop "run_lcm: spin localizer requires KM_RASHBA=0"
    !
    select case(backend(1:1))
     case("l")
      backend="lapack"
     case("s")
      backend="scalapack"
     case default
      error stop "run_lcm: LCM_BACKEND must start with L or S"
    end select
    if(backend=="lapack".AND.nproc/=1)error stop "run_lcm: LAPACK backend requires one process"
    !
    select case(solution_kind(1:1))
     case("f")
      is_mf=.false.
     case("m")
      is_mf=.true.
     case default
      error stop "run_lcm: SOLUTION_KIND must be free or mf"
    end select
    !
    ! Enter the seed directory selected by PREFIX and IDUM from INPUTFILE.
    if(is_mf.and.model=="km")error stop "run_lcm: KM requires SOLUTION_KIND=free"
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
    if(is_mf)call read_mf_parameters(params)
    select case(spin_blocks)
     case(1,2)
      call setup_tb(spH=base_up,spin=1,verbose=.false.)
      work_up=>base_up
      if(is_mf)then
        mf_up=build_mf_Abhz(base_up,params,1)
        work_up=>mf_up
      endif
      if(spin_blocks==2)then
        call setup_tb(spH=base_down,spin=-1,verbose=.false.)
        work_down=>base_down
        if(is_mf)then
          mf_down=build_mf_Abhz(base_down,params,-1)
          work_down=>mf_down
        endif
      endif
     case(0)
      call setup_tb(spH=base_full,spin=0,verbose=.false.)
      work_full=>base_full
      if(is_mf)then
        mf_full=build_mf_Abhz(base_full,params,0)
        work_full=>mf_full
      endif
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
      if(make_map.and.len_trim(ref_map_path)>0)call compare_map_with_reference()
    endif
    !
    if(base_up%status)  call base_up%free()
    if(base_down%status)call base_down%free()
    if(base_full%status)call base_full%free()
    if(mf_up%status)    call mf_up%free()
    if(mf_down%status)  call mf_down%free()
    if(mf_full%status)  call mf_full%free()
    call free_tb_EigenSolution()
    call free_tb()
    call reset_seed_wd()
    call MPI_Finalize(ierr)
    if(ierr/=MPI_SUCCESS)error stop "run_lcm: MPI_Finalize failed"

  contains

    ! Read a KEY=VALUE option from the command line.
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
        error stop "run_lcm: invalid LCM_MAP value"
      end select
    end function parse_logical


    ! Load converged local [Tz,Sz] fields required by the MF Hamiltonian.
    subroutine read_mf_parameters(values)
      real(8),allocatable,intent(out) :: values(:,:)
      !
      inquire(file="params.restart",exist=exists)
      if(.not.exists) &
        error stop "run_lcm: params.restart is missing"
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
      if(.not.tb_pbc)then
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
       case default
        error stop "write_localizer_scan: invalid SPIN_BLOCKS"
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
       case(1,2)
        call get_tb_EigenSolution(work_up,density,U_up,Ev_up)
        if(spin_blocks==2)call get_tb_EigenSolution(work_down,density,U_down,Ev_down)
       case(0)
        call get_tb_EigenSolution(work_full,density,U,E)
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
      output_boundary=merge("PBC","OBC",tb_pbc)
      call splot3d(trim(output_boundary)//"_Local_Chern_Marker_up.dat", &
        dble(arange(1,Nx)),dble(arange(1,Ny)),marker_up)
      call splot3d(trim(output_boundary)//"_Local_Chern_Marker_down.dat", &
        dble(arange(1,Nx)),dble(arange(1,Ny)),marker_down)
      call splot3d(trim(output_boundary)//"_Local_SpinChern_Marker.dat", &
        dble(arange(1,Nx)),dble(arange(1,Ny)),marker_spin)
    end subroutine save_maps

    ! Reference values are in NumPy row-major order (y fastest).
    subroutine compare_map_with_reference()
      real(8),allocatable :: reference(:)
      real(8)             :: max_diff
      !
      if(file_length(ref_map_path)/=Nlat)error stop "run_lcm: invalid REF_MAP length"
      allocate(reference(Nlat))
      call read_array(ref_map_path,reference)
      max_diff = maxval(abs(0.5d0*(marker_up-marker_down) &
        -transpose(reshape(reference,[Ny,Nx]))))
      write(*,'(a,es12.4)')"Map comparison max|computed-reference|: ",max_diff
    end subroutine compare_map_with_reference
  end subroutine run_lcm

end MODULE TB_DRIVERS
