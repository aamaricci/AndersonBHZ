MODULE COMMON
  USE SCIFOR, operator(.mx.) => operator(.x.)
  USE DMFT_TOOLS
  implicit none

  integer                              :: Nso=0
  integer                              :: Nlat=0
  integer                              :: Nx=0
  integer                              :: Ny=0
  integer                              :: Nlso=0
  !
  complex(8),dimension(4,4),public     :: Gamma0
  complex(8),dimension(4,4),public     :: Gamma5
  complex(8),dimension(4,4),public     :: GammaX
  complex(8),dimension(4,4),public     :: GammaY
  complex(8),dimension(4,4),public     :: GammaS
  !
  integer                              :: Nk
  integer                              :: Nkpath,Npts,Nidum
  !Model parameters:
  character(len=512)                   :: inputFILE
  character(len=512)                   :: idumFILE
  character(len=512)                   :: prefix="."
  real(8)                              :: Wdis
  integer                              :: Idum
  integer                              :: disorder_type=0
  integer                              :: spin_blocks=0
  character(len=16)                    :: method="lapack"
  character(len=16)                    :: cheb_kind="jackson"
  integer,parameter,private            :: default_cheb_order=512
  integer                              :: cheb_order=default_cheb_order
  logical                              :: tb_pbc
  real(8)                              :: mh
  real(8)                              :: lambda
  real(8)                              :: wmix
  integer                              :: Lfreq
  real(8)                              :: wmin,wmax
  real(8)                              :: temp
  real(8)                              :: mu,ieta
  real(8)                              :: p_field
  real(8)                              :: it_error
  integer                              :: MaxIter
  logical                              :: with_lcm
  character(len=16)                    :: topology_method="single_point"
  integer,parameter,private            :: default_topology_runners=128
  integer                              :: topology_runners=default_topology_runners
  integer                              :: topology_min_runners=32
  real(8)                              :: topology_sem_tol=0.02d0
  real(8)                              :: localizer_scale=0d0
  !
  ! Lattice model selector and Kane-Mele parameters.
  character(len=16)                    :: model="bhz"
  real(8)                              :: km_t=1d0
  real(8)                              :: km_t2=0.25d0
  real(8)                              :: km_phase=1.5707963267948966d0  ! pi/2
  real(8)                              :: km_rashba=0d0
  real(8)                              :: km_mass=0d0
  !
  ! Internal orbital offset table: orbital_basis(io,alpha) is the
  ! fractional coordinate along e_alpha of orbital io within its cell.
  ! Allocated after Nso is known; default zero (BHZ square lattice).
  real(8),allocatable,dimension(:,:),public :: orbital_basis

  real(8)                              :: Uloc,Jh,sb_field
  !Random
  integer,allocatable,dimension(:)     :: list_idum
  character(len=255)                   :: here
  character(len=20)                    :: dir
  real(8),dimension(:,:),allocatable   :: LsCM
  !
  logical,private                      :: wd_active=.false.
  integer,private                      :: wd_seed=0
  character(len=:),allocatable,private :: previous_wd
  character(len=:),allocatable,private :: active_wd
  character(len=:),allocatable,private :: wd_prefix


contains

  subroutine parse_input_file(filename,default)
    ! Read INPUTFILE from the command line without list-directed
    ! character parsing. This preserves absolute paths, whose slash
    ! would otherwise terminate a list-directed Fortran READ.
    character(len=*),intent(out) :: filename
    character(len=*),intent(in)  :: default
    character(len=1024)          :: argument,key,value
    integer                      :: i,separator,n
    !
    filename = default
    do i=1,command_argument_count()
      call get_command_argument(i,argument)
      separator = index(argument,"=")
      if(separator<2)cycle
      key = to_upper(adjustl(argument(:separator-1)))
      if(trim(key)/="INPUTFILE")cycle
      value = adjustl(argument(separator+1:))
      n = len_trim(value)
      if(n>=2)then
        if((value(1:1)=="'".and.value(n:n)=="'").or. &
          (value(1:1)=='"'.and.value(n:n)=='"')) &
          value = value(2:n-1)
      endif
      if(len_trim(value)<1)error stop "parse_input_file: empty INPUTFILE"
      filename = trim(value)
      write(0,*)"Variable INPUTFILE updated to "//trim(filename)
    enddo
  end subroutine parse_input_file



  ! Read and validate the complete input contract for one AndersonBHZ
  ! driver. INPUTFILE is supplied by the caller and may come from the
  ! command line. METHOD is
  ! selected from its first letter: L means LAPACK and C Chebychev.
  ! DRIVER_MODEL defaults to bhz. Reject mismatched saved inputs.
  ! Each MPI rank reads the same parameters and fractional basis.
  subroutine read_input(InputFile,driver_model)
    character(len=*),optional,intent(in) :: driver_model
    character(len=16)                    :: expected
    character(len=*),intent(in)  :: InputFile
    !
    expected = "bhz"
    if(present(driver_model))expected=driver_model
    ! Common model, disorder and representation controls.
    call parse_input_variable(prefix,"PREFIX",InputFile,default=".")
    call parse_input_variable(Nx,"NX",InputFile,default=10)
    call parse_input_variable(Wdis,"WDIS",InputFile,default=0d0)
    call parse_input_variable(idum,"IDUM",InputFile,default=1234567)
    call parse_input_variable(model,"MODEL",InputFile,default=trim(expected),&
      comment="Lattice model: bhz or km")
    call parse_input_variable(km_t,"KM_T",InputFile,default=1d0)
    call parse_input_variable(km_t2,"KM_T2",InputFile,default=0.25d0)
    call parse_input_variable(km_phase,"KM_PHASE",InputFile,default=1.5707963267948966d0)
    if(expected=="km")call parse_input_variable(km_rashba,"KM_RASHBA",InputFile,default=0d0)
    call parse_input_variable(km_mass,"KM_MASS",InputFile,default=0d0)
    call parse_input_variable(disorder_type,"DISORDER_TYPE",InputFile,default=0)
    call parse_input_variable(tb_pbc,"BHZ_PBC",InputFile,default=.true.)
    call parse_input_variable(mh,"MH",InputFile,default=3d0)
    call parse_input_variable(lambda,"LAMBDA",InputFile,default=0.3d0)
    call parse_input_variable(spin_blocks,"SPIN_BLOCKS",InputFile,default=2,&
      comment="Spin representation: 0, 1 or 2")
    !
    ! Driver-specific physical and output controls.
    call parse_input_variable(Uloc,"ULOC",InputFile,default=1d0)
    call parse_input_variable(Jh,"JH",InputFile,default=0.125d0)
    call parse_input_variable(sb_field,"SB_FIELD",InputFile,default=0.01d0)
    call parse_input_variable(with_lcm,"WITH_LCM",InputFile,default=.false.)
    call parse_input_variable(topology_method,"TOPOLOGY_METHOD",InputFile, &
      default="single_point",comment="Single_point, stochastic or localizer")
    call parse_input_variable(topology_runners,"TOPOLOGY_RUNNERS", &
      InputFile,default=default_topology_runners, &
      comment="Maximum serial trace probes per spin stream")
    call parse_input_variable(topology_min_runners,"TOPOLOGY_MIN_RUNNERS", &
      InputFile,default=32,comment="Minimum probes before testing SEM")
    call parse_input_variable(topology_sem_tol,"TOPOLOGY_SEM_TOL", &
      InputFile,default=0.02d0,comment="Absolute spin Chern SEM target; zero uses fixed count")
    call parse_input_variable(localizer_scale,"LOCALIZER_SCALE", &
      InputFile,default=0d0,comment="Energy scale, zero selects a nine-point scan")
    !
    ! Solver and Chebychev controls.
    call parse_input_variable(method,"METHOD",InputFile,default="lapack",&
      comment="Solver method:Lapack, Chebychev")
    call parse_input_variable(cheb_order,"CHEB_ORDER",InputFile, &
      default=default_cheb_order)
    call parse_input_variable(cheb_kind,"CHEB_KIND",InputFile,default="jackson")
    !
    ! Chemical potential, frequency grid and convergence controls.
    call parse_input_variable(mu,"MU",InputFile,default=0d0)
    call parse_input_variable(ieta,"IETA",InputFile,default=4d-2)
    call parse_input_variable(Lfreq,"LFREQ",InputFile,default=1024)
    call parse_input_variable(wmin,"WMIN",InputFile,default=-10d0)
    call parse_input_variable(wmax,"WMAX",InputFile,default=10d0)
    call parse_input_variable(wmix,"WMIX",InputFile,default=0.5d0)
    call parse_input_variable(it_error,"IT_ERROR",InputFile,default=1d-5)
    call parse_input_variable(maxiter,"MAXITER",InputFile,default=100)
    !
    !
    ! Normalize the method from its first letter only.
    select case(to_lower(str(method(1:1))))
     case("l");method = "lapack"
     case("c");method = "chebychev"
     case default;error stop "read_input: METHOD must start with L or C"
    end select
    cheb_kind = to_lower(trim(cheb_kind))
    topology_method = to_lower(trim(topology_method))
    select case(topology_method)
    case("single_point","stochastic","localizer")
    case default
      error stop "read_input: invalid TOPOLOGY_METHOD"
    end select
    if(topology_runners<2) &
      error stop "read_input: TOPOLOGY_RUNNERS must be at least 2"
    if(topology_min_runners<2) &
      error stop "read_input: TOPOLOGY_MIN_RUNNERS must be at least 2"
    if(.not.(topology_sem_tol>=0d0)) &
      error stop "read_input: TOPOLOGY_SEM_TOL must be nonnegative"
    if(localizer_scale<0d0) &
      error stop "read_input: LOCALIZER_SCALE must be nonnegative"
    !
    ! Validate individual values and coupled selections.
    call validate_spin_selection("read_input")
    model = to_lower(trim(model))
    if(model/="bhz".and.model/="km") &
      error stop "read_input: MODEL must be bhz or km"
    if(model/=expected)error stop "read_input: MODEL does not match driver"
    if(model=="km".and.km_rashba/=0d0.and.spin_blocks/=0) &
      error stop "read_input: KM_RASHBA requires SPIN_BLOCKS=0"
    if(model=="km".and.disorder_type/=0) &
      error stop "read_input: KM supports only DISORDER_TYPE=0"
    if(Nx<2)error stop "read_input: lattice size must be at least 2"
    if(Wdis<0d0)error stop "read_input: WDIS must be nonnegative"
    if(lambda<0d0)error stop "read_input: LAMBDA must be nonnegative"
    if(cheb_order<1)error stop "read_input: CHEB_ORDER must be positive"
    if(str(cheb_kind)/="none".and.str(cheb_kind)/="jackson") &
      error stop "read_input: CHEB_KIND must be none or jackson"
    if(wmax<=wmin)error stop "read_input: require WMAX > WMIN"
    if(ieta<=0d0)error stop "read_input: IETA or EPS must be positive"
    if(wmix<=0d0.or.wmix>1d0)error stop "read_input: require 0 < WMIX <= 1"
    if(it_error<=0d0.or.maxiter<1)error stop "read_input: invalid convergence controls"
    if(Lfreq<1)error stop "read_input: LFREQ must be positive"
    if(Uloc<0d0.or.Jh<0d0)error stop "read_input: ULOC and JH must be nonnegative"
    !
    ! Derived dimensions and common numerical controls.
    Ny   = Nx
    Nk   = Nx*Ny
    Nlat = Nk
    Nso  = 4
    Nlso = Nlat*Nso
    if(allocated(orbital_basis))deallocate(orbital_basis)
    allocate(orbital_basis(Nso,2))
    orbital_basis = 0d0
    ! Site-major order (A up,B up,A down,B down).
    if(model=="km")orbital_basis(2:4:2,:) = 1d0/3d0
    temp = 0d0
    call add_ctrl_var(2,"NORB")
    call add_ctrl_var(2,"NSPIN")
    call add_ctrl_var(mu,"xmu")
    call add_ctrl_var(wmin,"wini")
    call add_ctrl_var(wmax,"wfin")
    call add_ctrl_var(ieta,"eps")
    call print_input()
    call setup_GammaMatrices()
  end subroutine read_input


  ! Initialize the local spin-orbital operators for the BHZ basis.
  subroutine setup_GammaMatrices()
    gamma0 = kron( pauli_sigma_0, pauli_tau_0)
    gammaX = kron( pauli_sigma_z, pauli_tau_x)
    gammaY = kron( pauli_sigma_0,-pauli_tau_y)
    gamma5 = kron( pauli_sigma_0, pauli_tau_z)
    gammaS = kron( pauli_sigma_z, pauli_tau_0)
  end subroutine setup_GammaMatrices



  ! Validate the global spin representation selected by the input.
  ! SPIN_BLOCKS=1 solves the up sector and obtains down by time
  ! reversal, SPIN_BLOCKS=2 solves both sectors independently, and
  ! SPIN_BLOCKS=0 uses the complete 4x4 spin-orbital Hamiltonian.
  ! The one-sector representation is invalid for longitudinal spin
  ! disorder because DISORDER_TYPE=2 breaks time-reversal symmetry.
  subroutine validate_spin_selection(caller)
    character(len=*),intent(in) :: caller
    if(.not.any(spin_blocks==[0,1,2]))error stop trim(caller)//": SPIN_BLOCKS must be 0, 1 or 2"
    if(disorder_type<0.or.disorder_type>2)error stop trim(caller)//": DISORDER_TYPE must be in [0,2]"
    if(spin_blocks==1.and.disorder_type==2)error stop trim(caller)//": Sz disorder requires SPIN_BLOCKS=0 or 2"
  end subroutine validate_spin_selection




  ! Enter PREFIX/seed_<IDUM> and retain the caller's absolute working
  ! directory. Repeated calls for the active seed are harmless. Call
  ! reset_seed_wd before changing IDUM or PREFIX.
  subroutine set_seed_wd()
    character(len=4096)          :: location
    character(len=:),allocatable :: destination
    integer                      :: status
    !
    if(len_trim(prefix)==0) &
      error stop "set_seed_wd: PREFIX must be a nonempty directory"
    if(wd_active)then
      if(idum/=wd_seed.or.trim(prefix)/=wd_prefix) &
        error stop "set_seed_wd: reset the working directory first"
      call getcwd(location,status)
      if(status/=0.or.trim(location)/=active_wd) &
        error stop "set_seed_wd: active working directory changed"
      return
    endif
    !
    call getcwd(location,status)
    if(status/=0)error stop "set_seed_wd: cannot read working directory"
    previous_wd = trim(location)
    destination = trim(prefix)//"/seed_"//str(idum)
    call make_output_directory(destination)
    call chdir(destination,status)
    if(status/=0)error stop "set_seed_wd: cannot enter seed directory"
    call getcwd(location,status)
    if(status/=0)error stop "set_seed_wd: cannot resolve seed directory"
    active_wd = trim(location)
    wd_prefix = trim(prefix)
    wd_seed   = idum
    wd_active = .true.
  end subroutine set_seed_wd

  ! Restore the absolute working directory saved by set_seed_wd.
  subroutine reset_seed_wd()
    integer :: status
    !
    if(.not.wd_active)return
    call chdir(previous_wd,status)
    if(status/=0)error stop "reset_seed_wd: cannot restore working directory"
    wd_active = .false.
    wd_seed   = 0
    deallocate(previous_wd,active_wd,wd_prefix)
  end subroutine reset_seed_wd

  ! Return the active seed directory, or its path relative to the caller.
  function seed_directory() result(folder)
    character(len=:),allocatable :: folder
    !
    if(wd_active)then
      if(idum/=wd_seed.or.trim(prefix)/=wd_prefix) &
        error stop "seed_directory: active seed and PREFIX disagree"
      folder = active_wd
    else
      folder = trim(prefix)//"/seed_"//str(idum)
    endif
  end function seed_directory








  function file_basename(path) result(name)
    character(len=*),intent(in)      :: path
    character(len=:),allocatable     :: name
    integer                          :: separator
    !
    separator = scan(trim(path),"/",back=.true.)
    name = path(separator+1:len_trim(path))
  end function file_basename


  subroutine make_output_directory(path)
    ! Create PATH recursively. Quote it as a single shell argument.
    character(len=*),intent(in)  :: path
    character(len=:),allocatable :: quoted
    integer                      :: i,status,command_status
    !
    quoted = "'"
    do i=1,len_trim(path)
      if(path(i:i)=="'")then
        quoted = quoted//"'"//achar(34)//"'"//achar(34)//"'"
      else
        quoted = quoted//path(i:i)
      endif
    enddo
    quoted = quoted//"'"
    call execute_command_line("mkdir -p "//quoted,exitstat=status, &
      cmdstat=command_status)
    if(command_status/=0.or.status/=0) &
      error stop "make_output_directory: cannot create output directory"
  end subroutine make_output_directory




  ! Return the zero-temperature Fermi weight Theta(-X). As an
  ! ELEMENTAL function it accepts both scalar and array arguments.
  elemental function fermi_zero(x) result(fermi_weight)
    real(8),intent(in) :: x
    real(8)            :: fermi_weight
    !
    if(x<0d0)then
      fermi_weight = 1d0
    elseif(x>0d0)then
      fermi_weight = 0d0
    else
      fermi_weight = 0.5d0
    endif
  end function fermi_zero





  function xcoord(ilat) result(ix)
    integer :: ilat
    integer :: ix
    ix = mod(ilat,Nx);if(ix==0)ix=Nx
  end function xcoord

  function ycoord(ilat) result(iy)
    integer :: ilat
    integer :: iy
    iy = (ilat-1)/Nx+1
  end function ycoord

  function afm_sign(ilat) result(afm)
    integer :: ilat
    integer :: Afm
    integer :: ix,iy
    ix  = xcoord(ilat)
    iy  = ycoord(ilat)
    Afm = (-1)**(ix+(iy-1))
  end function afm_sign

  function afm_vec() result(afm)
    real(8),dimension(Nlat) :: Afm
    integer                 :: ilat
    do ilat=1,Nlat
      Afm(ilat) = afm_sign(ilat)
    enddo
  end function afm_vec

  function get_AFMmean(Szii) result(eSz)
    real(8),dimension(Nlat) :: Szii
    real(8)                 :: eSz
    integer,dimension(Nlat) :: Afm
    integer :: ilat
    do ilat=1,Nlat
      Afm(ilat) = afm_sign(ilat)
    enddo
    eSz = get_mean(Szii*Afm)
  end function get_AFMmean





  !------------------------------------------------------------------
  ! Checks whether all the dimensions of the systems have been set
  ! properly in the calling procedure.
  !------------------------------------------------------------------
  subroutine check_dimension(caller)
    character(len=*) :: caller
    if(Nlso==0)stop str(caller)//" error: Nlso not set"
    if(Nso==0)stop str(caller)//" error: Nso not set"
    if(Nx==0)stop str(caller)//" error: Nx not set"
    if(Ny==0)stop str(caller)//" error: Ny not set"
    if(Nlat==0)stop str(caller)//" error: Nlat not set"
    if(Nlat/=Nx*Ny)stop str(caller)//" error: Nlat != Nx*Ny"
  end subroutine check_dimension




  subroutine read_list_idum(idumFILE,Nidum)
    character(len=*) :: idumFILE
    integer          :: Nidum,unit,id,ii
    logical          :: iexist
    inquire(file=str(idumFILE),exist=iexist)
    if(iexist)then
      Nidum = file_length(str(idumFILE))
      allocate(list_idum(Nidum))
      open(unit=free_unit(unit),file=str(idumFILE))
      do ii=1,Nidum
        read(unit,*)id,list_idum(ii)
      enddo
      close(unit)
    else
      Nidum = 1
      allocate(list_idum(Nidum))
      list_idum = idum
    endif
  end subroutine read_list_idum





  function build_frequency_array(axis) result(wfreq)
    character(len=*)                    :: axis
    complex(8),dimension(:),allocatable :: wfreq
    if(allocated(wfreq))deallocate(wfreq)
    allocate(wfreq(Lfreq))
    !
    select case(to_lower(axis))
     case default;
      stop "build_frequency_array ERROR: axis undefined. axis=[matsubara,realaxis]"
     case("matsubara","mats","m")
      wfreq = dcmplx(0d0,pi*temp*(2*arange(1,Lfreq)-1))
     case("realaxis","real","r")
      wfreq = dcmplx(linspace(wmin,wmax,Lfreq),ieta)
    end select
    return
  end function build_frequency_array


  function reshape_rank4_to_rank2(MatNN,Nso,Nlat) result(Kmat)
    integer                                 :: Nso,Nlat
    complex(8),dimension(Nso,Nso,Nlat,Nlat) :: MatNN
    complex(8),dimension(Nso*Nlat,Nso*Nlat) :: Kmat
    integer                                 :: iso,jso,i,j,ii,jj
    do concurrent(i=1:Nlat,j=1:Nlat,iso=1:Nso,jso=1:Nso)
      ii = iso + (i-1)*Nso
      jj = jso + (j-1)*Nso
      Kmat(ii,jj) = MatNN(iso,jso,i,j)
    enddo
  end function reshape_rank4_to_rank2

  function reshape_rank2_to_rank4(Kmat,Nso,Nlat) result(MatNN)
    integer                                 :: Nso,Nlat
    complex(8),dimension(Nso*Nlat,Nso*Nlat) :: Kmat
    complex(8),dimension(Nso,Nso,Nlat,Nlat) :: MatNN
    integer                                 :: iso,jso,i,j,ii,jj
    do concurrent(i=1:Nlat,j=1:Nlat,iso=1:Nso,jso=1:Nso)
      ii = iso + (i-1)*Nso
      jj = jso + (j-1)*Nso
      MatNN(iso,jso,i,j)  =  Kmat(ii,jj)
    enddo
  end function reshape_rank2_to_rank4



  function reshape_rank3_to_rank5(MatNN,Nspin,Norb,Nlat) result(Kmat)
    integer                                          :: Nspin,Norb,Nlat
    complex(8),dimension(Nlat,Nspin*Norb,Nspin*Norb) :: MatNN
    complex(8),dimension(Nlat,Nspin,Nspin,Norb,Norb) :: Kmat
    integer                                          :: ilat
    integer                                          :: ispin,jspin
    integer                                          :: iorb,jorb
    integer                                          :: io,jo
    do concurrent(ilat=1:Nlat,ispin=1:Nspin,jspin=1:Nspin,iorb=1:Norb,jorb=1:Norb)
      io = iorb + (ispin-1)*Norb
      jo = jorb + (jspin-1)*Norb
      Kmat(ilat,ispin,jspin,iorb,jorb) = MatNN(ilat,io,jo)
    enddo
  end function reshape_rank3_to_rank5

  function reshape_rank5_to_rank3(Kmat,Nspin,Norb,Nlat) result(MatNN)
    integer                                          :: Nspin,Norb,Nlat
    complex(8),dimension(Nlat,Nspin,Nspin,Norb,Norb) :: Kmat
    complex(8),dimension(Nlat,Nspin*Norb,Nspin*Norb) :: MatNN
    integer                                          :: ilat
    integer                                          :: ispin,jspin
    integer                                          :: iorb,jorb
    integer                                          :: io,jo
    do concurrent(ilat=1:Nlat,ispin=1:Nspin,jspin=1:Nspin,iorb=1:Norb,jorb=1:Norb)
      io = iorb + (ispin-1)*Norb
      jo = jorb + (jspin-1)*Norb
      MatNN(ilat,io,jo) = Kmat(ilat,ispin,jspin,iorb,jorb)
    enddo
  end function reshape_rank5_to_rank3



  function gf_reshape(MatNN,Nspin,Norb,Nlat) result(Kmat)
    integer                                                :: Nspin,Norb,Nlat
    complex(8),dimension(Nlat,Nspin*Norb,Nspin*Norb,Lfreq) :: MatNN
    complex(8),dimension(Nlat,Nspin,Nspin,Norb,Norb,Lfreq) :: Kmat
    integer                                                :: i
    do i=1,Lfreq
      Kmat(:,:,:,:,:,i) = reshape_rank3_to_rank5(MatNN(:,:,:,i),Nspin,Norb,Nlat)
    enddo
  end function gf_reshape


  subroutine add_to(vec,vals)
    real(8),dimension(:),allocatable,intent(inout) :: vec
    real(8),dimension(:),intent(in)                :: vals
    real(8)                                        :: val
    real(8),dimension(:),allocatable               :: tmp
    integer                                        :: i,n,m
    !
    m = size(vals)
    if (allocated(vec)) then
      n = size(vec)
      allocate(tmp(n+m))
      tmp(:n) = vec
      call move_alloc(tmp,vec)
      n = n + m
    else
      n = m
      allocate(vec(n))
    end if
    !
    !Put val as last m entries:
    vec(n-m+1:n) = vals
    !
    if(allocated(tmp))deallocate(tmp)
  end subroutine add_to





  ! Set the internal orbital offset table from the caller-supplied array.
  ! BASIS must have shape [Nso,2]; orbital_basis is allocated to that shape.
  ! Fractional coordinates: orbital_basis(io,alpha) is the offset of orbital
  ! io along direction alpha (in units of e_alpha). Default is zero (BHZ).
  subroutine set_orbital_basis(basis)
    real(8),intent(in) :: basis(:,:)
    !
    if(size(basis,1)/=Nso.or.size(basis,2)/=2) &
      error stop "set_orbital_basis: basis must have shape [Nso,2]"
    if(allocated(orbital_basis))deallocate(orbital_basis)
    allocate(orbital_basis(Nso,2))
    orbital_basis = basis
  end subroutine set_orbital_basis


end module COMMON
