MODULE TB_LCM
  ! Module guide:
  ! 1. LCM_SpinChern_numbers and LCM_SpinChern_marker are generic public
  !    entry points. LAPACK forms use the eigensystem held by TB_SOLVE;
  !    ScaLAPACK forms take SCALAPACK_GRID and sparse Hamiltonians.
  ! 2. Chern numbers and local Chern-marker maps are grouped by task.
  !    Marker implementations are further grouped into OBC and PBC.
  ! 3. The global single-point Chern number uses periodic-gauge twists.
  !    Local maps select the OBC or PBC expression from BHZ_PBC.
  !    ScaLAPACK evaluates the same expressions on block-cyclic matrices
  !    and reduces only the site maps.
  ! 4. Backend-specific algebra and numerical helpers are kept at the
  !    end of the module.
  !
  ! References used by the real-space formulas are documented beside
  ! their implementations: Ceresoli-Resta (2007), Bianco-Resta (2011),
  ! and Bau-Marrazzo (2024).
  USE COMMON
  USE TB_BUILD, only: Sz
  USE TB_SOLVE
  USE mpi
  implicit none
  private

  public :: Bloch_Chern
  public :: Bloch_SpinChern
  !
  public :: LCM_SpinChern_numbers
  public :: LCM_SpinChern_marker
  !
  public :: scalapack_grid
  public :: grid_init_scalapack
  public :: grid_free_scalapack

  type,public :: scalapack_grid
    integer :: comm   = MPI_COMM_NULL
    integer :: rank   =-1
    integer :: nproc  = 0
    integer :: context=-1
    integer :: nprow  = 0
    integer :: npcol  = 0
    integer :: myrow  =-1
    integer :: mycol  =-1
    integer :: block  = 64
    logical :: active = .false.
  end type scalapack_grid


  ! Global spin-Chern values. The LAPACK specific uses the current
  ! TB_SOLVE state. The ScaLAPACK specific accepts a grid and CSR
  ! Hamiltonians; its values are replicated on every MPI rank. Optional
  ! marker outputs must be supplied as an up/down pair.
  interface LCM_SpinChern_numbers
    module procedure :: LCM_SpinChern_numbers_lapack
    module procedure :: LCM_SpinChern_numbers_scalapack
  end interface LCM_SpinChern_numbers


  ! Local spin-Chern-marker maps. Both specifics return [Nx,Ny] maps;
  ! the ScaLAPACK result is replicated on every MPI rank.
  interface LCM_SpinChern_marker
    module procedure :: LCM_SpinChern_marker_lapack
    module procedure :: LCM_SpinChern_marker_scalapack
  end interface LCM_SpinChern_marker

  real(8),parameter  :: scalapack_mu_tol=1d-12
  real(8),parameter  :: scalapack_spin_tol=1d-10


contains

  !==================================================================
  ! CLEAN-BLOCH CHERN NUMBERS
  !==================================================================
  !+------------------------------------------------------------------+
  ! Compute the Chern number of a clean Bloch Hamiltonian on a periodic
  ! k mesh. The method sums gauge-invariant discretized Berry fluxes
  ! over Brillouin-zone plaquettes and may also write their local
  ! values.
  !+------------------------------------------------------------------+
  function Bloch_Chern(Hk,Nkvec,plot_berry) result(chern)
    complex(8),intent(in),dimension(:,:,:)    :: Hk    ![Nlso][Nlso][Nktot]
    integer,intent(in),dimension(2)           :: Nkvec ![Nk1][Nk2]: prod(Nkvec)=Nktot
    logical,optional                          :: plot_berry
    real(8)                                   :: Chern
    !
    integer                                   :: Nocc
    integer                                   :: Nktot
    integer                                   :: Nkx,Nky
    integer                                   :: i,j
    integer                                   :: ikx,iky
    integer                                   :: ikxP,ikyP
    integer                                   :: ik,iocc
    complex(8),dimension(:,:),allocatable     :: Eigvec ![Nlso][Nlso]
    real(8),dimension(:),allocatable          :: Eigval ![Nlso]
    complex(8),dimension(:,:,:),allocatable   :: Gmat
    complex(8),dimension(:,:,:,:),allocatable :: BlochStates ![Nkx][Nky][Noccupied][Nlso]
    complex(8),dimension(4)                   :: Ulink
    real(8),dimension(:,:),allocatable        :: BerryCurvature
    real(8)                                   :: berry_phase
    integer                                   :: unit
    logical                                   :: bool
    !
    bool = .false.;if(present(plot_berry))bool=plot_berry
    !
    Nocc  = Nso/2
    Nkx   = Nkvec(1)
    Nky   = Nkvec(2)
    Nktot = product(Nkvec)
    call assert_shape(Hk,[Nso,Nso,Nktot],"Get_Chern_NUmber","Hk")
    if(Nkx*Nky/=Nktot)stop "ERROR Get_Chern_Number: Nktot = prod(Nkvec)"
    !
    !
    !1. Get the Bloch states from H(:,:,k)
    allocate(Eigvec(Nso,Nso))
    allocate(Eigval(Nso))
    allocate(BlochStates(Nkx,Nky,Nocc,Nso))
    allocate(BerryCurvature(Nkx,Nky))
    allocate(Gmat(4,Nocc,Nocc))
    ik=0
    do ikx=1,Nkx
      do iky=1,Nky
        ik=ik+1
        Eigvec = Hk(:,:,ik)
        call eigh(Eigvec,Eigval)
        do iocc=1,Nocc
          BlochStates(ikx,iky,iocc,:) = Eigvec(:,iocc)
        enddo
      enddo
    enddo
    deallocate(Eigvec,Eigval)
    !
    !
    !2. Evaluate the Berry Curvature
    chern=0d0
    do ikx= 1, Nkx
      ikxP = modulo(ikx,Nkx) + 1
      do iky= 1, Nky
        ikyP = modulo(iky,Nky) + 1
        !
        if(Nocc==1)then
          Ulink(1) = dot_product(BlochStates(ikx,iky,1,:)  , BlochStates(ikx,ikyP,1,:))
          Ulink(2) = dot_product(BlochStates(ikx,ikyP,1,:) , BlochStates(ikxP,ikyP,1,:))
          Ulink(3) = dot_product(BlochStates(ikxP,ikyP,1,:), BlochStates(ikxP,iky,1,:))
          Ulink(4) = dot_product(BlochStates(ikxP,iky,1,:) , BlochStates(ikx,iky,1,:))
        else
          do concurrent(i=1:Nocc,j=1:Nocc)
            gmat(1,i,j) = dot_product(BlochStates(ikx,iky,i,:)  , BlochStates(ikx,ikyP,j,:))
            gmat(2,i,j) = dot_product(BlochStates(ikx,ikyP,i,:) , BlochStates(ikxP,ikyP,j,:))
            gmat(3,i,j) = dot_product(BlochStates(ikxP,ikyP,i,:), BlochStates(ikxP,iky,j,:))
            gmat(4,i,j) = dot_product(BlochStates(ikxP,iky,i,:) , BlochStates(ikx,iky,j,:))
          enddo
          Ulink(1) = det(gmat(1,:,:))
          Ulink(2) = det(gmat(2,:,:))
          Ulink(3) = det(gmat(3,:,:))
          Ulink(4) = det(gmat(4,:,:))
        endif
        !
        berry_phase             = dimag(zlog( product(Ulink(:))  ))
        chern                   = chern + berry_phase/pi2
        BerryCurvature(ikx,iky) = berry_phase!*one_over_area=Nkx/pi2*Nkx/pi2
        !
      enddo
    enddo
    !
    open(unit=free_unit(unit),file="Hk_to_Chern.dat")
    write(unit,*)chern
    close(unit)
    !
    if(bool)&
      call splot3d("Berry_Curvature.dat",&
      linspace(0d0,pi2,Nkx,iend=.false.),&
      linspace(0d0,pi2,Nky,iend=.false.),&
      BerryCurvature(:Nkx,:Nky))
  end function Bloch_Chern


  !+------------------------------------------------------------------+
  ! Serial half-filled Bloch reference on a periodic NKVEC mesh.
  ! HK is [4,4,product(NKVEC)]. SPIN=1,2 selects one sector and
  ! SPIN=0 (default) returns their signed half difference. Optional
  ! BERRY(Nkx,Nky) contains the corresponding plaquette contributions.
  ! KM uses projected spin and requires a gap about zero in P Sz P.
  ! BHZ retains the legacy energy ordering and sign convention.
  function Bloch_SpinChern(Hk,Nkvec,spin,berry) result(sp_chern)
    complex(8),intent(in),dimension(:,:,:)      :: Hk    ![Nlso][Nlso][Nktot]
    integer,intent(in),dimension(2)             :: Nkvec ![Nk1][Nk2]: prod(Nkvec)=Nktot
    integer,optional,intent(in)                 :: spin
    real(8),dimension(:,:),allocatable,optional :: berry
    real(8)                                     :: sp_chern
    !
    complex(8)                                  :: projected(2,2)
    real(8)                                     :: polarization(2)
    integer                                     :: spin_
    integer                                     :: Nocc
    integer                                     :: Nktot
    integer                                     :: Nkx,Nky
    integer                                     :: ispin
    integer                                     :: ikx,iky
    integer                                     :: ikxP,ikyP
    integer                                     :: ik,iocc
    complex(8),dimension(:,:),allocatable       :: Eigvec ![Nlso][Nlso]
    real(8),dimension(:),allocatable            :: Eigval ![Nlso]
    complex(8),dimension(:,:,:,:),allocatable   :: BlochStates ![Nkx][Nky][Noccupied][Nlso]
    complex(8),dimension(4)                     :: Ulink
    real(8)                                     :: flux(2),weight(2),chern(2)
    integer                                     :: unit
    !
    spin_ = 0
    if(present(spin))spin_=spin
    select case(spin_)
     case(0)
      weight = [0.5d0,-0.5d0]
      if(model=="bhz")weight = -weight
     case(1,2)
      weight = 0d0
      weight(spin_) = 1d0
     case default
      error stop "Bloch_SpinChern: SPIN must be 0, 1 or 2"
    end select
    Nocc  = Nso/2
    Nkx   = Nkvec(1)
    Nky   = Nkvec(2)
    Nktot = product(Nkvec)
    call assert_shape(Hk,[Nso,Nso,Nktot],"Get_Chern_NUmber","Hk")
    if(Nkx*Nky/=Nktot)stop "ERROR Get_Chern_Number: Nktot = prod(Nkvec)"
    !
    !
    !1. Get the Bloch states from H(:,:,k)
    allocate(Eigvec(Nso,Nso))
    allocate(Eigval(Nso))
    allocate(BlochStates(Nkx,Nky,Nocc,Nso))
    if(present(berry))then
      if(allocated(berry))deallocate(berry)
      allocate(berry(Nkx,Nky))
    endif
    !
    ik=0
    do ikx=1,Nkx
      do iky=1,Nky
        ik=ik+1
        Eigvec = Hk(:,:,ik)
        call eigh(Eigvec,Eigval)
        ! Resolve the occupied KM doublet by projected spin. Energy
        ! ordering alone mixes the sectors at Kramers degeneracies.
        if(model=="km")then
          projected = matmul(conjg(transpose(Eigvec(:,:2))), &
            matmul(GammaS,Eigvec(:,:2)))
          call eigh(projected,polarization)
          if(polarization(1)>=-1d-10.or.polarization(2)<=1d-10) &
            error stop "Bloch_SpinChern: closed projected spin gap"
          Eigvec(:,:2) = matmul(Eigvec(:,:2),projected(:,2:1:-1))
        endif
        do iocc=1,Nocc
          BlochStates(ikx,iky,iocc,:) = Eigvec(:,iocc)
        enddo
      enddo
    enddo
    deallocate(Eigvec,Eigval)
    !
    !
    ! Accumulate oriented plaquette phases in each sector.
    chern=0d0
    do ikx= 1, Nkx
      ikxP = modulo(ikx,Nkx) + 1
      do iky= 1, Nky
        ikyP = modulo(iky,Nky) + 1
        !
        flux = 0d0
        do ispin=1,2
          if(weight(ispin)==0d0)cycle
          Ulink(1) = dot_product(BlochStates(ikx,iky,ispin,:),BlochStates(ikx,ikyP,ispin,:))
          Ulink(2) = dot_product(BlochStates(ikx,ikyP,ispin,:),BlochStates(ikxP,ikyP,ispin,:))
          Ulink(3) = dot_product(BlochStates(ikxP,ikyP,ispin,:),BlochStates(ikxP,iky,ispin,:))
          Ulink(4) = dot_product(BlochStates(ikxP,iky,ispin,:),BlochStates(ikx,iky,ispin,:))
          flux(ispin) = dimag(zlog(product(Ulink)))/pi2
        enddo
        chern = chern + flux
        if(present(berry))berry(ikx,iky) = dot_product(weight,flux)
      enddo
    enddo
    !
    sp_chern = dot_product(weight,chern)
    if(spin_==0)then
      open(newunit=unit,file="Hk_to_z2.dat",status="replace")
    else
      open(newunit=unit,file="Hk_to_spin_Chern_s"//str(spin_)//".dat",status="replace")
    endif
    write(unit,*)sp_chern
    close(unit)
  end function Bloch_SpinChern






  !==================================================================
  ! GLOBAL SINGLE-POINT CHERN NUMBERS
  !==================================================================
  ! Return the two serial LAPACK single-point Chern invariants for the
  ! physical spin sectors selected by SPIN_BLOCKS. Eigenvectors and
  ! spectra must already be present in TB_SOLVE module state.
  !
  ! Implement the dense branch of LCM_SpinChern_numbers. Conserved-spin
  ! modes use their occupied bases; full mode splits the occupied space
  ! through the spectrum of P Sz P.
  function LCM_SpinChern_numbers_lapack() result(chern)
    real(8) :: chern(2)
    if(method/="lapack")error stop "LCM_SpinChern_numbers: serial LCM requires LAPACK"
    select case(spin_blocks)
     case(1)
      call setup_occupied_bases_lapack()
      chern(1) = single_point_chern_basis_lapack(Uocc_up)
      chern(2) = -chern(1)
     case(2)
      call setup_occupied_bases_lapack()
      chern(1) = single_point_chern_basis_lapack(Uocc_up)
      chern(2) = single_point_chern_basis_lapack(Uocc_down)
     case(0)
      if(.not.allocated(U).or..not.allocated(E)) &
        error stop "LCM_SpinChern_numbers: full eigensystem is not set"
      chern(1) = single_point_spin_chern_lapack(spin=2)
      chern(2) = single_point_spin_chern_lapack(spin=1)
     case default
      error stop "LCM_SpinChern_numbers: invalid SPIN_BLOCKS"
    end select
  end function LCM_SpinChern_numbers_lapack



  ! Calculate the two spin-resolved single-point LCM values.
  ! The Hamiltonian is supplied as the existing sparse CSR object and
  ! converted directly into local block-cyclic pieces. Dense matrices
  ! remain in their local distributed storage; no global gather occurs.
  !
  ! SPIN_BLOCKS=1 diagonalizes the up block and obtains down by time
  ! reversal. SPIN_BLOCKS=2 solves both blocks. SPIN_BLOCKS=0 solves
  ! the full Hamiltonian, diagonalizes P Sz P, then evaluates both
  ! projected spin sectors. CHERN is replicated on all ranks.
  ! MARKER_UP and MARKER_DOWN are optional but must be supplied
  ! together; each replicated result has shape [Nx,Ny]. They use the
  ! same PBC dual-state or OBC projector expression as the LAPACK map.
  ! No dense matrix is gathered: only the small site maps are reduced.
  function LCM_SpinChern_numbers_scalapack(grid,spHup,spHdown,spHfull,marker_up,marker_down) result(chern)
    type(scalapack_grid),intent(in)              :: grid
    type(sparse_zmatrix_csr),optional,intent(in) :: spHup,spHdown,spHfull
    real(8),allocatable,optional,intent(out)     :: marker_up(:,:)
    real(8),allocatable,optional,intent(out)     :: marker_down(:,:)
    real(8)                                      :: chern(2)
    complex(8),allocatable                       :: uocc(:,:)
    integer                                      :: nocc
    logical                                      :: want_map
    !
    if(.NOT.grid%active)error stop "LCM_SpinChern_numbers: inactive ScaLAPACK grid"
    want_map=present(marker_up).OR.present(marker_down)
    if(want_map.AND.(.NOT.present(marker_up).OR..NOT.present(marker_down)))error stop "LCM_SpinChern_numbers: both marker maps are required"
    !
    select case(spin_blocks)
     case default ; error stop "LCM_SpinChern_numbers: invalid SPIN_BLOCKS"
      !
     case(1)
      if(.not.present(spHup))error stop "LCM_SpinChern_numbers: missing SPHUP"
      !
      call occupied_basis_scalapack(grid,spHup,uocc,nocc)
      chern(1)=single_point_chern_scalapack(grid,uocc,nocc,2)
      chern(2)=-chern(1)
      if(want_map)then
        call single_point_marker_map_scalapack(grid,uocc,nocc,2,marker_up)
        allocate(marker_down,source=-marker_up)
      endif
      !
      !
     case(2)
      if(.not.present(spHup).or..not.present(spHdown))error stop "LCM_SpinChern_numbers: missing spin CSR matrix"
      !Up
      call occupied_basis_scalapack(grid,spHup,uocc,nocc)
      chern(1)=single_point_chern_scalapack(grid,uocc,nocc,2)
      if(want_map)call single_point_marker_map_scalapack(grid,uocc,nocc,2,marker_up)
      deallocate(uocc)
      !Dw
      call occupied_basis_scalapack(grid,spHdown,uocc,nocc)
      chern(2)=single_point_chern_scalapack(grid,uocc,nocc,2)
      if(want_map)call single_point_marker_map_scalapack(grid,uocc,nocc,2,marker_down)
      !
      !
     case(0)
      if(.not.present(spHfull))error stop "LCM_SpinChern_numbers: missing SPHFULL"
      !
      call occupied_basis_scalapack(grid,spHfull,uocc,nocc)
      chern=single_point_spin_chern_scalapack(grid,uocc,nocc,marker_up,marker_down)
      !
    end select
  end function LCM_SpinChern_numbers_scalapack












  !==================================================================
  ! SINGLE-POINT CHERN FORMULAS
  !==================================================================
  !+------------------------------------------------------------------+
  !Evaluate CHERN NUMBER using single point approximation
  !Ref. Ceresoli-Resta (2007)
  !<https://journals.aps.org/prb/abstract/10.1103/PhysRevB.76.012405>
  !+------------------------------------------------------------------+
  function single_point_chern_lapack(method) result(sp_chern)
    character(len=*),optional                 :: method
    real(8)                                   :: sp_chern
    !
    character(len=1)                          :: method_
    real(8),dimension(2)                      :: b1,b2
    complex(8),dimension(:,:),allocatable     :: Ub1,Ub2,Umb1,Umb2
    complex(8),dimension(:,:),allocatable     :: Vb1,Vb2,Vmb1,Vmb2
    complex(8)                                :: sum_chern
    integer                                   :: i,j
    !
    method_='s' ;if(present(method))method_=method
    !
    call check_dimension("single_point_chern_lapack")
    call assert_shape(U,[size(U,1),Nlso],"single_point_chern_lapack","U")
    !
    call TB_get_bk(b1,b2)
    !
    call start_timer("single_point_chern_lapack")
    !
    Ub1 = periodic_gauge_lapack(U,b1)
    Ub2 = periodic_gauge_lapack(U,b2)
    !
    Vb1 = dual_state_lapack(U,Ub1)
    Vb2 = dual_state_lapack(U,Ub2)
    !
    sum_chern = zero
    if(to_lower(method_)=='s')then
      Umb1 = periodic_gauge_lapack(U,-b1)
      Umb2 = periodic_gauge_lapack(U,-b2)
      Vmb1 = dual_state_lapack(U,Umb1)
      Vmb2 = dual_state_lapack(U,Umb2)
      do i=1,Nocc
        sum_chern = sum_chern + dot_product((Vmb1(:,i)-Vb1(:,i)),(Vmb2(:,i)-Vb2(:,i)))/4d0
      enddo
    else
      do i=1,Nocc
        sum_chern = sum_chern + dot_product(Vb1(:,i),Vb2(:,i))
      enddo
    end if
    !
    call stop_timer()
    !
    sp_chern = dimag(sum_chern)/pi
    !
  end function single_point_chern_lapack


  !+------------------------------------------------------------------+
  ! Evaluate the Chern number of an explicitly supplied occupied
  ! basis using the single-point approximation. UOCC has shape
  ! [Nlat*Ninternal,Noccupied] and may represent either one conserved
  ! spin sector or the complete occupied space.
  !+------------------------------------------------------------------+
  function single_point_chern_basis_lapack(Uocc,method) result(chern)
    complex(8),dimension(:,:),intent(in)     :: Uocc
    character(len=*),optional,intent(in)     :: method
    real(8)                                  :: chern
    !
    character(len=1)                         :: method_
    real(8),dimension(2)                     :: b1,b2
    complex(8),dimension(:,:),allocatable    :: Ub1,Ub2,Umb1,Umb2
    complex(8),dimension(:,:),allocatable    :: Vb1,Vb2,Vmb1,Vmb2
    complex(8)                               :: sum_chern
    integer                                  :: i,nrow,nocc
    !
    method_='s'
    if(present(method))method_=method
    nrow = size(Uocc,1)
    nocc = size(Uocc,2)
    if(Nlat<1)error stop "single_point_chern_basis_lapack: invalid NLAT"
    if(modulo(nrow,Nlat)/=0.or.nocc<1.or.nocc>nrow) &
      error stop "single_point_chern_basis_lapack: invalid UOCC shape"
    !
    call TB_get_bk(b1,b2)
    call start_timer("single_point_chern_basis_lapack")
    Ub1 = periodic_gauge_lapack(Uocc,b1)
    Ub2 = periodic_gauge_lapack(Uocc,b2)
    Vb1 = dual_state_basis_lapack(Uocc,Ub1)
    Vb2 = dual_state_basis_lapack(Uocc,Ub2)
    !
    sum_chern = zero
    if(to_lower(method_)=='s')then
      Umb1  = periodic_gauge_lapack(Uocc,-b1)
      Umb2  = periodic_gauge_lapack(Uocc,-b2)
      Vmb1  = dual_state_basis_lapack(Uocc,Umb1)
      Vmb2  = dual_state_basis_lapack(Uocc,Umb2)
      do i=1,nocc
        sum_chern = sum_chern + &
          dot_product(Vmb1(:,i)-Vb1(:,i), &
          Vmb2(:,i)-Vb2(:,i))/4d0
      enddo
    else
      do i=1,nocc
        sum_chern = sum_chern + dot_product(Vb1(:,i),Vb2(:,i))
      enddo
    endif
    call stop_timer()
    chern = dimag(sum_chern)/pi
  end function single_point_chern_basis_lapack


  ! Evaluate the symmetric single-point LCM from two distributed
  ! occupied bases. Delta_j=(V_-j-V_+j)/2 and
  ! C=Im Tr(Delta_1^H Delta_2)/pi.
  function single_point_chern_scalapack(grid,uocc,nocc,ninternal) result(chern)
    type(scalapack_grid),intent(in)       :: grid
    complex(8),intent(in)                 :: uocc(:,:)
    integer,intent(in)                    :: nocc,ninternal
    real(8)                               :: chern
    complex(8),allocatable                :: delta1(:,:),delta2(:,:)
    complex(8)                            :: local_sum,global_sum
    real(8),allocatable                   :: rcoord(:,:)
    real(8)                               :: b(2,2),angle
    complex(8),allocatable                :: phase(:,:)
    integer                               :: n,i,ilat,ix,iy,ierr,local_occ
    integer                               :: local_rows
    integer(8)                            :: tick_start,tick_stop,tick_rate
    integer,external                      :: numroc
    !
    n=Nlat*ninternal
    local_rows=max(1,numroc(n,grid%block,grid%myrow,0,grid%nprow))
    local_occ=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    if(nocc<1.or.size(uocc,1)/=local_rows.or. &
      size(uocc,2)/=local_occ) &
      error stop "single_point_chern_scalapack: invalid occupied basis"
    if(n/=Nlat*ninternal) &
      error stop "single_point_chern_scalapack: invalid internal dimension"
    call system_clock(tick_start,tick_rate)
    call TB_get_bk(b(:,1),b(:,2))
    rcoord = TB_build_Rcoord([Nx,Ny],ninternal=ninternal)
    allocate(phase(n,2))
    do i=1,n
      angle=dot_product(rcoord(i,:),b(:,1))
      phase(i,1)=cmplx(cos(angle),sin(angle),8)
      angle=dot_product(rcoord(i,:),b(:,2))
      phase(i,2)=cmplx(cos(angle),sin(angle),8)
    enddo
    call twist_difference_scalapack(grid,uocc,nocc,phase(:,1),delta1)
    call twist_difference_scalapack(grid,uocc,nocc,phase(:,2),delta2)
    local_sum=sum(conjg(delta1)*delta2)
    call MPI_Allreduce(local_sum,global_sum,1,MPI_DOUBLE_COMPLEX, &
      MPI_SUM,grid%comm,ierr)
    if(ierr/=MPI_SUCCESS) &
      error stop "single_point_chern_scalapack: MPI reduction failed"
    chern=aimag(global_sum)/pi
    call system_clock(tick_stop)
    if(grid%rank==0)write(*,'(a,es18.8,a,f12.3)') &
      "ScaLAPACK single-point Chern:",chern," wall s=", &
      dble(tick_stop-tick_start)/dble(tick_rate)
  end function single_point_chern_scalapack







  !+------------------------------------------------------------------+
  !Evaluate SPIN CHERN NUMBER using single point approximation
  ! Ref. Favata-Marrazzo (2023)
  !<https://iopscience.iop.org/article/10.1088/2516-1075/acba6f/meta>
  !+------------------------------------------------------------------+
  function single_point_spin_chern_lapack(spin,method) result(sp_chern)
    integer                                    :: spin
    character(len=*),optional                  :: method
    real(8)                                    :: sp_chern
    !
    character(len=1)                           :: method_
    real(8),dimension(2)                       :: b1,b2
    complex(8),dimension(:,:),allocatable      :: Q
    complex(8),dimension(:,:),allocatable      :: Qb1,Qb2,Qmb1,Qmb2
    complex(8),dimension(:,:),allocatable      :: Vb1,Vb2,Vmb1,Vmb2
    complex(8)                                 :: sum_chern
    integer                                    :: i,m,N,a
    !
    method_='s' ;if(present(method))method_=method
    !
    if(spin<1.OR.spin>2)stop "single_point_spin_chern_lapack error: spin < 1 OR spin > 2"
    call check_dimension("single_point_chern_lapack")
    call assert_shape(U,[size(U,1),Nlso],"single_point_chern_lapack","U")
    !
    call TB_get_bk(b1,b2)
    !
    if(.not.allocated(PSzP))call eigh_PSzP_lapack()
    call projected_spin_sector_lapack(spin,a,N)
    !
    call start_timer("single_point_spin_chern_lapack_s"//str(spin))
    !
    !|q_i0> = sum_m=1,Nocc q_i(m)|u_m0>
    ! q     = U x P_{a'b'} [Nlso,Nocc]
    allocate(Q(Nlso,Nocc))
    Q = (U(:,1:Nocc).mx.PSzP)
    !
    Qb1 = periodic_gauge_lapack(Q,b1)
    Qb2 = periodic_gauge_lapack(Q,b2)
    !
    Vb1 = dual_state_lapack(Q,Qb1,spin)
    Vb2 = dual_state_lapack(Q,Qb2,spin)
    !
    sum_chern = zero
    if(to_lower(method_)=='s')then
      Qmb1 = periodic_gauge_lapack(Q,-b1)
      Qmb2 = periodic_gauge_lapack(Q,-b2)
      Vmb1 = dual_state_lapack(Q,Qmb1,spin)
      Vmb2 = dual_state_lapack(Q,Qmb2,spin)
      do i=1,N
        sum_chern = sum_chern + &
          dot_product(Vmb1(:,i)-Vb1(:,i), &
          Vmb2(:,i)-Vb2(:,i))/4d0
      enddo
    else
      do i=1,N
        sum_chern = sum_chern + dot_product(Vb1(:,i),Vb2(:,i))
      enddo
    end if
    !
    call stop_timer()
    !
    sp_chern = dimag(sum_chern)/pi
    !
  end function single_point_spin_chern_lapack


  ! Split the distributed occupied space with P Sz P and evaluate both
  ! spin-resolved single-point Chern numbers. Optional marker maps use
  ! the same projected bases and are replicated on every MPI rank.
  function single_point_spin_chern_scalapack(grid,uocc,nocc,marker_up,marker_down) result(chern)
    type(scalapack_grid),intent(in)              :: grid
    complex(8),intent(in)                        :: uocc(:,:)
    integer,intent(in)                           :: nocc
    real(8),allocatable,optional,intent(out)     :: marker_up(:,:)
    real(8),allocatable,optional,intent(out)     :: marker_down(:,:)
    real(8)                                      :: chern(2)
    complex(8),allocatable                       :: uminus(:,:),uplus(:,:)
    integer                                      :: nminus,nplus
    real(8),allocatable                          :: eval(:)
    logical                                      :: want_map
    !
    want_map=present(marker_up).or.present(marker_down)
    if(want_map.and.(.not.present(marker_up).or..not.present(marker_down))) &
      error stop "single_point_spin_chern_scalapack: both maps are required"
    !
    call projected_spin_basis_scalapack(grid,uocc,nocc,uminus,nminus,uplus,nplus,eval)
    chern(1)=single_point_chern_scalapack(grid,uplus,nplus,4)
    chern(2)=single_point_chern_scalapack(grid,uminus,nminus,4)
    if(want_map)then
      call single_point_marker_map_scalapack(grid,uplus,nplus,4,marker_up)
      call single_point_marker_map_scalapack(grid,uminus,nminus,4,marker_down)
    endif
    !
  end function single_point_spin_chern_scalapack








  !==================================================================
  ! LOCAL CHERN MARKER INTERFACES
  !==================================================================
  ! Return the serial LAPACK local Chern-marker maps with shape [Nx,Ny].
  ! Implement the dense branch of LCM_SpinChern_marker. It dispatches
  ! to OBC position commutators or PBC dual states and handles the three
  ! SPIN_BLOCKS representations internally.
  subroutine LCM_SpinChern_marker_lapack(marker_up,marker_down)
    real(8),allocatable,intent(out) :: marker_up(:,:),marker_down(:,:)
    !
    if(method/="lapack")error stop "LCM_SpinChern_marker: serial LCM requires LAPACK"
    select case(spin_blocks)
     case(1)
      call setup_occupied_bases_lapack()
      if(tb_pbc)then
        call pbc_local_chern_marker_basis_lapack(Uocc_up,2,marker_up)
      else
        call obc_local_chern_marker_basis_lapack(Uocc_up,2,marker_up)
      endif
      allocate(marker_down,source=-marker_up)
     case(2)
      call setup_occupied_bases_lapack()
      if(tb_pbc)then
        call pbc_local_chern_marker_basis_lapack(Uocc_up,2,marker_up)
        call pbc_local_chern_marker_basis_lapack(Uocc_down,2,marker_down)
      else
        call obc_local_chern_marker_basis_lapack(Uocc_up,2,marker_up)
        call obc_local_chern_marker_basis_lapack(Uocc_down,2,marker_down)
      endif
     case(0)
      if(tb_pbc)then
        call pbc_local_spin_chern_marker_lapack(spin=2,lcm=marker_up)
        call pbc_local_spin_chern_marker_lapack(spin=1,lcm=marker_down)
      else
        call obc_local_spin_chern_marker_lapack(spin=2,lcm=marker_up)
        call obc_local_spin_chern_marker_lapack(spin=1,lcm=marker_down)
      endif
     case default
      error stop "LCM_SpinChern_marker: invalid SPIN_BLOCKS"
    end select
  end subroutine LCM_SpinChern_marker_lapack



  ! Build only the distributed marker maps through the common generic.
  subroutine LCM_SpinChern_marker_scalapack(grid,spHup,spHdown,spHfull,marker_up,marker_down)
    type(scalapack_grid),intent(in)              :: grid
    type(sparse_zmatrix_csr),optional,intent(in) :: spHup,spHdown,spHfull
    real(8),allocatable,intent(out)              :: marker_up(:,:),marker_down(:,:)
    real(8)                                      :: chern(2)
    !
    !Call ScaLapack version:
    chern=LCM_SpinChern_numbers(grid,spHup,spHdown,spHfull,marker_up,marker_down)
  end subroutine LCM_SpinChern_marker_scalapack


  ! Build a site-resolved marker from a distributed occupied basis.
  ! PBC uses the row-resolved single-point trace decomposition; OBC
  ! evaluates the Bianco-Resta projector expression with distributed
  ! dense products. Only the small site map is reduced across ranks.
  subroutine single_point_marker_map_scalapack(grid,uocc,nocc,ninternal,marker)
    type(scalapack_grid),intent(in)          :: grid
    complex(8),intent(in)                    :: uocc(:,:)
    integer,intent(in)                       :: nocc,ninternal
    real(8),allocatable,intent(out)          :: marker(:,:)
    integer                                  :: n,mrow,local_occ
    integer,external                         :: numroc
    !
    n         = Nlat*ninternal
    mrow      = max(1,numroc(n,grid%block,grid%myrow,0,grid%nprow))
    local_occ = max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    !
    if(nocc<1.or.size(uocc,1)/=mrow.or.size(uocc,2)/=local_occ) &
      error stop "single_point_marker_map_scalapack: invalid occupied basis"
    if(tb_pbc)then
      call pbc_local_marker_map_scalapack(grid,uocc,nocc,ninternal,marker)
    else
      call obc_local_marker_map_scalapack(grid,uocc,nocc,ninternal,marker)
    endif
  end subroutine single_point_marker_map_scalapack






  !==================================================================
  ! OBC LOCAL CHERN MARKERS
  !==================================================================


  !+------------------------------------------------------------------+
  !Evaluate the local Chern marker
  !Ref. Bianco-Resta (2011)
  !<https://doi.org/10.1103/PhysRevB.84.241106>
  !+------------------------------------------------------------------+
  subroutine obc_local_chern_marker_lapack(lcm)
    real(8),dimension(:,:),allocatable     :: lcm
    !
    complex(8),dimension(:,:),allocatable  :: P,Xcomm_P,Ycomm_P
    real(8),dimension(:,:),allocatable     :: R
    real(8),dimension(:,:,:,:),allocatable :: Q4
    integer                                :: ix,iy,i,j,ilat,jlat,io,jo
    !
    call check_dimension("obc_local_chern_marker_lapack")
    call assert_shape(U,[size(U,1),Nlso],"obc_local_chern_marker_lapack","H")
    !
    allocate(P(Nlso,Nlso))
    allocate(Xcomm_P(Nlso,Nlso))
    allocate(Ycomm_P(Nlso,Nlso))
    !
    call start_timer("obc_local_chern_marker_lapack")
    !
    P = ( U(:,1:Nocc).mx.transpose(conjg(U(:,1:Nocc))) )
    !
    allocate(R(Nlso,2))
    R       = TB_build_Rcoord([Nx,Ny],to_home=.false.)
    Xcomm_P = (diag(one*R(:,1)).mx.P) - (P.mx.diag(one*R(:,1)))
    Ycomm_P = (diag(one*R(:,2)).mx.P) - (P.mx.diag(one*R(:,2)))
    P       = -4*pi*dimag(((P.mx.Xcomm_P).mx.Ycomm_P))
    !
    allocate(Q4(Nso,Nso,Nlat,Nlat))
    Q4 = reshape_rank2_to_rank4(P,Nso,Nlat)
    !
    if(allocated(lcm))deallocate(lcm)
    allocate(lcm(Nx,Ny))
    lcm = 0d0
    do ix = 1,Nx
      do iy = 1,Ny
        ilat = ix + (iy-1)*Nx
        lcm(ix,iy) = trace(Q4(:,:,ilat,ilat))
      enddo
    enddo
    call stop_timer()
    !
  end subroutine obc_local_chern_marker_lapack


  !+------------------------------------------------------------------+
  !Evaluate the local spin Chern marker
  !Ref. Bau'-Marrazzo (2024b)
  ! <https://arxiv.org/abs/2404.04598>`
  ! as used also in
  !Ref. Amaricci et al (2017)
  !<https://journals.aps.org/prb/abstract/10.1103/PhysRevB.95.205120>
  !+------------------------------------------------------------------+
  subroutine obc_local_spin_chern_marker_lapack(spin,lcm)
    integer                                    :: spin
    real(8),dimension(:,:),allocatable         :: lcm
    !
    complex(8),dimension(:,:),allocatable      :: Q
    complex(8),dimension(Nlso,Nlso)            :: P,Xcomm_P,Ycomm_P
    real(8),dimension(Nlso,2)                  :: R
    complex(8),dimension(Nlso,Nlso)            :: Q2
    real(8),dimension(Nso,Nso,Nlat,Nlat)       :: Q4
    integer                                    :: i,ix,iy,ilat,m,N,a
    if(spin<1.OR.spin>2)stop "OBC_local_spin_chern_marker error: spin < 1 OR spin > 2"
    !
    call check_dimension("obc_local_spin_chern_marker_lapack")
    call assert_shape(U,[size(U,1),Nlso],"obc_local_spin_chern_marker_lapack","U")
    !
    if(.not.allocated(PSzP))call eigh_PSzP_lapack()
    call projected_spin_sector_lapack(spin,a,N)
    !
    call start_timer("obc_local_spin_chern_marker_lapack_s"//str(spin))
    !
    allocate(Q(Nlso,Nocc))
    Q = ( U(:,1:Nocc).mx. PSzP )
    !
    !GS projectors P_-, P_+
    select case(spin)
     case(1);P = Q(:,1:N).mx.transpose(conjg(Q(:,1:N)))
     case(2);P = Q(:,a+1:a+N).mx.transpose(conjg(Q(:,a+1:a+N)))
    end select
    !
    R       = TB_build_Rcoord([Nx,Ny],to_home=.false.)
    Xcomm_P = (diag(one*R(:,1)).mx.P) - (P.mx.diag(one*R(:,1)))
    Ycomm_P = (diag(one*R(:,2)).mx.P) - (P.mx.diag(one*R(:,2)))
    Q2      = -4*pi*dimag(((P.mx.Xcomm_P).mx.Ycomm_P))
    Q4      = reshape_rank2_to_rank4(Q2,Nso,Nlat)
    !
    if(allocated(lcm))deallocate(lcm)
    allocate(lcm(Nx,Ny))
    lcm = 0d0
    do ix = 1,Nx
      do iy = 1,Ny
        ilat = ix + (iy-1)*Nx
        lcm(ix,iy) = trace(Q4(:,:,ilat,ilat))
      enddo
    enddo
    !
    call stop_timer()
    !
  end subroutine obc_local_spin_chern_marker_lapack


  !+------------------------------------------------------------------+
  ! Evaluate the OBC local Chern marker from an explicitly supplied
  ! occupied basis. NINTERNAL is the number of local components in
  ! UOCC, e.g. two orbitals for one conserved spin sector.
  !+------------------------------------------------------------------+
  subroutine obc_local_chern_marker_basis_lapack(Uocc,ninternal,lcm)
    complex(8),dimension(:,:),intent(in)       :: Uocc
    integer,intent(in)                         :: ninternal
    real(8),dimension(:,:),allocatable, &
      intent(out)                              :: lcm
    !
    complex(8),dimension(:,:),allocatable      :: P,Xcomm_P,Ycomm_P
    real(8),dimension(:,:),allocatable         :: R
    complex(8),dimension(:,:),allocatable      :: Q2
    real(8),dimension(:,:,:,:),allocatable     :: Q4
    integer                                    :: nrow,ix,iy,ilat
    !
    nrow = size(Uocc,1)
    if(ninternal<1.or.nrow/=Nlat*ninternal) &
      error stop "obc_local_chern_marker_basis_lapack: invalid NINTERNAL"
    if(size(Uocc,2)<1.or.size(Uocc,2)>nrow) &
      error stop "obc_local_chern_marker_basis_lapack: invalid UOCC shape"
    !
    call start_timer("obc_local_chern_marker_basis_lapack")
    allocate(P(nrow,nrow),Xcomm_P(nrow,nrow),Ycomm_P(nrow,nrow))
    P = Uocc.mx.transpose(conjg(Uocc))
    R = TB_build_Rcoord([Nx,Ny],to_home=.false., &
      ninternal=ninternal)
    Xcomm_P = (diag(one*R(:,1)).mx.P) - &
      (P.mx.diag(one*R(:,1)))
    Ycomm_P = (diag(one*R(:,2)).mx.P) - &
      (P.mx.diag(one*R(:,2)))
    Q2 = -4d0*pi*dimag((P.mx.Xcomm_P).mx.Ycomm_P)
    Q4 = reshape_rank2_to_rank4(Q2,ninternal,Nlat)
    !
    allocate(lcm(Nx,Ny),source=0d0)
    do ix=1,Nx
      do iy=1,Ny
        ilat = ix+(iy-1)*Nx
        lcm(ix,iy) = trace(Q4(:,:,ilat,ilat))
      enddo
    enddo
    call stop_timer()
  end subroutine obc_local_chern_marker_basis_lapack


  ! Evaluate the OBC Bianco-Resta marker with distributed dense products.
  subroutine obc_local_marker_map_scalapack(grid,uocc,nocc,ninternal,marker)
    type(scalapack_grid),intent(in)          :: grid
    complex(8),intent(in)                    :: uocc(:,:)
    integer,intent(in)                       :: nocc,ninternal
    real(8),allocatable,intent(out)          :: marker(:,:)
    complex(8),allocatable                   :: p(:,:),tmp(:,:),result(:,:)
    real(8),allocatable                      :: local_map(:),global_map(:)
    integer                                  :: n,mrow,mcol,i,j,gi,gj,ilat
    integer                                  :: owner,jlocal
    integer                                  :: ierr,info
    integer                                  :: descu(9),descp(9)
    integer,external                         :: numroc,indxl2g
    external                                 :: descinit,pzgemm
    !
    n=Nlat*ninternal
    mrow=max(1,numroc(n,grid%block,grid%myrow,0,grid%nprow))
    mcol=max(1,numroc(n,grid%block,grid%mycol,0,grid%npcol))
    !
    allocate(p(mrow,mcol),tmp(mrow,mcol),result(mrow,mcol))
    allocate(local_map(Nlat),global_map(Nlat),source=0d0)
    call descinit(descu,n,nocc,grid%block,grid%block,0,0,grid%context,mrow,info)
    if(info/=0)error stop "obc_local_marker_map_scalapack: DESCINIT failed for U"
    !
    call descinit(descp,n,n,grid%block,grid%block,0,0,grid%context,mrow,info)
    if(info/=0)error stop "obc_local_marker_map_scalapack: DESCINIT failed for P"
    !
    call pzgemm('N','C',n,n,nocc,one,uocc,1,1,descu,uocc,1,1,descu,zero,p,1,1,descp)
    !
    ! Form P[X,P], then reuse TMP for [Y,P] and P for the result.
    do j=1,mcol
      gj=indxl2g(j,grid%block,grid%mycol,0,grid%npcol)
      if(gj>n)cycle
      do i=1,mrow
        gi=indxl2g(i,grid%block,grid%myrow,0,grid%nprow)
        if(gi>n)cycle
        tmp(i,j)=p(i,j)*(coordinate_scalapack(gi,ninternal,1)- &
          coordinate_scalapack(gj,ninternal,1))
      enddo
    enddo
    !
    call pzgemm('N','N',n,n,n,one,p,1,1,descp,tmp,1,1,descp,zero,result,1,1,descp)
    !
    do j=1,mcol
      gj=indxl2g(j,grid%block,grid%mycol,0,grid%npcol)
      if(gj>n)cycle
      do i=1,mrow
        gi=indxl2g(i,grid%block,grid%myrow,0,grid%nprow)
        if(gi>n)cycle
        tmp(i,j)=p(i,j)*(coordinate_scalapack(gi,ninternal,2)- &
          coordinate_scalapack(gj,ninternal,2))
      enddo
    enddo
    !
    call pzgemm('N','N',n,n,n,one,result,1,1,descp,tmp,1,1,descp,zero,p,1,1,descp)
    !
    do i=1,mrow
      gi=indxl2g(i,grid%block,grid%myrow,0,grid%nprow)
      if(gi>n)cycle
      owner=global_to_process_scalapack(gi,grid%block,grid%npcol)
      if(owner/=grid%mycol)cycle
      jlocal=global_to_local_scalapack(gi,grid%block,grid%mycol,grid%npcol)
      ilat=(gi-1)/ninternal+1
      local_map(ilat)=local_map(ilat)-4d0*pi*aimag(p(i,jlocal))
    enddo
    !
    call MPI_Allreduce(local_map,global_map,Nlat,MPI_DOUBLE_PRECISION,MPI_SUM,grid%comm,ierr)
    if(ierr/=MPI_SUCCESS)error stop "obc_local_marker_map_scalapack: MPI reduction failed"
    !
    allocate(marker(Nx,Ny))
    marker=reshape(global_map,[Nx,Ny])
    deallocate(local_map,global_map,p,tmp,result)
    !
  end subroutine obc_local_marker_map_scalapack




  !==================================================================
  ! PBC LOCAL CHERN MARKERS
  !==================================================================
  !+------------------------------------------------------------------+
  !Evaluate the local spin Chern marker
  !Ref. Bau'-Marrazzo (2024b)
  ! <https://arxiv.org/abs/2404.04598>`
  !+------------------------------------------------------------------+
  subroutine pbc_local_chern_marker_lapack(lcm,method)
    real(8),dimension(:,:),allocatable         :: lcm
    character(len=*),optional                  :: method
    !
    character(len=1)                           :: method_
    real(8),dimension(2)                       :: b1,b2
    complex(8),dimension(Nlso,Nlso)            :: Ub1,Ub2,Umb1,Umb2
    complex(8),dimension(Nlso,Nlso)            :: Vb1,Vb2,Vmb1,Vmb2
    complex(8),dimension(Nlso,Nlso)            :: P,Pgs,Pb1,Pb2,Pmb1,Pmb2
    complex(8),dimension(Nlso,Nlso)            :: Chern_Q2
    real(8),dimension(Nso,Nso,Nlat,Nlat)       :: Chern_Q4
    integer                                    :: i,ix,iy,ilat
    !
    method_='s' ;if(present(method))method_=method
    !
    call check_dimension("pbc_local_chern_marker_lapack")
    call assert_shape(U,[size(U,1),Nlso],"pbc_local_chern_marker_lapack","H")
    !
    call TB_get_bk(b1,b2)
    !
    call start_timer("pbc_local_chern_marker_lapack")
    !
    Ub1 = periodic_gauge_lapack(U,b1)
    Ub2 = periodic_gauge_lapack(U,b2)
    Vb1 = dual_state_lapack(U,Ub1)
    Vb2 = dual_state_lapack(U,Ub2)
    !
    Pgs = ( U(:,1:Nocc).mx.transpose(conjg(U(:,1:Nocc))) )
    Pb1 = ( Vb1(:,1:Nocc).mx.transpose(conjg(Vb1(:,1:Nocc))) )
    Pb2 = ( Vb2(:,1:Nocc).mx.transpose(conjg(Vb2(:,1:Nocc))) )
    P   = (Pb1.mx.Pb2) - (Pb2.mx.Pb1)
    !
    if(to_lower(method_)=='s')then
      Umb1 = periodic_gauge_lapack(U,-b1)
      Umb2 = periodic_gauge_lapack(U,-b2)
      Vmb1 = dual_state_lapack(U,Umb1)
      Vmb2 = dual_state_lapack(U,Umb2)
      Pmb1 = ( Vmb1(:,1:Nocc).mx.transpose(conjg(Vmb1(:,1:Nocc))) )
      Pmb2 = ( Vmb2(:,1:Nocc).mx.transpose(conjg(Vmb2(:,1:Nocc))) )
      ! Symmetric differences require all four commutators.
      P    =  ((Pb1.mx.Pb2) - (Pb2.mx.Pb1)) + &
        ((Pmb1.mx.Pmb2) - (Pmb2.mx.Pmb1)) - &
        ((Pb1 .mx.Pmb2) - (Pmb2.mx.Pb1) ) - &
        ((Pmb1.mx.Pb2)  - (Pb2 .mx.Pmb1))
      P    = P/4d0
    endif
    !
    Chern_Q2 = dimag((P.mx.Pgs))/pi2*Nlat
    !
    Chern_Q4 = reshape_rank2_to_rank4(Chern_Q2,Nso,Nlat)
    !
    if(allocated(lcm))deallocate(lcm)
    allocate(lcm(Nx,Ny))
    lcm = 0d0
    do ix = 1,Nx
      do iy = 1,Ny
        ilat = ix + (iy-1)*Nx
        lcm(ix,iy) = trace(Chern_Q4(:,:,ilat,ilat))
      enddo
    enddo
    !
    call stop_timer()
    !
  end subroutine pbc_local_chern_marker_lapack


  !+------------------------------------------------------------------+
  !Evaluate the local spin Chern marker
  !Ref. Bau'-Marrazzo (2024b)
  ! <https://arxiv.org/abs/2404.04598>`
  !+------------------------------------------------------------------+
  subroutine pbc_local_spin_chern_marker_lapack(spin,lcm,method)
    integer                                    :: spin
    real(8),dimension(:,:),allocatable         :: lcm
    character(len=*),optional                  :: method
    !
    character(len=1)                           :: method_
    real(8),dimension(2)                       :: b1,b2
    complex(8),dimension(:,:),allocatable      :: Q
    complex(8),dimension(:,:),allocatable      :: Ub1,Ub2,Umb1,Umb2
    complex(8),dimension(:,:),allocatable      :: Vb1,Vb2,Vmb1,Vmb2
    complex(8),dimension(Nlso,Nlso)            :: Pb1,Pb2,Pmb1,Pmb2
    complex(8),dimension(Nlso,Nlso)            :: P,Pgs
    complex(8),dimension(Nlso,Nlso)            :: Chern_Q2
    real(8),dimension(Nso,Nso,Nlat,Nlat)       :: Chern_Q4
    integer                                    :: i,ix,iy,ilat,m,N,a
    !
    method_='s' ;if(present(method))method_=method
    !
    if(spin<1.OR.spin>2)stop "PBC_local_spin_chern_marker error: spin < 1 OR spin > 2"
    !
    call check_dimension("pbc_local_spin_chern_marker_lapack")
    call assert_shape(U,[size(U,1),Nlso],"pbc_local_spin_chern_marker_lapack","U")
    !
    !Start Building LCM_+,-
    call TB_get_bk(b1,b2)
    !
    if(.not.allocated(PSzP))call eigh_PSzP_lapack()
    call projected_spin_sector_lapack(spin,a,N)
    !
    !
    call start_timer("pbc_local_spin_chern_marker_lapack_s"//str(spin))
    !
    allocate(Q(Nlso,Nocc))!;Q=zero
    Q = ( U(:,1:Nocc).mx. PSzP )
    !
    !GS projectors Pgs_-, Pgs_+
    select case(spin)
     case(1);Pgs = Q(:,1:N) .mx. transpose(conjg(Q(:,1:N)))
     case(2);Pgs = Q(:,a+1:a+N).mx. &
       transpose(conjg(Q(:,a+1:a+N)))
    end select
    !
    Ub1 = periodic_gauge_lapack(Q,b1)
    Ub2 = periodic_gauge_lapack(Q,b2)
    Vb1 = dual_state_lapack(Q,Ub1,spin)
    Vb2 = dual_state_lapack(Q,Ub2,spin)
    Pb1 = Vb1(:,1:N).mx.transpose(conjg(Vb1(:,1:N)))
    Pb2 = Vb2(:,1:N).mx.transpose(conjg(Vb2(:,1:N)))
    P   = (Pb1.mx.Pb2) - (Pb2.mx.Pb1)
    !
    if(to_lower(method_)=='s')then
      Umb1 = periodic_gauge_lapack(Q,-b1)
      Umb2 = periodic_gauge_lapack(Q,-b2)
      Vmb1 = dual_state_lapack(Q,Umb1,spin)
      Vmb2 = dual_state_lapack(Q,Umb2,spin)
      Pmb1 = (Vmb1(:,1:N).mx.transpose(conjg(Vmb1(:,1:N))) )
      Pmb2 = (Vmb2(:,1:N).mx.transpose(conjg(Vmb2(:,1:N))) )
      ! Symmetric differences require all four commutators.
      P    =  ((Pb1.mx.Pb2) - (Pb2.mx.Pb1)) + &
        ((Pmb1.mx.Pmb2) - (Pmb2.mx.Pmb1)) - &
        ((Pb1.mx.Pmb2) - (Pmb2.mx.Pb1) )    - &
        ((Pmb1.mx.Pb2)  - (Pb2.mx.Pmb1))
      P    = P/4d0
    endif
    !
    !
    Chern_Q2 = dimag((P.mx.Pgs))/pi2*Nlat
    !
    Chern_Q4 = reshape_rank2_to_rank4(Chern_Q2,Nso,Nlat)
    !
    if(allocated(lcm))deallocate(lcm)
    allocate(lcm(Nx,Ny))
    lcm = 0d0
    do ix = 1,Nx
      do iy = 1,Ny
        ilat = ix + (iy-1)*Nx
        lcm(ix,iy) = trace(Chern_Q4(:,:,ilat,ilat))
      enddo
    enddo
    !
    call stop_timer()
    !
  end subroutine pbc_local_spin_chern_marker_lapack





  !+------------------------------------------------------------------+
  ! Evaluate the PBC local Chern marker from an explicitly supplied
  ! occupied basis. The overlap inversion is restricted to the actual
  ! number of occupied states in UOCC.
  !+------------------------------------------------------------------+
  subroutine pbc_local_chern_marker_basis_lapack(Uocc,ninternal,lcm,method)
    complex(8),dimension(:,:),intent(in)       :: Uocc
    integer,intent(in)                         :: ninternal
    real(8),dimension(:,:),allocatable, &
      intent(out)                              :: lcm
    character(len=*),optional,intent(in)       :: method
    !
    character(len=1)                           :: method_
    real(8),dimension(2)                       :: b1,b2
    complex(8),dimension(:,:),allocatable      :: Ub1,Ub2,Umb1,Umb2
    complex(8),dimension(:,:),allocatable      :: Vb1,Vb2,Vmb1,Vmb2
    complex(8),dimension(:,:),allocatable      :: P,Pgs
    complex(8),dimension(:,:),allocatable      :: Pb1,Pb2,Pmb1,Pmb2
    complex(8),dimension(:,:),allocatable      :: Chern_Q2
    real(8),dimension(:,:,:,:),allocatable     :: Chern_Q4
    integer                                    :: nrow,ix,iy,ilat
    !
    method_='s'
    if(present(method))method_=method
    nrow = size(Uocc,1)
    if(ninternal<1.or.nrow/=Nlat*ninternal) &
      error stop "pbc_local_chern_marker_basis_lapack: invalid NINTERNAL"
    if(size(Uocc,2)<1.or.size(Uocc,2)>nrow) &
      error stop "pbc_local_chern_marker_basis_lapack: invalid UOCC shape"
    !
    call TB_get_bk(b1,b2)
    call start_timer("pbc_local_chern_marker_basis_lapack")
    Ub1 = periodic_gauge_lapack(Uocc,b1)
    Ub2 = periodic_gauge_lapack(Uocc,b2)
    Vb1 = dual_state_basis_lapack(Uocc,Ub1)
    Vb2 = dual_state_basis_lapack(Uocc,Ub2)
    Pgs = Uocc.mx.transpose(conjg(Uocc))
    Pb1 = Vb1.mx.transpose(conjg(Vb1))
    Pb2 = Vb2.mx.transpose(conjg(Vb2))
    P   = (Pb1.mx.Pb2) - (Pb2.mx.Pb1)
    !
    if(to_lower(method_)=='s')then
      Umb1  = periodic_gauge_lapack(Uocc,-b1)
      Umb2  = periodic_gauge_lapack(Uocc,-b2)
      Vmb1  = dual_state_basis_lapack(Uocc,Umb1)
      Vmb2  = dual_state_basis_lapack(Uocc,Umb2)
      Pmb1  = Vmb1.mx.transpose(conjg(Vmb1))
      Pmb2  = Vmb2.mx.transpose(conjg(Vmb2))
      ! Symmetric differences require all four commutators.
      P = ((Pb1.mx.Pb2) - (Pb2.mx.Pb1)) + &
        ((Pmb1.mx.Pmb2) - (Pmb2.mx.Pmb1)) - &
        ((Pb1.mx.Pmb2) - (Pmb2.mx.Pb1)) - &
        ((Pmb1.mx.Pb2) - (Pb2.mx.Pmb1))
      P = P/4d0
    endif
    !
    Chern_Q2 = dimag(P.mx.Pgs)/pi2*Nlat
    Chern_Q4 = reshape_rank2_to_rank4(Chern_Q2,ninternal,Nlat)
    allocate(lcm(Nx,Ny),source=0d0)
    do ix=1,Nx
      do iy=1,Ny
        ilat = ix+(iy-1)*Nx
        lcm(ix,iy) = trace(Chern_Q4(:,:,ilat,ilat))
      enddo
    enddo
    call stop_timer()
  end subroutine pbc_local_chern_marker_basis_lapack


  ! Evaluate the PBC marker using the same symmetrized dual-state
  ! projectors as the serial LAPACK implementation. Dense operands stay
  ! block-cyclic; only the final site map is reduced and replicated.
  subroutine pbc_local_marker_map_scalapack(grid,uocc,nocc,ninternal,marker)
    type(scalapack_grid),intent(in)          :: grid
    complex(8),intent(in)                    :: uocc(:,:)
    integer,intent(in)                       :: nocc,ninternal
    real(8),allocatable,intent(out)          :: marker(:,:)
    complex(8),allocatable                   :: v1(:,:),v2(:,:),vm1(:,:),vm2(:,:)
    complex(8),allocatable                   :: p(:,:),work(:,:),phase(:,:)
    real(8),allocatable                      :: local_map(:),global_map(:),rcoord(:,:)
    real(8)                                  :: b(2,2),angle
    integer                                  :: n,mrow,mcol,local_occ,i,gi,ilat
    integer                                  :: jlocal,owner,ierr,info
    integer                                  :: descu(9),descp(9)
    integer,external                         :: numroc,indxl2g
    external                                 :: descinit,pzgemm
    !
    n=Nlat*ninternal
    mrow=max(1,numroc(n,grid%block,grid%myrow,0,grid%nprow))
    mcol=max(1,numroc(n,grid%block,grid%mycol,0,grid%npcol))
    !
    local_occ=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    allocate(p(mrow,mcol),work(mrow,local_occ))
    allocate(local_map(Nlat),global_map(Nlat),source=0d0)
    allocate(phase(n,2),source=zero)
    call descinit(descu,n,nocc,grid%block,grid%block,0,0,grid%context,mrow,info)
    if(info/=0)error stop "pbc_local_marker_map_scalapack: DESCINIT failed for U"
    !
    call descinit(descp,n,n,grid%block,grid%block,0,0,grid%context,mrow,info)
    if(info/=0)error stop "pbc_local_marker_map_scalapack: DESCINIT failed for P"
    !
    call TB_get_bk(b(:,1),b(:,2))
    rcoord = TB_build_Rcoord([Nx,Ny],ninternal=ninternal)
    do i=1,n
      angle=dot_product(rcoord(i,:),b(:,1))
      phase(i,1)=cmplx(cos(angle),sin(angle),8)
      angle=dot_product(rcoord(i,:),b(:,2))
      phase(i,2)=cmplx(cos(angle),sin(angle),8)
    enddo
    call dual_basis_scalapack(grid,uocc,nocc,phase(:,1),v1)
    call dual_basis_scalapack(grid,uocc,nocc,phase(:,2),v2)
    call dual_basis_scalapack(grid,uocc,nocc,conjg(phase(:,1)),vm1)
    call dual_basis_scalapack(grid,uocc,nocc,conjg(phase(:,2)),vm2)
    !
    ! Accumulate the symmetrized projector commutator in one matrix.
    p=zero
    call add_projector_product_scalapack(grid,n,nocc,v1,v2, one,p)
    call add_projector_product_scalapack(grid,n,nocc,v2,v1,-one,p)
    call add_projector_product_scalapack(grid,n,nocc,vm1,vm2, one,p)
    call add_projector_product_scalapack(grid,n,nocc,vm2,vm1,-one,p)
    call add_projector_product_scalapack(grid,n,nocc,v1,vm2,-one,p)
    call add_projector_product_scalapack(grid,n,nocc,vm2,v1, one,p)
    call add_projector_product_scalapack(grid,n,nocc,vm1,v2,-one,p)
    call add_projector_product_scalapack(grid,n,nocc,v2,vm1, one,p)
    p=0.25d0*p
    !
    ! Diag(P U U^H) is evaluated from the smaller distributed P U.
    call pzgemm('N','N',n,nocc,n,one,p,1,1,descp,uocc,1,1,descu,zero,work,1,1,descu)
    do i=1,mrow
      gi=indxl2g(i,grid%block,grid%myrow,0,grid%nprow)
      if(gi>n)cycle
      ilat=(gi-1)/ninternal+1
      local_map(ilat)=local_map(ilat)+ &
        dble(Nlat)/pi2*aimag(sum(work(i,:)*conjg(uocc(i,:))))
    enddo
    call MPI_Allreduce(local_map,global_map,Nlat,MPI_DOUBLE_PRECISION,MPI_SUM,grid%comm,ierr)
    if(ierr/=MPI_SUCCESS)error stop "pbc_local_marker_map_scalapack: MPI reduction failed"
    !
    allocate(marker(Nx,Ny))
    marker=reshape(global_map,[Nx,Ny])
    deallocate(v1,v2,vm1,vm2,p,work,phase,local_map,global_map)
    !
  end subroutine pbc_local_marker_map_scalapack












  !==================================================================
  ! BACKEND AND ALGEBRA AUXILIARIES
  !==================================================================
  ! Initialize a BLACS 2D grid over MPI_COMM_WORLD. One MPI launch
  ! processes one disorder seed; independent seeds are separate jobs.
  subroutine grid_init_scalapack(grid,block)
    type(scalapack_grid),intent(out) :: grid
    integer,optional,intent(in)      :: block
    integer                           :: ierr,p
    external                          :: blacs_get,blacs_gridinit
    external                          :: blacs_gridinfo
    !
    grid%comm = MPI_COMM_WORLD
    call MPI_Comm_rank(grid%comm,grid%rank,ierr)
    call MPI_Comm_size(grid%comm,grid%nproc,ierr)
    grid%block = 64
    if(present(block))grid%block=block
    if(grid%block<1)error stop "grid_init_scalapack: BLOCK must be positive"
    !
    ! Choose a rectangular grid with factors as close as possible.
    p = int(sqrt(dble(grid%nproc)))
    do while(modulo(grid%nproc,p)/=0)
      p = p-1
    enddo
    grid%nprow = p
    grid%npcol = grid%nproc/p
    !
    call blacs_get(-1,0,grid%context)
    call blacs_gridinit(grid%context,'R',grid%nprow,grid%npcol)
    call blacs_gridinfo(grid%context,grid%nprow,grid%npcol, &
      grid%myrow,grid%mycol)
    if(grid%myrow<0.or.grid%mycol<0) &
      error stop "grid_init_scalapack: process is outside BLACS grid"
    grid%active=.true.
    if(grid%rank==0)write(*,'(a,i0,a,i0,a,i0)') &
      "ScaLAPACK process grid: ",grid%nprow," x ",grid%npcol, &
      " block=",grid%block
  end subroutine grid_init_scalapack


  ! Release the BLACS grid. MPI remains owned by the caller.
  subroutine grid_free_scalapack(grid)
    type(scalapack_grid),intent(inout) :: grid
    external                           :: blacs_gridexit
    !
    if(grid%active)call blacs_gridexit(grid%context)
    grid%active=.false.
    grid%context=-1
  end subroutine grid_free_scalapack


  ! Solve for all eigenvectors below MU and retain only their occupied
  ! columns in a compact distributed matrix.
  subroutine occupied_basis_scalapack(grid,spH,uocc,nocc)
    type(scalapack_grid),intent(in)       :: grid
    type(sparse_zmatrix_csr),intent(in)   :: spH
    complex(8),allocatable,intent(out)    :: uocc(:,:)
    integer,intent(out)                   :: nocc
    complex(8),allocatable                :: hloc(:,:),zloc(:,:)
    real(8),allocatable                   :: eval(:)
    integer                               :: n,mrow,mcol,ucol,j,jglobal
    integer                               :: desch(9),descz(9)
    integer                               :: info,nfound
    integer(8)                            :: tick_start,tick_stop,tick_rate
    integer,external                      :: numroc,indxl2g
    external                              :: descinit
    !
    n=spH%Nrow
    if(n<2.or.spH%Ncol/=n.or..not.spH%status) &
      error stop "occupied_basis_scalapack: SPH must be a nonempty square CSR matrix"
    mrow=max(1,numroc(n,grid%block,grid%myrow,0,grid%nprow))
    mcol=max(1,numroc(n,grid%block,grid%mycol,0,grid%npcol))
    allocate(hloc(mrow,mcol),zloc(mrow,mcol),eval(n))
    call descinit(desch,n,n,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "occupied_basis_scalapack: DESCINIT failed for H"
    call descinit(descz,n,n,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "occupied_basis_scalapack: DESCINIT failed for Z"
    call csr_to_local_dense_scalapack(grid,spH,hloc)
    call system_clock(tick_start,tick_rate)
    call hermitian_eigensystem_scalapack(grid,n,hloc,desch,zloc,descz,eval, &
      nfound,occupied_only=.true.)
    call system_clock(tick_stop)
    nocc=nfound
    if(nocc<1.or.nocc>=n) &
      error stop "occupied_basis_scalapack: empty or complete occupied sector"
    !
    ucol=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    allocate(uocc(mrow,ucol),source=zero)
    do j=1,ucol
      jglobal=indxl2g(j,grid%block,grid%mycol,0,grid%npcol)
      if(jglobal>nocc)cycle
      uocc(:,j)=zloc(:,j)
    enddo
    if(grid%rank==0)write(*,'(a,i0,a,i0,a,f12.3)') &
      "ScaLAPACK H solve: N=",n," Nocc=",nocc," wall s=", &
      dble(tick_stop-tick_start)/dble(tick_rate)
    deallocate(hloc,zloc,eval)
  end subroutine occupied_basis_scalapack


  ! Build a dense matrix directly in its local block-cyclic storage.
  subroutine csr_to_local_dense_scalapack(grid,spH,aloc)
    type(scalapack_grid),intent(in)       :: grid
    type(sparse_zmatrix_csr),intent(in)   :: spH
    complex(8),intent(out)                :: aloc(:,:)
    integer                               :: i,j,k,ri,cj,li,lj
    !
    aloc=zero
    do i=1,spH%Nrow
      ri=global_to_process_scalapack(i,grid%block,grid%nprow)
      if(ri/=grid%myrow)cycle
      li=global_to_local_scalapack(i,grid%block,grid%myrow,grid%nprow)
      do k=1,spH%row(i)%Size
        j=spH%row(i)%cols(k)
        cj=global_to_process_scalapack(j,grid%block,grid%npcol)
        if(cj/=grid%mycol)cycle
        lj=global_to_local_scalapack(j,grid%block,grid%mycol,grid%npcol)
        aloc(li,lj)=spH%row(i)%vals(k)
      enddo
    enddo
  end subroutine csr_to_local_dense_scalapack


  ! Hermitian ScaLAPACK eigensolver. The input is destroyed;
  ! eigenvectors remain distributed and eigenvalues are replicated.
  subroutine hermitian_eigensystem_scalapack(grid,n,aloc,desca,zloc,descz, &
    eval,nfound,occupied_only)
    type(scalapack_grid),intent(in)       :: grid
    integer,intent(in)                    :: n,desca(9),descz(9)
    complex(8),intent(inout)               :: aloc(:,:)
    complex(8),intent(out)                 :: zloc(:,:)
    real(8),intent(out)                   :: eval(:)
    integer,intent(out)                   :: nfound
    logical,optional,intent(in)           :: occupied_only
    complex(8),allocatable                :: work(:)
    real(8),allocatable                   :: rwork(:)
    integer,allocatable                   :: iwork(:)
    complex(8)                            :: work_query(1)
    real(8)                               :: rwork_query(1)
    integer                               :: iwork_query(1),lw,lrw,liw
    integer                               :: m,nz,info
    logical                               :: occupied
    character(len=1)                      :: range
    real(8)                               :: vl,vu
    external                              :: pzheevr
    !
    zloc=zero
    occupied=.false.
    if(present(occupied_only))occupied=occupied_only
    range='A'
    vl=0d0
    vu=0d0
    if(occupied)then
      range='V'
      vl=-huge(1d0)
      vu=nearest(mu-scalapack_mu_tol,-1d0)
    endif
    call pzheevr('V',range,'L',n,aloc,1,1,desca, &
      vl,vu,1,n,m,nz,eval,zloc,1,1,descz, &
      work_query,-1,rwork_query,-1,iwork_query,-1,info)
    if(info/=0)error stop "hermitian_eigensystem_scalapack: workspace query failed"
    lw=max(1,int(real(work_query(1),8)))
    lrw=max(1,int(rwork_query(1)))
    liw=max(1,iwork_query(1))
    allocate(work(lw),rwork(lrw),iwork(liw))
    call pzheevr('V',range,'L',n,aloc,1,1,desca, &
      vl,vu,1,n,m,nz,eval,zloc,1,1,descz, &
      work,lw,rwork,lrw,iwork,liw,info)
    nfound=m
    if(info/=0.or.m<0.or.m>n.or.nz<m) &
      error stop "hermitian_eigensystem_scalapack: PZHEEVR failed"
    if(.not.occupied.and.(m/=n.or.nz/=n)) &
      error stop "hermitian_eigensystem_scalapack: incomplete full spectrum"
  end subroutine hermitian_eigensystem_scalapack


  ! Build one distributed dual basis for a gauge phase.
  subroutine dual_basis_scalapack(grid,uocc,nocc,phase,dual)
    type(scalapack_grid),intent(in)          :: grid
    complex(8),intent(in)                    :: uocc(:,:),phase(:)
    integer,intent(in)                       :: nocc
    complex(8),allocatable,intent(out)       :: dual(:,:)
    complex(8),allocatable                   :: rotated(:,:),overlap(:,:)
    complex(8),allocatable                   :: work(:)
    integer,allocatable                      :: ipiv(:),iwork(:)
    complex(8)                               :: work_query(1)
    integer                                  :: n,mrow,mcol,srow,scol,i,gi
    integer                                  :: descu(9),descs(9),info,lw,liw
    integer                                  :: iwork_query(1)
    integer,external                         :: numroc,indxl2g
    external                                 :: descinit,pzgemm,pzgetrf,pzgetri
    !
    n=size(phase)
    mrow=max(1,numroc(n,grid%block,grid%myrow,0,grid%nprow))
    mcol=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    srow=max(1,numroc(nocc,grid%block,grid%myrow,0,grid%nprow))
    scol=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    allocate(rotated(mrow,mcol),source=zero)
    allocate(overlap(srow,scol),ipiv(max(1,srow+grid%block)))
    allocate(dual(mrow,mcol),source=zero)
    call descinit(descu,n,nocc,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "dual_basis_scalapack: DESCINIT failed for U"
    call descinit(descs,nocc,nocc,grid%block,grid%block,0,0, &
      grid%context,srow,info)
    if(info/=0)error stop "dual_basis_scalapack: DESCINIT failed for S"
    do i=1,mrow
      gi=indxl2g(i,grid%block,grid%myrow,0,grid%nprow)
      if(gi<=n)rotated(i,:)=phase(gi)*uocc(i,:)
    enddo
    call pzgemm('C','N',nocc,nocc,n,one,uocc,1,1,descu, &
      rotated,1,1,descu,zero,overlap,1,1,descs)
    call pzgetrf(nocc,nocc,overlap,1,1,descs,ipiv,info)
    if(info/=0)error stop "dual_basis_scalapack: PZGETRF failed"
    call pzgetri(nocc,overlap,1,1,descs,ipiv,work_query,-1, &
      iwork_query,-1,info)
    if(info/=0)error stop "dual_basis_scalapack: PZGETRI workspace query failed"
    lw=max(1,int(real(work_query(1),8)))
    liw=max(1,iwork_query(1))
    allocate(work(lw),iwork(liw))
    call pzgetri(nocc,overlap,1,1,descs,ipiv,work,lw,iwork,liw,info)
    if(info/=0)error stop "dual_basis_scalapack: PZGETRI failed"
    call pzgemm('N','N',n,nocc,nocc,one,rotated,1,1,descu, &
      overlap,1,1,descs,zero,dual,1,1,descu)
    deallocate(rotated,overlap,ipiv,work,iwork)
  end subroutine dual_basis_scalapack


  ! Add ALPHA * (V1 V1^H) (V2 V2^H) to the distributed matrix P.
  subroutine add_projector_product_scalapack(grid,n,nocc,v1,v2,alpha,p)
    type(scalapack_grid),intent(in)          :: grid
    integer,intent(in)                       :: n,nocc
    complex(8),intent(in)                    :: v1(:,:),v2(:,:),alpha
    complex(8),intent(inout)                 :: p(:,:)
    complex(8),allocatable                   :: overlap(:,:),tmp(:,:)
    integer                                  :: mrow,local_occ,srow,scol,info
    integer                                  :: descv(9),descs(9),descp(9)
    integer,external                         :: numroc
    external                                 :: descinit,pzgemm
    !
    mrow=max(1,numroc(n,grid%block,grid%myrow,0,grid%nprow))
    local_occ=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    srow=max(1,numroc(nocc,grid%block,grid%myrow,0,grid%nprow))
    scol=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    allocate(overlap(srow,scol),tmp(mrow,local_occ))
    call descinit(descv,n,nocc,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "add_projector_product_scalapack: DESCINIT failed for V"
    call descinit(descs,nocc,nocc,grid%block,grid%block,0,0, &
      grid%context,srow,info)
    if(info/=0)error stop "add_projector_product_scalapack: DESCINIT failed for overlap"
    call descinit(descp,n,n,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "add_projector_product_scalapack: DESCINIT failed for P"
    call pzgemm('C','N',nocc,nocc,n,one,v1,1,1,descv, &
      v2,1,1,descv,zero,overlap,1,1,descs)
    call pzgemm('N','N',n,nocc,nocc,one,v1,1,1,descv, &
      overlap,1,1,descs,zero,tmp,1,1,descv)
    call pzgemm('N','C',n,n,nocc,alpha,tmp,1,1,descv, &
      v2,1,1,descv,one,p,1,1,descp)
    deallocate(overlap,tmp)
  end subroutine add_projector_product_scalapack


  ! Return one Cartesian coordinate_scalapack for a site-major internal basis.
  function coordinate_scalapack(index,ninternal,axis) result(value)
    integer,intent(in) :: index,ninternal,axis
    real(8)            :: value
    integer            :: site
    !
    site=(index-1)/ninternal
    select case(axis)
     case(1)
      value=dble(modulo(site,Nx))
     case(2)
      value=dble(site/Nx)
     case default
      error stop "coordinate_scalapack: AXIS must be 1 or 2"
    end select
    value = value + orbital_basis(modulo(index-1,ninternal)+1,axis)
  end function coordinate_scalapack


  ! Map a global matrix index to its zero-based process coordinate_scalapack.
  function global_to_process_scalapack(index,block,nproc) result(iproc)
    integer,intent(in) :: index,block,nproc
    integer            :: iproc
    !
    if(index<1.or.block<1.or.nproc<1) &
      error stop "global_to_process_scalapack: invalid mapping argument"
    iproc=modulo((index-1)/block,nproc)
  end function global_to_process_scalapack


  ! Map a global matrix index to its one-based local index on IPROC.
  function global_to_local_scalapack(index,block,iproc,nproc) result(ilocal)
    integer,intent(in) :: index,block,iproc,nproc
    integer            :: ilocal,global_block
    !
    if(index<1.or.block<1.or.nproc<1.or.iproc<0.or.iproc>=nproc) &
      error stop "global_to_local_scalapack: invalid mapping argument"
    global_block=(index-1)/block
    ilocal=(global_block/nproc)*block+modulo(index-1,block)+1
  end function global_to_local_scalapack


  ! Diagonalize the occupied-space spin operator and form the two
  ! projected spin-sector bases in distributed storage.
  subroutine projected_spin_basis_scalapack(grid,uocc,nocc,uminus,nminus, &
    uplus,nplus,eval)
    type(scalapack_grid),intent(in)       :: grid
    complex(8),intent(in)                 :: uocc(:,:)
    integer,intent(in)                    :: nocc
    complex(8),allocatable,intent(out)    :: uminus(:,:),uplus(:,:)
    integer,intent(out)                   :: nminus,nplus
    real(8),allocatable,intent(out)       :: eval(:)
    complex(8),allocatable                :: sz_u(:,:),ps(:,:),q(:,:)
    integer                               :: n,mrow,mcol,qrow,qcol,descu(9)
    integer                               :: descszu(9),descps(9),descq(9)
    integer                               :: info,i,jglobal,minusloc,plusloc
    integer                               :: spin_nfound
    integer(8)                            :: tick_start,tick_stop,tick_rate
    integer,external                      :: numroc,indxl2g
    external                              :: descinit,pzgemm
    !
    n=4*Nlat
    mrow=size(uocc,1)
    mcol=size(uocc,2)
    call descinit(descu,n,nocc,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "projected_spin_basis_scalapack: DESCINIT failed for U"
    allocate(sz_u(mrow,mcol),source=uocc)
    do i=1,mrow
      jglobal=indxl2g(i,grid%block,grid%myrow,0,grid%nprow)
      if(jglobal>n)cycle
      if(modulo(jglobal-1,4)>=2)sz_u(i,:)=-sz_u(i,:)
    enddo
    allocate(ps(max(1,numroc(nocc,grid%block,grid%myrow,0,grid%nprow)), &
      max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))))
    call descinit(descps,nocc,nocc,grid%block,grid%block,0,0, &
      grid%context,size(ps,1),info)
    if(info/=0)error stop "projected_spin_basis_scalapack: DESCINIT failed for PSzP"
    call pzgemm('C','N',nocc,nocc,n,one,uocc,1,1,descu, &
      sz_u,1,1,descu,zero,ps,1,1,descps)
    !
    qrow=max(1,numroc(nocc,grid%block,grid%myrow,0,grid%nprow))
    qcol=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    allocate(q(qrow,qcol),eval(nocc))
    call descinit(descq,nocc,nocc,grid%block,grid%block,0,0, &
      grid%context,qrow,info)
    if(info/=0)error stop "projected_spin_basis_scalapack: DESCINIT failed for Q"
    call system_clock(tick_start,tick_rate)
    call hermitian_eigensystem_scalapack(grid,nocc,ps,descps,q,descq,eval, &
      spin_nfound)
    call system_clock(tick_stop)
    if(spin_nfound/=nocc) &
      error stop "projected_spin_basis_scalapack: incomplete spin spectrum"
    if(grid%rank==0)write(*,'(a,i0,a,f12.3)') &
      "ScaLAPACK PSzP solve: Nocc=",nocc," wall s=", &
      dble(tick_stop-tick_start)/dble(tick_rate)
    nminus=count(eval< -scalapack_spin_tol)
    nplus=count(eval>  scalapack_spin_tol)
    if(nminus+nplus/=nocc) &
      error stop "projected_spin_basis_scalapack: projected spin gap is closed"
    if(nminus<1.or.nplus<1) &
      error stop "projected_spin_basis_scalapack: empty projected spin sector"
    !
    minusloc=max(1,numroc(nminus,grid%block,grid%mycol,0,grid%npcol))
    plusloc=max(1,numroc(nplus,grid%block,grid%mycol,0,grid%npcol))
    allocate(uminus(mrow,minusloc),source=zero)
    allocate(uplus(mrow,plusloc),source=zero)
    call descinit(descszu,n,nminus,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "projected_spin_basis_scalapack: DESCINIT failed for U-"
    call pzgemm('N','N',n,nminus,nocc,one,uocc,1,1,descu, &
      q,1,1,descq,zero,uminus,1,1,descszu)
    call descinit(descszu,n,nplus,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "projected_spin_basis_scalapack: DESCINIT failed for U+"
    call pzgemm('N','N',n,nplus,nocc,one,uocc,1,1,descu, &
      q,1,nminus+1,descq,zero,uplus,1,1,descszu)
  end subroutine projected_spin_basis_scalapack


  ! Form one symmetric difference of dual-state bases. The negative
  ! twist reuses S_+^{-H}; only one overlap factorization is required.
  subroutine twist_difference_scalapack(grid,uocc,nocc,phase,delta)
    type(scalapack_grid),intent(in)       :: grid
    complex(8),intent(in)                 :: uocc(:,:),phase(:)
    integer,intent(in)                    :: nocc
    complex(8),allocatable,intent(out)    :: delta(:,:)
    complex(8),allocatable                :: dup(:,:),vplus(:,:)
    complex(8),allocatable                :: overlap(:,:)
    integer                               :: n,mrow,mcol,srow,scol
    integer                               :: descu(9),descov(9),info
    integer                               :: i,jglobal
    integer,external                      :: numroc,indxl2g
    external                              :: descinit
    integer,allocatable                   :: ipiv(:)
    complex(8),allocatable                :: work(:)
    integer,allocatable                   :: iwork(:)
    complex(8)                            :: work_query(1)
    integer                               :: iwork_query(1),lw,liw
    integer(8)                            :: tick_start,tick_stop,tick_rate
    external                              :: pzgemm,pzgetrf,pzgetri
    !
    n=size(phase)
    mrow=size(uocc,1)
    mcol=size(uocc,2)
    allocate(dup(mrow,mcol),source=zero)
    allocate(vplus(mrow,mcol),source=zero)
    allocate(delta(mrow,mcol),source=zero)
    do i=1,mrow
      jglobal=indxl2g(i,grid%block,grid%myrow,0,grid%nprow)
      if(jglobal>n)cycle
      dup(i,:)=phase(jglobal)*uocc(i,:)
    enddo
    call descinit(descu,n,nocc,grid%block,grid%block,0,0, &
      grid%context,mrow,info)
    if(info/=0)error stop "twist_difference_scalapack: DESCINIT failed for U"
    srow=max(1,numroc(nocc,grid%block,grid%myrow,0,grid%nprow))
    scol=max(1,numroc(nocc,grid%block,grid%mycol,0,grid%npcol))
    allocate(overlap(srow,scol))
    call descinit(descov,nocc,nocc,grid%block,grid%block,0,0, &
      grid%context,srow,info)
    if(info/=0)error stop "twist_difference_scalapack: DESCINIT failed for S"
    !
    call pzgemm('C','N',nocc,nocc,n,one,uocc,1,1,descu, &
      dup,1,1,descu,zero,overlap,1,1,descov)
    allocate(ipiv(max(1,srow+grid%block)))
    call system_clock(tick_start,tick_rate)
    call pzgetrf(nocc,nocc,overlap,1,1,descov,ipiv,info)
    if(info/=0)error stop "twist_difference_scalapack: PZGETRF failed"
    call pzgetri(nocc,overlap,1,1,descov,ipiv,work_query,-1, &
      iwork_query,-1,info)
    if(info/=0)error stop "twist_difference_scalapack: PZGETRI query failed"
    lw=max(1,int(real(work_query(1),8)))
    liw=max(1,iwork_query(1))
    allocate(work(lw),iwork(liw))
    call pzgetri(nocc,overlap,1,1,descov,ipiv,work,lw, &
      iwork,liw,info)
    if(info/=0)error stop "twist_difference_scalapack: PZGETRI failed"
    call system_clock(tick_stop)
    if(grid%rank==0)write(*,'(a,i0,a,f12.3)') &
      "ScaLAPACK overlap inverse: Nocc=",nocc," wall s=", &
      dble(tick_stop-tick_start)/dble(tick_rate)
    !
    call pzgemm('N','N',n,nocc,nocc,one,dup,1,1,descu, &
      overlap,1,1,descov,zero,vplus,1,1,descu)
    do i=1,mrow
      jglobal=indxl2g(i,grid%block,grid%myrow,0,grid%nprow)
      if(jglobal>n)cycle
      dup(i,:)=conjg(phase(jglobal))*uocc(i,:)
    enddo
    call pzgemm('N','C',n,nocc,nocc,one,dup,1,1,descu, &
      overlap,1,1,descov,zero,delta,1,1,descu)
    delta=0.5d0*(delta-vplus)
  end subroutine twist_difference_scalapack


  !##################################################################
  !                 COMPUTATIONAL ROUTINES
  !##################################################################
  !------------------------------------------------------------------
  !Build the periodic gauge:  |u_j(b)> = e^{+ib.R}|u_j(0)>
  !using Bloch eigenstates (U) and reciprocal basis states b
  !(b can be any k-point indeed)
  !------------------------------------------------------------------
  function periodic_gauge_lapack(U,b) result(Ub)
    complex(8),dimension(:,:),intent(in)  :: U
    real(8),dimension(2),intent(in)       :: b
    complex(8),dimension(:,:),allocatable :: Ub
    real(8),dimension(:,:),allocatable    :: R
    real(8),dimension(:),allocatable      :: RdotB
    complex(8),dimension(:),allocatable   :: Varg
    integer                               :: i,j,N,nrow,ninternal
    !
    nrow = size(U,1)
    N    = size(U,2)
    if(Nlat<1.or.modulo(nrow,Nlat)/=0) &
      error stop "periodic_gauge_lapack: invalid U row count"
    ninternal = nrow/Nlat
    !
    !Build the position array:
    R = TB_build_Rcoord([Nx,Ny],ninternal=ninternal)
    allocate(RdotB(nrow),Varg(nrow))
    forall(i=1:nrow)RdotB(i) = dot_product(R(i,:),b)
    Varg = dcmplx(cos(RdotB),sin(RdotB))
    !
    if(allocated(Ub))deallocate(Ub)
    allocate(Ub(nrow,N));Ub=zero
    forall(j=1:N)Ub(:,j) = Varg(:)*U(:,j)
  end function periodic_gauge_lapack


  !------------------------------------------------------------------
  ! Build dual states for all columns of an explicitly supplied
  ! occupied basis. U and Ub have shape [Nrow,Noccupied].
  !------------------------------------------------------------------
  function dual_state_basis_lapack(U,Ub) result(Vb)
    complex(8),dimension(:,:),intent(in)  :: U
    complex(8),dimension(:,:),intent(in)  :: Ub
    complex(8),dimension(:,:),allocatable :: Vb
    complex(8),dimension(:,:),allocatable :: S
    integer                               :: nrow,nocc
    !
    nrow = size(U,1)
    nocc = size(U,2)
    if(any(shape(Ub)/=[nrow,nocc])) &
      error stop "dual_state_basis_lapack: U and UB shapes differ"
    if(nocc<1.or.nocc>nrow) &
      error stop "dual_state_basis_lapack: invalid occupied basis"
    allocate(S(nocc,nocc))
    S = transpose(conjg(U)).mx.Ub
    call inv(S)
    allocate(Vb(nrow,nocc))
    Vb = Ub.mx.S
  end function dual_state_basis_lapack


  !------------------------------------------------------------------
  ! Build the dual state implementing the parallel transport:
  !  !|\~{u}_j(b)⟩ =\sum_{a=1,...,Nocc} S^{−1}_{aj}(b)|u_a(b)⟩
  !
  ! Use Bloch eigenstates (U) and Periodic gage (Ub).
  ! Spin=0,1,2. 0=spinless, 1,2=up,dw
  !
  ! S_mn = <u_m0|u_nb> = <u_m0|e^{-ib.R}|u_n0>
  !------------------------------------------------------------------
  function dual_state_lapack(U,Ub,spin) result(Vb)
    complex(8),dimension(:,:)             :: U
    complex(8),dimension(:,:)             :: Ub
    integer,optional                      :: spin
    complex(8),dimension(:,:),allocatable :: Vb
    complex(8),dimension(:,:),allocatable :: S
    integer                               :: spin_
    integer                               :: N,a
    !
    spin_ = 0;if(present(spin))spin_=spin
    if(spin_<0.OR.spin_>2)stop "dual_state_lapack error: spin < 0 OR spin > 2"
    !
    N = Nocc
    a = 0
    if(spin_>0)call projected_spin_sector_lapack(spin_,a,N)
    !
    allocate(S(N,N));S=zero
    S = ( transpose(conjg(U(:,a+1:a+N))).mx. Ub(:,a+1:a+N) )
    !
    call inv(S)
    !
    if(allocated(Vb))deallocate(Vb)
    allocate(Vb(Nlso,N))
    Vb = ( Ub(:,a+1:a+N).mx.S)
    !
  end function dual_state_lapack


  !------------------------------------------------------------------
  ! Return the column offset and rank of one spectral sector of
  ! Uocc^+ Sz Uocc. EIGH orders EPSP increasingly, so SPIN=1 is the
  ! negative sector and SPIN=2 is the positive sector. The ranks need
  ! not be equal when time-reversal symmetry is broken.
  !------------------------------------------------------------------
  subroutine projected_spin_sector_lapack(spin,offset,nsector)
    integer,intent(in)  :: spin
    integer,intent(out) :: offset,nsector
    real(8),parameter   :: spin_tol=1d-10
    integer             :: nminus,nplus,nzero
    !
    if(spin<1.or.spin>2) &
      error stop "projected_spin_sector_lapack: SPIN must be 1 or 2"
    if(.not.allocated(Epsp).or.size(Epsp)/=Nocc) &
      error stop "projected_spin_sector_lapack: EPSP is unavailable"
    nminus = count(Epsp < -spin_tol)
    nplus  = count(Epsp >  spin_tol)
    nzero  = Nocc-nminus-nplus
    if(nzero>0) &
      error stop "projected_spin_sector_lapack: projected spin gap is closed"
    select case(spin)
     case(1)
      offset  = 0
      nsector = nminus
     case(2)
      offset  = nminus
      nsector = nplus
    end select
    if(nsector<1) &
      error stop "projected_spin_sector_lapack: empty spin sector"
  end subroutine projected_spin_sector_lapack


  !------------------------------------------------------------------
  ! Build the Bloch ground state projected representation of the
  ! spin operators Sz: PSzP = P^+ . Sz. P
  ! where P = \sum_occ|gs><gs| is the projection onto occupied states
  ! PSzP_{a'b'}  = [U^+]_{a'a} Sz_{ab} U_{b,b'}
  !------------------------------------------------------------------
  subroutine eigh_PSzP_lapack()
    if(allocated(PSzP))deallocate(PSzP)
    if(allocated(Epsp))deallocate(Epsp)
    allocate(PSzP(Nocc,Nocc))
    allocate(Epsp(Nocc))
    PSzP = conjg(transpose(U(:,1:Nocc))).mx. (Sz.mx.U(:,1:Nocc))
    call eigh(PSzP,Epsp)
    call save_array("Epszp.dat",Epsp)
    call check_Pgap("eigh_PSzP_lapack")
    !
  end subroutine eigh_PSzP_lapack

  !
  ! Return the matrix representation Uocc^H Sz Uocc without
  ! diagonalizing it. This helper does not change the global PSzP
  ! state.
  function PSzP_Matrix_lapack() result(PSzP)
    complex(8),dimension(:,:),allocatable :: PSzP
    PSzP = ( conjg(transpose(U(:,1:Nocc))).mx. (Sz.mx.U(:,1:Nocc)) )
  end function PSzP_Matrix_lapack


  !------------------------------------------------------------------
  ! Get the chemical potential: unused. Can be implemented using fzero
  !------------------------------------------------------------------
  function chemical_potential_lapack(e,beta,nocc) result(mu)
    real(8),dimension(:) :: e
    real(8)              :: beta
    integer              :: nocc
    real(8)              :: mu
    real(8)              :: a, b, n,err
    integer              :: info,iter
    integer,parameter    :: Niter=200
    real(8),parameter    :: eps=1d-7
    a = minval(e); b = maxval(e)
    do iter=1,200
      mu = 0.5d0*(a + b)
      n  = sum(fermi(e-mu, beta))
      err= n - nocc
      if(err<0d0)then
        a = mu
      else
        b = mu
      endif
      print*,iter,err
      if(abs(err)<eps)return
    enddo
    stop "ERROR chemical_potential_lapack: failed after 200 iterations"
  end function chemical_potential_lapack


  ! Build the global zero-temperature occupied bases from the
  ! globally stored sector eigensystems. A state at MU is reported
  ! and excluded because it does not define an idempotent projector.
  subroutine setup_occupied_bases_lapack()
    if(spin_blocks==0)return
    if(spin_blocks==1.and.allocated(Uocc_up))return
    if(spin_blocks==2.and.allocated(Uocc_up).and. &
      allocated(Uocc_down))return
    if(.not.allocated(U_up).or..not.allocated(Ev_up)) &
      error stop "setup_occupied_bases_lapack: up eigensystem is not set"
    call set_occupied_basis_lapack(U_up,Ev_up,"up",Uocc_up,Nocc_up)
    if(spin_blocks==1)then
      Nocc_down = Nocc_up
    else
      if(.not.allocated(U_down).or..not.allocated(Ev_down)) &
        error stop "setup_occupied_bases_lapack: down eigensystem is not set"
      call set_occupied_basis_lapack(U_down,Ev_down,"down", &
        Uocc_down,Nocc_down)
    endif
    Nocc = Nocc_up+Nocc_down
  end subroutine setup_occupied_bases_lapack


  ! Extract the columns with E<MU from one ordered dense eigensystem.
  ! The routine returns the explicit occupied basis and its rank, while
  ! rejecting empty or completely occupied sectors.
  subroutine set_occupied_basis_lapack(evec,eval,sector,Uocc,noccupied)
    complex(8),dimension(:,:),intent(in)              :: evec
    real(8),dimension(:),intent(in)                   :: eval
    character(len=*),intent(in)                       :: sector
    complex(8),dimension(:,:),allocatable,intent(out) :: Uocc
    integer,intent(out)                               :: noccupied
    real(8),parameter                                 :: mu_tol=1d-12
    real(8),parameter                                 :: order_tol=1d-10
    integer                                           :: n
    !
    n = size(eval)
    if(any(shape(evec)/=[n,n])) &
      error stop "set_occupied_basis_lapack: invalid eigenvector shape"
    if(n>1.and.any(eval(2:)<eval(:n-1)-order_tol)) &
      error stop "set_occupied_basis_lapack: eigenvalues are not ordered"
    if(any(abs(eval-mu)<=mu_tol)) &
      write(*,*)"occupied levels warning: level at MU in ",trim(sector)
    noccupied = count(eval<mu-mu_tol)
    if(noccupied<1.or.noccupied>=n) &
      error stop "set_occupied_basis_lapack: empty or complete sector"
    allocate(Uocc(n,noccupied),source=evec(:,1:noccupied))
    write(*,*)"Occupied states [",trim(sector),"]:",noccupied
  end subroutine set_occupied_basis_lapack


  !------------------------------------------------------------------
  ! smearing_lapack the Fermi step function using temperature cutoff
  !------------------------------------------------------------------
  function smearing_lapack(state,u,evals,beta,mu) result(weight)
    complex(8),dimension(:)   :: state
    complex(8),dimension(:,:) :: u
    real(8),dimension(:)      :: evals
    real(8)                   :: beta
    real(8)                   :: mu
    real(8)                   :: weight,ww,fw
    integer                   :: i,N
    N = size(u,2)
    weight = 1d0
    if(beta<1d3)then
      weight  = 0d0
      do i=1,N
        ww = dot_product(state, u(:,i))
        fw = fermi(evals(i)-mu,beta)
        weight = weight+fw*abs(ww)**2
      enddo
    endif
  end function smearing_lapack


  !------------------------------------------------------------------
  ! Returns the coordinates of the orbitals in the supercell.
  ! Both lattices use primitive coordinates with fractional offsets.
  !------------------------------------------------------------------
  function TB_build_Rcoord(Nvec,to_home,ninternal) result(Rcoord)
    integer,dimension(:)               :: Nvec     ![Nx,Ny]
    logical,optional                   :: to_home
    integer,optional                   :: ninternal
    real(8),dimension(:,:),allocatable :: Rcoord   ![Nx*Ny*Nso,D=2]
    integer                            :: Nlat     !
    real(8),dimension(:,:),allocatable :: Rgrid    ![Nx*Ny,2]
    integer                            :: Ndim,Ngrd
    real(8),dimension(2)               :: e1,e2
    integer                            :: igrd,io,i,nint
    integer                            :: ir,ix,iy,iz,Nr(3),D
    real(8)                        :: position(2)
    logical :: rescale
    !
    rescale = .true. ;if(present(to_home))rescale=to_home
    nint = Nso
    if(present(ninternal))nint=ninternal
    if(nint<1)error stop "TB_build_Rcoord: invalid NINTERNAL"
    !
    Ndim = size(Nvec)
    Ngrd = product(Nvec)
    !
    if(allocated(Rcoord))deallocate(Rcoord)
    allocate(Rcoord(Ngrd*nint,Ndim))
    !
    D = size(Nvec)
    Nr=1
    do ir=1,D
      Nr(ir)=Nvec(ir)
    enddo
    if(product(Nr)/=product(Nvec))stop "TB_build_Rcoord ERROR: product(Nrvec) != product(Nr)"
    !
    call TB_get_ei(e1,e2)
    !
    ir=0
    do iy=1,Nr(2)
      do ix=1,Nr(1)
        do io=1,nint
          ir=ir+1
          position = dble([ix,iy])
          if(allocated(orbital_basis))position = position + orbital_basis(io,:)
          if(rescale)position = position/Nr(1:2)
          Rcoord(ir,:) = position(1)*e1(1:D) + position(2)*e2(1:D)
        enddo
      enddo
    enddo
  end function TB_build_Rcoord


end module TB_LCM
