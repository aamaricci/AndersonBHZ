MODULE TB_BUILD
  USE COMMON
  implicit none
  private

  complex(8),dimension(:,:,:),allocatable,public   :: Hk
  complex(8),dimension(:,:,:),allocatable,public   :: Hij
  complex(8),dimension(:,:,:,:),allocatable,public :: Hlat
  complex(8),dimension(:,:),allocatable,public     :: Sz
  integer,dimension(:,:),allocatable               :: Links
  real(8),dimension(:),allocatable                 :: erandom
  integer                                          :: disorder_seed=0

  integer,parameter :: km_links(6,2) = reshape( &
    [1,0,1,-1,0,-1, 0,1,-1,0,-1,1],[6,2])

  public :: hk_model
  !
  public :: setup_tb
  public :: free_tb
  !
  public :: compose_tb_spH
  public :: build_mf_Abhz


contains


  ! Return the clean 4x4 Bloch Hamiltonian H(k) of the selected
  ! model. This dense momentum-space form is used by translationally
  ! invariant calculations; disorder is introduced only in real space.
  function hk_model(kpoint,N) result(hk)
    real(8),dimension(:)      :: kpoint
    integer                   :: N
    real(8)                   :: ek
    real(8)                   :: kx,ky
    complex(8),dimension(N,N) :: hk
    complex(8)                :: blocks(4,4,0:6),phase
    integer                   :: link
    !
    if(N/=4.or.size(kpoint)<2)error stop "hk_model: expected N=4 and two momenta"
    if(model=="km")then
      call km_hopping(blocks)
      hk = blocks(:,:,0)
      do link=1,3
        phase = exp(xi*dot_product(kpoint(:2),dble(km_links(link,:))))
        hk = hk + phase*blocks(:,:,link) + conjg(phase)*blocks(:,:,link+3)
      enddo
      return
    endif
    kx=kpoint(1)
    ky=kpoint(2)
    ek = -1d0*(cos(kx)+cos(ky))
    Hk = (Mh+ek)*Gamma5 + lambda*sin(kx)*GammaX + lambda*sin(ky)*GammaY
  end function hk_model


  ! Clean Kane-Mele hopping matrices shared by Bloch and CSR builds.
  ! Link zero includes the intracell A-B bond. Links 1:3 point along
  ! a1, a2 and a1-a2. The reverse links are their adjoints.
  subroutine km_spin_hopping(spin,blocks)
    integer,intent(in)     :: spin
    complex(8),intent(out) :: blocks(2,2,0:6)
    complex(8)             :: t2
    integer                :: link
    !
    t2 = km_t2*exp(-xi*spin*km_phase)
    blocks = zero
    blocks(1,1,0) =  km_mass
    blocks(2,2,0) = -km_mass
    blocks(1,2,0) = -km_t
    blocks(2,1,0:2) = -km_t
    blocks(1,1,1:3) = [t2,conjg(t2),conjg(t2)]
    blocks(2,2,1:3) = conjg(blocks(1,1,1:3))
    do link=1,3
      blocks(:,:,link+3) = conjg(transpose(blocks(:,:,link)))
    enddo
  end subroutine km_spin_hopping


  ! Add i lambda_R (s_x d_y - s_y d_x) to the B,A bonds.
  ! d points from A in the target cell to B in the home cell,
  ! with a1=(3/2,sqrt(3)/2), a2=(3/2,-sqrt(3)/2).
  subroutine km_hopping(blocks)
    complex(8),intent(out) :: blocks(4,4,0:6)
    real(8),parameter      :: dx(0:2) = [1d0,-0.5d0,-0.5d0]
    real(8),parameter      :: dy(0:2) = [0d0,-sqrt(3d0)/2,sqrt(3d0)/2]
    integer                :: link
    !
    blocks = zero
    call km_spin_hopping( 1,blocks(1:2,1:2,:))
    call km_spin_hopping(-1,blocks(3:4,3:4,:))
    do link=0,2
      blocks(2,3,link) = km_rashba*(-dx(link)+xi*dy(link))
      blocks(4,1,link) = km_rashba*( dx(link)+xi*dy(link))
    enddo
    blocks(3,2,0) = conjg(blocks(2,3,0))
    blocks(1,4,0) = conjg(blocks(4,1,0))
    do link=1,2
      blocks(:,:,link+3) = conjg(transpose(blocks(:,:,link)))
    enddo
  end subroutine km_hopping


  ! Build a replicated BHZ or Kane-Mele Hamiltonian for IDUM.
  ! KM uses independent A,B potentials in cell order (2*Nlat).
  ! BHZ uses one potential per cell (Nlat).
  ! With SPH:
  ! SPIN=+1/-1 returns one 2*Nlat spin sector and SPIN=0 returns the
  ! complete 4*Nlat Hamiltonian. SPIN defaults to zero. Without SPH,
  ! populate dense arrays for legacy BHZ callers only.
  ! VERBOSE defaults to true and controls logging and disorder output.
  ! A matching erandom_<IDUM>.restart overrides the generated disorder.
  subroutine setup_tb(verbose,spH,spin)
    logical,optional,intent(in)                   :: verbose
    type(sparse_zmatrix_csr),optional,intent(out) :: spH
    integer,optional,intent(in)                   :: spin
    logical                                       :: verbose_,bool,new_disorder
    integer                                       :: ilat
    integer                                       :: spin_,ndis
    complex(8)                                    :: channel(4,4)
    !
    verbose_ = .true. ; if(present(verbose))verbose_=verbose
    spin_ = 0         ; if(present(spin))spin_=spin
    !
    call check_dimension("setup_tb")
    !
    if(abs(spin_)>1) error stop "setup_tb: SPIN must be -1, 0 or +1"
    if(.not.present(spH).and.spin_/=0)error stop "setup_tb: dense legacy setup requires SPIN=0"
    !
    select case(disorder_type)
     case(0)
      channel = Gamma0
     case(1)
      channel = Gamma5
     case(2)
      channel = GammaS
     case default
      error stop "setup_tb: DISORDER_TYPE must be in [0,2]"
    end select
    !
    if(model=="km".and..not.present(spH))error stop "setup_tb: KM requires SPH"
    ndis = merge(2*Nlat,Nlat,model=="km")
    new_disorder = .not.allocated(erandom)
    if(new_disorder)then
      allocate(erandom(ndis))
      call mersenne_init(idum)
      call mt_random(erandom)
      erandom = (2d0*erandom-1d0)*Wdis/2d0
      inquire(file='erandom_'//str(idum)//'.restart',exist=bool)
      if(bool)then
        if(file_length('erandom_'//str(idum)//'.restart')/=ndis) &
          error stop "setup_tb: invalid disorder restart length"
        call read_array('erandom_'//str(idum)//'.restart',erandom)
      else
        ! The realized field is the compact authoritative input for
        ! later spectral post-processing. It also protects old runs
        ! from future changes in the random-number call sequence.
        inquire(file='erandom_'//str(idum)//'.used',exist=bool)
        if(bool)then
          if(file_length('erandom_'//str(idum)//'.used')/=ndis) &
            error stop "setup_tb: invalid disorder used length"
          call read_array('erandom_'//str(idum)//'.used',erandom)
        endif
      endif
      disorder_seed = idum
    elseif(disorder_seed/=idum)then
      error stop "setup_tb: call free_tb before changing IDUM"
    endif
    if(verbose_.and.new_disorder)then
      write(*,*) "Solve IDUM:",idum," Nlso:",Nlso
      call save_array('erandom_'//str(idum)//'.used',erandom)
    endif
    !
    if(allocated(Links))deallocate(Links)
    if(model=="km")then
      allocate(Links,source=km_links)
    else
      allocate(Links(4,2))
      Links(1,:) = [1,0]
      Links(2,:) = [0,1]
      Links(3,:) = [-1,0]
      Links(4,:) = [0,-1]
      !
    endif
    !
    if(present(spH))then
      call build_tb_sparse(spH,channel,spin_)
    else
      if(allocated(Hlat))deallocate(Hlat)
      if(allocated(Hij))deallocate(Hij)
      if(allocated(Sz))deallocate(Sz)
      allocate(Hlat(Nso,Nso,Nlat,Nlat),Hij(Nlso,Nlso,1))
      call TB_build_model(Hlat,bhz_hopping,Nso,[Nx,Ny],Links,pbc=tb_pbc)
      do ilat=1,Nlat
        Hlat(:,:,ilat,ilat) = Hlat(:,:,ilat,ilat) + erandom(ilat)*channel
      enddo
      Hij(:,:,1) = reshape_rank4_to_rank2(Hlat,Nso,Nlat)
      Sz = kron(eye(Nlat),GammaS)
    endif
  end subroutine setup_tb


  ! Release the dense model, lattice links, spin operator and disorder
  ! realization allocated by setup_tb. Call this before changing IDUM.
  subroutine free_tb
    if(allocated(Hlat))deallocate(Hlat)
    if(allocated(Hij))deallocate(Hij)
    if(allocated(erandom))deallocate(erandom)
    if(allocated(Links))deallocate(Links)
    if(allocated(Sz))deallocate(Sz)
    disorder_seed = 0
  end subroutine free_tb


  ! Insert each physical column once and in increasing order.
  ! For Nx=2 with PBC, opposite links can reach the same site.
  ! The spin-conserving sectors are principal submatrices of the
  ! same four-state cell Hamiltonian. Slice before inserting CSR rows.
  subroutine build_tb_sparse(spH,channel,spin)
    type(sparse_zmatrix_csr),intent(inout) :: spH
    complex(8),intent(in)                  :: channel(4,4)
    integer,intent(in)                     :: spin
    complex(8)                             :: blocks(4,4,0:6),block(4,4)
    complex(8)                             :: onsite(4,4)
    integer                                :: coords(Nlat,2),target(0:6),r(2)
    integer                                :: ilat,jlat,link,io,jo,i,j,nlink
    integer                                :: nblock,offset
    !
    if(model=="km".and.km_rashba/=0d0.and.spin/=0) &
      error stop "build_tb_sparse: Rashba requires SPIN=0"
    nblock = merge(4,2,spin==0)
    offset = merge(2,0,spin==-1)
    nlink = size(Links,1)
    if(model=="km")then
      call km_hopping(blocks)
    else
      do link=0,nlink
        blocks(:,:,link) = bhz_hopping(link,Nso)
      enddo
    endif
    onsite = blocks(:,:,0)
    call TB_build_CoordGrid([Nx,Ny],coords)
    call spH%init(nblock*Nlat,nblock*Nlat)
    !
    do ilat=1,Nlat
      target = 0
      target(0) = ilat
      if(model=="km")then
        blocks(:,:,0) = onsite
        do io=1,4
          blocks(io,io,0) = onsite(io,io) + erandom(2*ilat-1+modulo(io-1,2))
        enddo
      else
        blocks(:,:,0) = onsite + erandom(ilat)*channel
      endif
      do link=1,nlink
        r = coords(ilat,:) + Links(link,:)
        if(tb_pbc)r = modulo(r-1,[Nx,Ny])+1
        if(any(r<1).or.any(r>[Nx,Ny]))cycle
        target(link) = TB_find_IndxCoord(r,[Nx,Ny])
      enddo
      !
      do while(any(target>0))
        jlat = minval(target,mask=target>0)
        block = zero
        do link=0,nlink
          if(target(link)/=jlat)cycle
          block = block + blocks(:,:,link)
          target(link) = 0
        enddo
        do io=1,nblock
          i = io + (ilat-1)*nblock
          do jo=1,nblock
            j = jo + (jlat-1)*nblock
            if(block(offset+io,offset+jo)==zero)cycle
            call spH%fast_insert(block(offset+io,offset+jo),i,j)
          enddo
        enddo
        !
      enddo
      !
    enddo
  end subroutine build_tb_sparse


  ! Return the clean 4x4 on-site term or directed nearest-neighbour
  ! hopping selected by LINK. This dense block is used to assemble the
  ! full real-space BHZ Hamiltonian.
  function bhz_hopping(link,Nso) result(Hts)
    integer                       :: link
    integer                       :: Nso
    complex(8),dimension(Nso,Nso) :: Hts
    select case(link)
     case (0) !LOCAL PART
      Hts =  Mh*Gamma5
     case (1) !RIGHT HOPPING
      Hts = -0.5d0*Gamma5 + xi*0.5d0*lambda*GammaX
     case (2) !UP HOPPING
      Hts = -0.5d0*Gamma5 + xi*0.5d0*lambda*GammaY
     case (3) !LEFT HOPPING
      Hts = -0.5d0*Gamma5 - xi*0.5d0*lambda*GammaX
     case (4) !DOWN HOPPING
      Hts = -0.5d0*Gamma5 - xi*0.5d0*lambda*GammaY
     case default
      stop "bhz_hopping ERROR: link != {0,...,4}"
    end select
  end function bhz_hopping

  ! Assemble a sparse site-major 4*Nlat Hamiltonian from the two
  ! conserved-spin CSR blocks. This is an exact block embedding: the
  ! spin-off-diagonal matrix elements are set to zero.
  function compose_tb_spH(spHup,spHdown) result(spHfull)
    type(sparse_zmatrix_csr),intent(in)  :: spHup,spHdown
    type(sparse_zmatrix_csr)             :: spHfull
    integer                              :: spin,ib,jb,ifull,jfull
    integer                              :: ilat,jlat,iorb,jorb,pos
    !
    if(spHup%Nrow/=2*Nlat.or.spHdown%Nrow/=2*Nlat) &
      error stop "compose_tb_spH: invalid spin-block dimensions"
    call spHfull%init(4*Nlat,4*Nlat)
    do spin=1,2
      do ib=1,2*Nlat
        ilat  = (ib-1)/2+1
        iorb  = modulo(ib-1,2)+1
        ifull = iorb + (spin-1)*2 + (ilat-1)*4
        if(spin==1)then
          do pos=1,spHup%row(ib)%Size
            jb = spHup%row(ib)%cols(pos)
            jlat = (jb-1)/2+1
            jorb = modulo(jb-1,2)+1
            jfull = jorb + (spin-1)*2 + (jlat-1)*4
            call spHfull%fast_insert( &
              spHup%row(ib)%vals(pos),ifull,jfull)
          enddo
        else
          do pos=1,spHdown%row(ib)%Size
            jb = spHdown%row(ib)%cols(pos)
            jlat = (jb-1)/2+1
            jorb = modulo(jb-1,2)+1
            jfull = jorb + (spin-1)*2 + (jlat-1)*4
            call spHfull%fast_insert( &
              spHdown%row(ib)%vals(pos),ifull,jfull)
          enddo
        endif
      enddo
    enddo
  end function compose_tb_spH


  ! Return the mean-field Hamiltonian associated with the converged
  ! local fields A(:,1:2)=[Tz,Sz]. SPH0 is one 2*Nlat spin block for
  ! SPIN=+1/-1, or the complete 4*Nlat matrix for SPIN=0. The returned
  ! CSR matrix owns its storage; SPH0 and A are left unchanged.
  function build_mf_Abhz(spH0,a,spin) result(spHmf)
    type(sparse_zmatrix_csr),intent(in) :: spH0
    real(8),intent(in)                  :: a(:,:)
    integer,intent(in)                  :: spin
    type(sparse_zmatrix_csr)            :: spHmf
    type(sparse_zmatrix_csr)            :: correction
    complex(8),allocatable              :: block(:,:)
    real(8)                             :: orbital_coupling
    real(8)                             :: spin_coupling
    integer                             :: ilat,nblock
    !
    ! Check dimensions before allocating the correction.
    if(abs(spin)>1) &
      error stop "build_mf_Abhz: SPIN must be -1, 0 or +1"
    if(size(a,1)/=Nlat.or.size(a,2)/=2) &
      error stop "build_mf_Abhz: invalid A shape"
    nblock = merge(Nso,2,spin==0)
    if(spH0%Nrow/=Nlat*nblock.or.spH0%Ncol/=spH0%Nrow) &
      error stop "build_mf_Abhz: invalid SPH0 shape"
    !
    ! Build the local Hartree-Fock contribution.
    orbital_coupling = (Uloc-5d0*Jh)/2d0
    spin_coupling    = (Uloc+Jh)/2d0
    allocate(block(nblock,nblock))
    call correction%init(Nlat*nblock,Nlat*nblock)
    do ilat=1,Nlat
      if(spin==0)then
        block = -a(ilat,1)*orbital_coupling*Gamma5 &
          -a(ilat,2)*spin_coupling*GammaS
      else
        block = -a(ilat,1)*orbital_coupling*pauli_tau_z &
          -spin*a(ilat,2)*spin_coupling*pauli_tau_0
      endif
      call insert_local_block(correction,block,ilat)
    enddo
    !
    ! Keep both sparse operands alive while materializing their sum.
    spHmf = spH0 + correction
    call correction%free()
    deallocate(block)
  end function build_mf_Abhz


  ! Insert one dense block on site ILAT in a caller-owned CSR matrix.
  subroutine insert_local_block(spH,block,ilat)
    type(sparse_zmatrix_csr),intent(inout) :: spH
    complex(8),intent(in)                  :: block(:,:)
    integer,intent(in)                     :: ilat
    integer                                :: i,j,io,jo,nblock
    !
    if(size(block,1)/=size(block,2)) &
      error stop "insert_local_block: BLOCK must be square"
    if(ilat<1.or.ilat>Nlat) &
      error stop "insert_local_block: invalid ILAT"
    nblock = size(block,1)
    do io=1,nblock
      i = io+(ilat-1)*nblock
      do jo=1,nblock
        if(block(io,jo)==zero)cycle
        j = jo+(ilat-1)*nblock
        call spH%fast_insert(block(io,jo),i,j)
      enddo
    enddo
  end subroutine insert_local_block

end module TB_BUILD
