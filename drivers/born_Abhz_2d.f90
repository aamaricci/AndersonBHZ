! Compute a disorder-averaged BHZ self-energy, densities, and the
! spin-Chern invariant of its topological Hamiltonian.
! Standard inputs come from COMMON::read_input. Additional controls:
! BORN_METHOD, BORN_MIX, BORN_TOL, and BORN_MAXITER.
program born_Abhz
  use COMMON
  use BHZ_BORN
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer                          :: ix,iy,ik,iw,u,iteration_unit
  integer                          :: iter,born_maxiter
  real(8)                          :: kx,ky,omega,residual,res
  real(8)                          :: born_mix,born_tol
  real(8)                          :: tz,sz,frac,tz_zero,sz_zero
  real(8)                          :: left,right,pi_value,chern_top,gap_top
  complex(8)                       :: s(4,4),s_fermi(4,4),c(5),c_fermi(5),z
  complex(8)                       :: gloc(4,4),vertex(4,4),sigma_herm(4,4)
  complex(8),allocatable           :: h(:,:,:),h_top(:,:,:)
  real(8),allocatable              :: kgrid(:),omegagrid(:)
  real(8),allocatable              :: rho_tz(:),rho_sz(:)
  character(len=16)                :: born_method,channel_name
  integer                          :: born_maxiter_input
  logical                          :: fermi_found

  ! Read the standard AndersonBHZ input, then the extra controls that
  ! select and configure the disorder-averaging approximation.
  call parse_input_file(inputFILE,"ABHZ.conf")
  call read_input(inputFILE)
  call parse_input_variable(born_method,"BORN_METHOD",inputFILE, &
    default="born",comment="Born, SCBA, or CPA")
  call parse_input_variable(born_mix,"BORN_MIX",inputFILE,default=0.5d0)
  call parse_input_variable(born_tol,"BORN_TOL",inputFILE,default=1d-10)
  call parse_input_variable(born_maxiter_input,"BORN_MAXITER",inputFILE, &
    default=500)
  born_method=to_lower(trim(born_method))
  select case(trim(born_method))
  case("born","scba","cpa")
  case default
    error stop "born_Abhz: BORN_METHOD must be born, scba, or cpa"
  end select
  if(.not.ieee_is_finite(born_mix).or.born_mix<=0d0.or.born_mix>1d0) &
    error stop "born_Abhz: BORN_MIX must satisfy 0 < BORN_MIX <= 1"
  if(.not.ieee_is_finite(born_tol).or.born_tol<=0d0) &
    error stop "born_Abhz: BORN_TOL must be positive and finite"
  if(born_maxiter_input<1) &
    error stop "born_Abhz: BORN_MAXITER must be positive"
  if(Lfreq<2.or.wmin>=0d0.or.wmax<=0d0) &
    error stop "born_Abhz: density grid must bracket omega=0 with Lfreq>=2"
  born_maxiter=born_maxiter_input

  ! Select one disorder channel from the common input. The output names
  ! use the same scalar/mass/spin labels as the disorder definitions.
  select case(disorder_type)
  case(0)
    vertex=Gamma0
    channel_name="scalar"
  case(1)
    vertex=Gamma5
    channel_name="mass"
  case(2)
    vertex=GammaS
    channel_name="spin"
  case default
    error stop "born_Abhz: invalid DISORDER_TYPE"
  end select

  ! Nx sets the number of momenta per direction; Lfreq is the number
  ! of real-frequency points used both for Sigma and density quadrature.
  allocate(h(4,4,Nx*Nx),h_top(4,4,Nx*Nx))
  allocate(kgrid(Nx),omegagrid(Lfreq),rho_tz(Lfreq),rho_sz(Lfreq))
  kgrid=linspace(0d0,2d0*acos(-1d0),Nx,iend=.false.)
  omegagrid=linspace(wmin,wmax,Lfreq)
  pi_value=acos(-1d0)

  ! Store k with ky as the fastest index for the spin-block Berry mesh.
  ik=0
  do ix=1,Nx
    kx=kgrid(ix)
    do iy=1,Nx
      ky=kgrid(iy)
      ik=ik+1
      h(:,:,ik)=(mh-cos(kx)-cos(ky))*Gamma5 &
        +lambda*sin(kx)*GammaX+lambda*sin(ky)*GammaY
    enddo
  enddo

  ! Compute the selected self-energy and local spectral densities on
  ! one shared frequency loop. Tz and Sz are site averages per cell.
  open(newunit=u,file=trim(born_method)//'_'//trim(channel_name)//'.dat', &
    status='replace',action='write')
  write(u,'(a)') &
    '# 1.omega 2.ReSigma0 3.broadening 4.deltaM 5.ImSigmaM 6.Meff'
  if(born_method/='born')then
    open(newunit=iteration_unit, &
      file=trim(born_method)//'_'//trim(channel_name)//'_iterations.dat', &
      status='replace',action='write')
    write(iteration_unit,'(a)') '# 1.omega 2.iterations 3.residual'
  endif
  fermi_found=.false.
  do iw=1,Lfreq
    omega=omegagrid(iw)
    z=cmplx(omega+mu,ieta,8)
    select case(trim(born_method))
    case('born')
      call born_self_energy(h,z,vertex,born_box_variance(Wdis),s)
      iter=0
      residual=0d0
    case('scba')
      call scba_self_energy(h,z,vertex,born_box_variance(Wdis), &
        born_mix,born_tol,born_maxiter,s,iter,residual)
    case('cpa')
      call cpa_bhz_box(h,z,Wdis,born_mix,born_tol,born_maxiter, &
        s,iter,residual)
    end select
    if(born_method/='born')then
      write(iteration_unit,'(es24.15,i8,es24.15)') omega,iter,residual
      if(residual>born_tol)then
        close(iteration_unit)
        close(u)
        error stop "born_Abhz: self-consistency failed; inspect iterations"
      endif
    endif

    ! Recompute the dressed local Green function for spectral densities.
    call local_green_function(h,z,s,gloc)
    rho_tz(iw)=-aimag(sum(Gamma5*transpose(gloc)))/(2d0*pi_value)
    rho_sz(iw)=-aimag(sum(GammaS*transpose(gloc)))/(2d0*pi_value)
    call decompose_bhz_sigma(s,Gamma0,Gamma5,GammaX,GammaY,GammaS,c,res)
    write(u,'(6es24.15)') omega,real(c(1)), -aimag(c(1)), &
      real(c(2)),aimag(c(2)),mh+real(c(2))
    if(abs(omega)<=1d-12)then
      s_fermi=s
      c_fermi=c
      fermi_found=.true.
    endif
  enddo
  close(u)
  if(born_method/='born')close(iteration_unit)

  ! Integrate the retarded spectral density from WMIN to the Fermi
  ! energy. If zero lies between mesh points, interpolate to omega=0.
  tz=0d0
  sz=0d0
  do iw=2,Lfreq
    left=omegagrid(iw-1)
    right=omegagrid(iw)
    if(left>=0d0)exit
    if(right<=0d0)then
      tz=tz+(right-left)*(rho_tz(iw-1)+rho_tz(iw))/2d0
      sz=sz+(right-left)*(rho_sz(iw-1)+rho_sz(iw))/2d0
    else
      frac=-left/(right-left)
      tz_zero=rho_tz(iw-1)+frac*(rho_tz(iw)-rho_tz(iw-1))
      sz_zero=rho_sz(iw-1)+frac*(rho_sz(iw)-rho_sz(iw-1))
      tz=tz+(-left)*(rho_tz(iw-1)+tz_zero)/2d0
      sz=sz+(-left)*(rho_sz(iw-1)+sz_zero)/2d0
      exit
    endif
  enddo
  open(newunit=u,file='born_densities.dat',status='replace',action='write')
  write(u,'(a)') '# T=0 spectral integral from WMIN to omega=0; per unit cell'
  write(u,'(a)') '# 1.Tz 2.Sz'
  write(u,'(2es24.15)') tz,sz
  close(u)

  ! The topological Hamiltonian is -G^{-1}(k,omega=0), using the
  ! Hermitian part of the retarded self-energy as a finite-eta estimate.
  if(.not.fermi_found)then
    z=cmplx(mu,ieta,8)
    select case(trim(born_method))
    case('born')
      call born_self_energy(h,z,vertex,born_box_variance(Wdis),s_fermi)
    case('scba')
      call scba_self_energy(h,z,vertex,born_box_variance(Wdis), &
        born_mix,born_tol,born_maxiter,s_fermi,iter,residual)
    case('cpa')
      call cpa_bhz_box(h,z,Wdis,born_mix,born_tol,born_maxiter, &
        s_fermi,iter,residual)
    end select
    call decompose_bhz_sigma(s_fermi,Gamma0,Gamma5,GammaX,GammaY, &
      GammaS,c_fermi,res)
  endif
  sigma_herm=0.5d0*(s_fermi+transpose(conjg(s_fermi)))
  do ik=1,Nx*Nx
    h_top(:,:,ik)=h(:,:,ik)+sigma_herm-mu*Gamma0
  enddo
  call spin_block_topology(h_top,chern_top,gap_top)
  open(newunit=u,file='born_topology.dat',status='replace',action='write')
  write(u,'(a)') &
    '# Spin-block FHS of H_top=H+ReSigma(omega=0)-mu*I; finite-eta estimate'
  write(u,'(a)') &
    '# 1.spin_chern_top 2.indirect_gap 3.ReSigma0 4.ImSigma0 5.ReSigma5 6.ImSigma5'
  write(u,'(6es24.15)') chern_top,gap_top,real(c_fermi(1)), &
    aimag(c_fermi(1)),real(c_fermi(2)),aimag(c_fermi(2))
  close(u)

  deallocate(h,h_top,kgrid,omegagrid,rho_tz,rho_sz)
contains

  ! Evaluate the occupied-band Chern number separately in the conserved
  ! spin blocks. This avoids arbitrary rotations between degenerate
  ! occupied spin states in a 4x4 eigensolver at each momentum.
  subroutine spin_block_topology(hk,spin_chern,indirect_gap)
    complex(8),intent(in)  :: hk(:,:,:)
    real(8),intent(out)    :: spin_chern,indirect_gap
    complex(8),allocatable :: state_up(:,:,:),state_down(:,:,:)
    complex(8)             :: hup(2,2),hdown(2,2),links(4),phase_product
    real(8)                :: eval_up(2),eval_down(2),chern_up,chern_down
    real(8)                :: max_occupied,min_unoccupied,pi_local
    integer                :: nkx,nky,ix_local,iy_local,ix_next,iy_next,ik_local
    integer                :: link
    !
    nkx=Nx
    nky=Nx
    if(nkx<2.or.nky<2.or.nkx*nky/=size(hk,3)) &
      error stop "born_Abhz: invalid topology mesh shape"
    if(size(hk,1)/=4.or.size(hk,2)/=4) &
      error stop "born_Abhz: topology Hamiltonian must be 4x4"
    if(maxval(abs(hk(1:2,3:4,:)))>1d-12.or. &
      maxval(abs(hk(3:4,1:2,:)))>1d-12) &
      error stop "born_Abhz: spin-block topology requires conserved Sz"
    allocate(state_up(2,nkx,nky),state_down(2,nkx,nky))
    max_occupied=-huge(1d0)
    min_unoccupied=huge(1d0)
    !
    ! Diagonalize both 2x2 spin sectors and retain the occupied state.
    do ix_local=1,nkx
      do iy_local=1,nky
        ik_local=(ix_local-1)*nky+iy_local
        hup=hk(1:2,1:2,ik_local)
        hdown=hk(3:4,3:4,ik_local)
        call eigh(hup,eval_up)
        call eigh(hdown,eval_down)
        state_up(:,ix_local,iy_local)=hup(:,1)
        state_down(:,ix_local,iy_local)=hdown(:,1)
        max_occupied=max(max_occupied,eval_up(1),eval_down(1))
        min_unoccupied=min(min_unoccupied,eval_up(2),eval_down(2))
      enddo
    enddo
    indirect_gap=min_unoccupied-max_occupied
    !
    ! Sum normalized U(1) link phases for each occupied spin band.
    pi_local=acos(-1d0)
    chern_up=0d0
    chern_down=0d0
    do ix_local=1,nkx
      ix_next=modulo(ix_local,nkx)+1
      do iy_local=1,nky
        iy_next=modulo(iy_local,nky)+1
        links(1)=dot_product(state_up(:,ix_local,iy_local), &
          state_up(:,ix_local,iy_next))
        links(2)=dot_product(state_up(:,ix_local,iy_next), &
          state_up(:,ix_next,iy_next))
        links(3)=dot_product(state_up(:,ix_next,iy_next), &
          state_up(:,ix_next,iy_local))
        links(4)=dot_product(state_up(:,ix_next,iy_local), &
          state_up(:,ix_local,iy_local))
        do link=1,4
          if(abs(links(link))<=1d-14) &
            error stop "born_Abhz: vanishing spin-up Berry link"
          links(link)=links(link)/abs(links(link))
        enddo
        phase_product=product(links)
        chern_up=chern_up-aimag(log(phase_product))/(2d0*pi_local)
        !
        links(1)=dot_product(state_down(:,ix_local,iy_local), &
          state_down(:,ix_local,iy_next))
        links(2)=dot_product(state_down(:,ix_local,iy_next), &
          state_down(:,ix_next,iy_next))
        links(3)=dot_product(state_down(:,ix_next,iy_next), &
          state_down(:,ix_next,iy_local))
        links(4)=dot_product(state_down(:,ix_next,iy_local), &
          state_down(:,ix_local,iy_local))
        do link=1,4
          if(abs(links(link))<=1d-14) &
            error stop "born_Abhz: vanishing spin-down Berry link"
          links(link)=links(link)/abs(links(link))
        enddo
        phase_product=product(links)
        chern_down=chern_down-aimag(log(phase_product))/(2d0*pi_local)
      enddo
    enddo
    spin_chern=0.5d0*(chern_up-chern_down)
    deallocate(state_up,state_down)
  end subroutine spin_block_topology
end program born_Abhz
