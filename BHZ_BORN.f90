module BHZ_BORN
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use SCIFOR, only: eye, inv
  implicit none
  private

  public :: cpa_bhz_box
  public :: scba_self_energy
  public :: born_self_energy
  public :: born_box_variance
  public :: decompose_bhz_sigma
  public :: local_green_function

contains

  ! Return GREEN = (1/Nk) sum_k [Z I - HK_GRID(:,:,k) - SIGMA]^{-1}.
  ! HK_GRID has shape [N,N,Nk]; SIGMA and GREEN have shape [N,N]. The
  ! matrices are dense and replicated and the calculation is serial.
  ! Positive Im(Z) selects the retarded resolvent. Invalid shapes stop.
  ! Matrix inversion and identity setup use SciFortran.
  subroutine local_green_function(hk_grid,z,sigma,green)
    complex(8),intent(in)  :: hk_grid(:,:,:)
    complex(8),intent(in)  :: z,sigma(:,:)
    complex(8),intent(out) :: green(:,:)
    complex(8)             :: resolvent(size(green,1),size(green,2))
    complex(8)             :: identity(size(green,1),size(green,2))
    integer                :: ik,n,nk
    !
    ! Check dimensions before constructing any resolvent.
    n  = size(hk_grid,1)
    nk = size(hk_grid,3)
    if(n<1.or.size(hk_grid,2)/=n.or.nk<1) &
      error stop "local_green_function: invalid HK_GRID shape"
    if(any(shape(sigma)/=[n,n]).or.any(shape(green)/=[n,n])) &
      error stop "local_green_function: invalid matrix shape"
    !
    ! Average the dressed lattice resolvent over the supplied grid.
    identity = eye(n)
    green = (0d0,0d0)
    do ik=1,nk
      resolvent = z*identity-hk_grid(:,:,ik)-sigma
      call inv(resolvent)
      green = green+resolvent
    enddo
    green = green/real(nk,8)
  end subroutine local_green_function


  ! Validate the common serial matrix contract used by BA and SCBA.
  subroutine check_born_inputs(hk_grid,z,vertex,variance,sigma,routine)
    complex(8),intent(in)  :: hk_grid(:,:,:),z,vertex(:,:)
    real(8),intent(in)     :: variance
    complex(8),intent(out) :: sigma(:,:)
    character(*),intent(in):: routine
    integer                :: ik,n,nk
    !
    n  = size(hk_grid,1)
    nk = size(hk_grid,3)
    if(n<1.or.size(hk_grid,2)/=n.or.nk<1) &
      error stop routine//": invalid HK_GRID shape"
    if(any(shape(vertex)/=[n,n]).or.any(shape(sigma)/=[n,n])) &
      error stop routine//": invalid matrix shape"
    if(.not.ieee_is_finite(real(z,8)).or. &
      .not.ieee_is_finite(aimag(z)).or.aimag(z)==0d0) &
      error stop routine//": Z must be finite and off the real axis"
    if(.not.ieee_is_finite(variance).or.variance<0d0) &
      error stop routine//": invalid VARIANCE"
    if(any(.not.ieee_is_finite(abs(vertex))).or. &
      maxval(abs(vertex-transpose(conjg(vertex))))>1d-12) &
      error stop routine//": VERTEX must be finite and Hermitian"
    do ik=1,nk
      if(any(.not.ieee_is_finite(abs(hk_grid(:,:,ik)))).or. &
        maxval(abs(hk_grid(:,:,ik)- &
        transpose(conjg(hk_grid(:,:,ik)))))>1d-12) &
        error stop routine//": HK_GRID must be finite and Hermitian"
    enddo
  end subroutine check_born_inputs

  ! Compute the non-self-consistent Born self-energy for a finite
  ! momentum grid. HK_GRID(:,:,ik) is the clean Bloch Hamiltonian at
  ! momentum IK, Z is the complex frequency, VERTEX is the local
  ! disorder matrix, and VARIANCE is <v^2> per site. SIGMA is the
  ! momentum-averaged matrix self-energy. This routine is serial.
  ! Matrices must be finite and Hermitian. Z must be off the real axis;
  ! positive Im(Z) selects the retarded function. Invalid inputs stop.
  ! No self-consistent update is performed.
  subroutine born_self_energy(hk_grid,z,vertex,variance,sigma)
    complex(8),intent(in)  :: hk_grid(:,:,:)
    complex(8),intent(in)  :: z
    complex(8),intent(in)  :: vertex(:,:)
    real(8),intent(in)     :: variance
    complex(8),intent(out) :: sigma(:,:)
    complex(8),allocatable :: g0(:,:),zero_sigma(:,:)
    integer                :: n,nk
    !
    ! Check the matrix dimensions and scalar inputs.
    call check_born_inputs(hk_grid,z,vertex,variance,sigma, &
      "born_self_energy")
    n  = size(hk_grid,1)
    nk = size(hk_grid,3)
    !
    ! Prepare the identity and the output accumulator.
    allocate(g0(n,n),zero_sigma(n,n))
    zero_sigma = (0d0,0d0)
    call local_green_function(hk_grid,z,zero_sigma,g0)
    !
    ! Apply the per-site variance and normalized momentum average.
    sigma = variance*matmul(vertex,matmul(g0,vertex))
    deallocate(g0,zero_sigma)
  end subroutine born_self_energy


  ! Solve the serial SCBA equation on the same grid and with the same
  ! input contract as born_self_energy. Start from zero at each Z.
  ! MIX in (0,1] damps updates. SIGMA is the last tested iterate.
  ! RESIDUAL is max(abs(F(SIGMA)-SIGMA)), in energy units. ITER counts
  ! map evaluations up to MAXITER. Convergence requires RESIDUAL<=TOL.
  subroutine scba_self_energy(hk_grid,z,vertex,variance,mix,tol, &
    maxiter,sigma,iter,residual)
    complex(8),intent(in)  :: hk_grid(:,:,:),z,vertex(:,:)
    real(8),intent(in)     :: variance,mix,tol
    integer,intent(in)     :: maxiter
    complex(8),intent(out) :: sigma(:,:)
    integer,intent(out)    :: iter
    real(8),intent(out)    :: residual
    complex(8)             :: target(size(sigma,1),size(sigma,2))
    complex(8)             :: local(size(sigma,1),size(sigma,2))
    !
    if(.not.ieee_is_finite(mix).or.mix<=0.or.mix>1) &
      error stop "scba_self_energy: invalid MIX"
    if(.not.ieee_is_finite(tol).or.tol<=0.or.maxiter<1) &
      error stop "scba_self_energy: invalid TOL or MAXITER"
    !
    ! F(0) is simple Born and validates the shared matrix contract.
    call born_self_energy(hk_grid,z,vertex,variance,target)
    sigma=0
    iter=1
    do
      if(any(.not.ieee_is_finite(abs(target)))) &
        error stop "scba_self_energy: nonfinite update"
      residual=maxval(abs(target-sigma))
      if(residual<=tol.or.iter==maxiter)exit
      sigma=sigma+mix*(target-sigma)
      !
      ! Average the dressed resolvent before applying the local vertex.
      call local_green_function(hk_grid,z,sigma,local)
      target=variance*matmul(vertex,matmul(local,vertex))
      iter=iter+1
    enddo
  end subroutine scba_self_energy


  ! Single-site box CPA for the clean spin-major BHZ grid (4,4,Nk).
  ! The three diagonal +/-1 vertices have identical box integrals.
  ! Z is retarded, WIDTH is the full box width. MIX, TOL, MAXITER,
  ! SIGMA, ITER and RESIDUAL follow scba_self_energy. Serial routine.
  ! Requires a symmetry-complete mesh with diagonal local propagator.
  subroutine cpa_bhz_box(hk_grid,z,width,mix,tol,maxiter,sigma,iter,residual)
    complex(8),intent(in)  :: hk_grid(:,:,:),z
    real(8),intent(in)     :: width,mix,tol
    integer,intent(in)     :: maxiter
    complex(8),intent(out) :: sigma(4,4)
    integer,intent(out)    :: iter
    real(8),intent(out)    :: residual
    complex(8)             :: offdiag(4,4),local(4,4),target(4,4),a,r
    integer                :: j,ik,nk
    !
    nk=size(hk_grid,3)
    if(any(shape(hk_grid)/=[4,4,nk]).or.nk<1) &
      error stop "cpa_bhz_box: invalid HK_GRID shape"
    if(.not.all(ieee_is_finite([real(z,8),aimag(z),width,mix,tol]))) &
      error stop "cpa_bhz_box: nonfinite input"
    if(aimag(z)<=0.or.width<0.or.mix<=0.or.mix>1.or.tol<=0.or.maxiter<1) &
      error stop "cpa_bhz_box: invalid Z, WIDTH or iteration controls"
    do ik=1,nk
      offdiag=hk_grid(:,:,ik)
      if(any(.not.ieee_is_finite(abs(offdiag))).or. &
        maxval(abs(offdiag-transpose(conjg(offdiag))))>1d-12) &
        error stop "cpa_bhz_box: invalid clean Hamiltonian"
    enddo
    !
    sigma=0
    target=0
    iter=1
    do
      call local_green_function(hk_grid,z,sigma,local)
      !
      ! Form the diagonal cavity and integrate the box exactly.
      do j=1,4
        a=1d0/local(j,j)+sigma(j,j)
        if(aimag(a)<=0)error stop "cpa_bhz_box: nonretarded cavity"
        r=(width/2)/a
        if(abs(r)<1d-3)then
          target(j,j)=a*r**2*(1d0/3+4d0*r**2/45)
        else
          target(j,j)=a-width/(log(a+width/2)-log(a-width/2))
        endif
      enddo
      offdiag=local
      do j=1,4
        offdiag(j,j)=0
      enddo
      if(maxval(abs(offdiag))>1d-10*max(1d0,maxval(abs(local)))) &
        error stop "cpa_bhz_box: local Green function must be diagonal"
      residual=maxval(abs(target-sigma))
      if(.not.ieee_is_finite(residual))error stop "cpa_bhz_box: invalid residual"
      if(residual<=tol.or.iter==maxiter)exit
      sigma=sigma+mix*(target-sigma)
      iter=iter+1
    enddo
  end subroutine cpa_bhz_box


  ! Return <v^2> for a centered box distribution on [-WIDTH/2,WIDTH/2].
  pure function born_box_variance(width) result(variance)
    real(8),intent(in) :: width
    real(8)            :: variance
    if(.not.ieee_is_finite(width).or.width<0d0) &
      error stop "born_box_variance: WIDTH must be finite and nonnegative"
    variance = width**2/12d0
  end function born_box_variance


  ! Project SIGMA onto the five orthogonal BHZ matrices. COEFFICIENTS
  ! are ordered as [Gamma0,Gamma5,GammaX,GammaY,GammaS]. RESIDUAL_NORM
  ! is the Frobenius norm left outside that five-matrix span.
  subroutine decompose_bhz_sigma(sigma,gamma0,gamma5,gammax,gammay, &
    gammas,coefficients,residual_norm)
    complex(8),intent(in)  :: sigma(:,:)
    complex(8),intent(in)  :: gamma0(:,:),gamma5(:,:),gammax(:,:)
    complex(8),intent(in)  :: gammay(:,:),gammas(:,:)
    complex(8),intent(out) :: coefficients(:)
    real(8),intent(out)    :: residual_norm
    complex(8)             :: basis(4,4,5),residual(4,4)
    integer                :: ibasis
    !
    ! Check the BHZ matrix dimensions before projection.
    if(size(sigma,1)/=4.or.size(sigma,2)/=4) &
      error stop "decompose_bhz_sigma: SIGMA must be 4x4"
    if(size(coefficients)/=5) &
      error stop "decompose_bhz_sigma: COEFFICIENTS must have length 5"
    if(size(gamma0,1)/=4.or.size(gamma0,2)/=4.or. &
      size(gamma5,1)/=4.or.size(gamma5,2)/=4.or. &
      size(gammax,1)/=4.or.size(gammax,2)/=4.or. &
      size(gammay,1)/=4.or.size(gammay,2)/=4.or. &
      size(gammas,1)/=4.or.size(gammas,2)/=4) &
      error stop "decompose_bhz_sigma: BHZ matrices must be 4x4"
    !
    ! Assemble the ordered basis and project with the Frobenius product.
    basis(:,:,1) = gamma0
    basis(:,:,2) = gamma5
    basis(:,:,3) = gammax
    basis(:,:,4) = gammay
    basis(:,:,5) = gammas
    residual = sigma
    do ibasis=1,5
      if(sum(abs(basis(:,:,ibasis))**2)==0d0) &
        error stop "decompose_bhz_sigma: zero BHZ basis matrix"
      coefficients(ibasis) = &
        sum(conjg(basis(:,:,ibasis))*sigma) &
        /sum(abs(basis(:,:,ibasis))**2)
      residual = residual-coefficients(ibasis)*basis(:,:,ibasis)
    enddo
    !
    ! Return the norm of components outside the requested basis.
    residual_norm = sqrt(sum(abs(residual)**2))
  end subroutine decompose_bhz_sigma

end module BHZ_BORN
