! VM-SPH linear solvers. Physical BCs and any temporary pressure reference
! are assembled before solve; the original equations are verified after gauge removal.
module mod_sph_solve_vmsph
  use glb_ary
  use glb_scr
  use mod_petsc_solver, only: petsc_particle_solver, select_solver, &
       solve_particle_system, destroy_particle_solver
  use mod_sph_assemble_vmsph, only: vmsph_bordered_gauge
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  ! .true.: left Block Jacobi (K*A); .false.: original right (A*K).
  ! logical, parameter :: vmsph_left_precond = .true.
  logical, parameter :: vmsph_left_precond = .false.
  type(petsc_particle_solver), save :: vmsph_petsc
  character(len=16), save :: vmsph_backend = ""
  public :: solve_vmsph, byeqax_vmsph, finalize_vmsph_solver
contains
subroutine solve_vmsph(nst)

  use glb_ary
  use mpn_code
  use mod_bicg_opts, only: bicg_eps
  use mod_sph_output, only: make_vtk_binary, make_vtk_binary_glb

  implicit none

  integer,intent(in) :: nst
  integer :: iter,flg_stop,i
  real(8) :: solve_rtol,solve_atol,eta

  if (vmsph_backend == '') call select_solver('vmsph_',vmsph_backend)
  if (vmsph_backend == 'own') then
    if (vmsph_bordered_gauge) error stop 'Bordered VM-SPH requires PETSc'
    call solve_vmsph_own(nst)
    solve_rtol=bicg_eps
    solve_atol=0.d0
  else
    sol_vmsph(:,1:n_particle) = work_vmsph(:,1:n_particle)
    if (vmsph_bordered_gauge) then
      call solve_particle_system(vmsph_petsc,'vmsph_',nst,numt_vmsph, &
           kpart_vmsph,sol_vmsph(:,1:n_particle),rhs_vmsph(:,1:n_particle), &
           iter,num_iter,diag_block=mat_diag_vmsph(:,:,1:n_particle), &
           off_block=mat_coef_vmsph(:,:,:,1:n_particle), &
           rtol_used=solve_rtol,atol_used=solve_atol, &
           border_mask=mpn(1:n_particle)>=MPN_BOX,border_eta=eta)
    else
      call solve_particle_system(vmsph_petsc,'vmsph_',nst,numt_vmsph, &
           kpart_vmsph,sol_vmsph(:,1:n_particle),rhs_vmsph(:,1:n_particle), &
           iter,num_iter,diag_block=mat_diag_vmsph(:,:,1:n_particle), &
           off_block=mat_coef_vmsph(:,:,:,1:n_particle), &
           rtol_used=solve_rtol,atol_used=solve_atol)
    endif
    if (iter /= 0) error stop 'VM-SPH PETSc solve failed'
    if (vmsph_bordered_gauge) call verify_vmsph_bordered(nst,eta,solve_rtol,solve_atol)
  endif
  work_vmsph(:,1:n_particle) = sol_vmsph(:,1:n_particle)

  ! ======================================================
  ! Update velocity and pressure
  ! ======================================================
  flg_stop = 0

!$OMP parallel do default(none) &
!$OMP shared(n_particle,ndim,ndof,mpn,vel,p,sol_vmsph) &
!$OMP reduction(max:flg_stop) &
!$OMP private(i)
  do i = 1,n_particle

    if (mpn(i).lt.MPN_BOX) cycle

    ! Update fluid velocity
    if (mpn(i).eq.MPN_FLUID) then
      vel(1:ndim,i) = sol_vmsph(1:ndim,i)
    endif

    ! Update fluid and wall pressure
    p(i) = sol_vmsph(ndof,i)

    ! Check NaN and Inf
    if (.not.all(ieee_is_finite(vel(1:ndim,i))).or. &
        .not.ieee_is_finite(p(i))) then

      flg_stop = 1

    endif

  enddo
!$OMP end parallel do

  ! ======================================================
  ! Output abnormal results
  ! ======================================================
  if (flg_stop.eq.1) then

    call make_vtk_binary(nst+output_interval)
    call make_vtk_binary_glb(nst+output_interval)

    stop

  endif

end subroutine solve_vmsph

! Verify the augmented system independently using the particle operator.
! A nonzero eta changes the original equations; report it explicitly.
subroutine verify_vmsph_bordered(nst,eta,rtol,atol)
  use mpn_code, only: MPN_BOX
  integer, intent(in) :: nst
  real(8), intent(in) :: eta,rtol,atol
  real(8) :: rn,bn,limit,original_rn,mean_p,correction_norm
  integer :: i,na
  na=count(mpn(1:n_particle)>=MPN_BOX)
  if (na==0) error stop 'VM-SPH: no active pressure DOFs'
  call byeqax_vmsph(sol_vmsph(:,1:n_particle),cgr_vmsph(:,1:n_particle))
  cgr_vmsph(:,1:n_particle)=rhs_vmsph(:,1:n_particle)-cgr_vmsph(:,1:n_particle)
  original_rn=norm2(reshape(cgr_vmsph(:,1:n_particle),[ndof*n_particle]))
  do i=1,n_particle
    if (mpn(i)>=MPN_BOX) cgr_vmsph(ndof,i)=cgr_vmsph(ndof,i)-eta
  enddo
  mean_p=sum(sol_vmsph(ndof,1:n_particle),mask=mpn(1:n_particle)>=MPN_BOX)/dble(na)
  rn=sqrt(bprod_vmsph(cgr_vmsph(:,1:n_particle),cgr_vmsph(:,1:n_particle))+mean_p**2)
  bn=sqrt(bprod_vmsph(rhs_vmsph(:,1:n_particle),rhs_vmsph(:,1:n_particle)))
  limit=max(atol,rtol*bn)
  correction_norm=abs(eta)*sqrt(dble(na))
  write(*,'(A,I0,6(A,ES14.6))') 'VM-SPH bordered gauge: nst=',nst, &
       ' eta=',eta,' mean p=',mean_p,' augmented residual=',rn, &
       ' original residual=',original_rn,' correction norm=',correction_norm,' target=',limit
  if (.not.all(ieee_is_finite([rn,bn,eta,original_rn,mean_p])).or.rn>limit) &
       error stop 'VM-SPH: bordered system residual failed'
  if (original_rn>limit) write(*,*) 'VM-SPH WARNING: original equations require compatibility correction'
end subroutine verify_vmsph_bordered

subroutine finalize_vmsph_solver()
  call destroy_particle_solver(vmsph_petsc)
end subroutine finalize_vmsph_solver

subroutine solve_vmsph_own(nst)
  use mod_bicg_opts, only: bicg_eps,bicg_mloop
  implicit none
  integer, intent(in) :: nst
  integer :: iter,i,n,info,ipiv(ndof),bad,i_restart,total_iter
  integer, parameter :: max_restart=5
  real(8) :: a(ndof,ndof),inv(ndof,ndof)
  external :: dgetrf,dgetrs
  ! ======================================================
  ! Block Jacobi preconditioner
  ! ======================================================
  bad = 0

!$OMP parallel do default(none) &
!$OMP shared(ndof,n_particle,mat_diag_vmsph,hii_vmsph) &
!$OMP private(i,n,a,inv,ipiv,info) reduction(max:bad)
  do i = 1,n_particle

    a = mat_diag_vmsph(:,:,i)

    inv = 0.d0

    do n = 1,ndof
      inv(n,n) = 1.d0
    enddo

    if (.not.all(ieee_is_finite(a))) then
      bad = 1
      cycle
    endif

    call dgetrf(ndof,ndof,a,ndof,ipiv,info)

    if (info.ne.0) then
      bad = 1
      cycle
    endif

    call dgetrs('N',ndof,ndof,a,ndof,ipiv,inv,ndof,info)

    if (info.ne.0.or..not.all(ieee_is_finite(inv))) then
      bad = 1
      cycle
    endif

    hii_vmsph(:,:,i) = inv

  enddo
!$OMP end parallel do

  if (bad.ne.0) then
    error stop 'VM-SPH: Block Jacobi failed'
  endif

  ! ======================================================
  ! Initial guess
  ! ======================================================
  sol_vmsph(:,1:n_particle) = work_vmsph(:,1:n_particle)

  total_iter = 0

  ! ======================================================
  ! BiCGSTAB with restart
  ! ======================================================
  do i_restart = 0,max_restart

    num_iter = 0
    if (vmsph_left_precond) then
      call bicg_left_vmsph(bicg_eps,bicg_mloop,iter, &
           cgr_vmsph,cgr0_vmsph,cgp_vmsph, &
           cgv_vmsph,cgt_vmsph,cgpd_vmsph, &
           cgs_vmsph,cgsd_vmsph)
    else
      call bicg_solv_vmsph(bicg_eps,bicg_mloop,iter, &
         cgr_vmsph,cgr0_vmsph,cgp_vmsph, &
         cgv_vmsph,cgt_vmsph,cgpd_vmsph, &
         cgs_vmsph,cgsd_vmsph)
    endif

    total_iter = total_iter+num_iter

    if (iter.eq.0) exit

    if (.not.all(ieee_is_finite(sol_vmsph(:,1:n_particle)))) then
      error stop 'VM-SPH: nonfinite solution'
    endif

    if (i_restart.lt.max_restart) then

      write(*,*) 'VM-SPH: restart, attempt, iter, num_iter=', &
                  i_restart+1,iter,num_iter

    endif

  enddo

  num_iter = total_iter

  ! ======================================================
  ! Check convergence
  ! ======================================================
  if (iter.ne.0) then

    write(*,*) 'VM-SPH: solver failed, nst,iter,num_iter=', &
                nst,iter,num_iter

    error stop

  endif

  if (.not.all(ieee_is_finite(sol_vmsph(:,1:n_particle)))) then
    error stop 'VM-SPH: nonfinite solution'
  endif



end subroutine solve_vmsph_own

subroutine bicg_solv_vmsph(eps,mloop,iter,r,r0,pvec,v,t,pd,s,sd)
  implicit none
  real(8), intent(in) :: eps
  integer, intent(in) :: mloop
  integer, intent(out) :: iter
  real(8), intent(out) :: r(ndof,n_particle),r0(ndof,n_particle),pvec(ndof,n_particle)
  real(8), intent(out) :: v(ndof,n_particle),t(ndof,n_particle),pd(ndof,n_particle)
  real(8), intent(out) :: s(ndof,n_particle),sd(ndof,n_particle)
  real(8) :: alph,beta,omeg,rhoo,rhon,denom,ts,tt,bnorm,err,threshold
  integer :: loop

  rhoo=1.d0; alph=1.d0; omeg=1.d0
  pvec=0.d0; v=0.d0
  call byeqax_vmsph(sol_vmsph(:,1:n_particle),r)
  r=rhs_vmsph(:,1:n_particle)-r
  r0=r
  bnorm=sqrt(bprod_vmsph(rhs_vmsph(:,1:n_particle),rhs_vmsph(:,1:n_particle)))
  threshold=eps
  if (bnorm>0.d0) threshold=eps*bnorm
  iter=-6
  if (.not.ieee_is_finite(bnorm)) return
  if (sqrt(bprod_vmsph(r,r))<=threshold) then
    iter=0
    return
  endif
  do loop=1,mloop
    num_iter=loop
    rhon=bprod_vmsph(r0,r)
    iter=-1
    if (.not.valid_denom(rhon)) return
    if (loop==1) then
      pvec=r
    else
      beta=(rhon/rhoo)*(alph/omeg)
      pvec=r+beta*(pvec-omeg*v)
    endif
    call bic_decomp_vmsph(pvec,pd)
    call byeqax_vmsph(pd,v)
    denom=bprod_vmsph(r0,v)
    iter=-2
    if (.not.valid_denom(denom)) return
    alph=rhon/denom
    s=r-alph*v
    ! Early convergence avoids 0/0 in omega for an exact intermediate solution.
    if (sqrt(bprod_vmsph(s,s))<=threshold) then
      sol_vmsph(:,1:n_particle)=sol_vmsph(:,1:n_particle)+alph*pd
      iter=0
      exit
    endif
    call bic_decomp_vmsph(s,sd)
    call byeqax_vmsph(sd,t)
    ts=bprod_vmsph(t,s)
    tt=bprod_vmsph(t,t)
    iter=-3
    if (.not.valid_denom(tt)) return
    omeg=ts/tt
    iter=-4
    if (.not.valid_denom(omeg)) return
    sol_vmsph(:,1:n_particle)=sol_vmsph(:,1:n_particle)+alph*pd+omeg*sd
    r=s-omeg*t
    rhoo=rhon
    err=sqrt(bprod_vmsph(r,r))
    iter=-6
    if(mod(loop,10).eq.0)write(*,*) 'loop is',loop, 'error',err

    if (.not.ieee_is_finite(err)) return
    if (err<=threshold) then
      iter=0
      exit
    endif
    iter=loop

  enddo
  ! Confirm convergence with the true residual, not just the recurrence.
  if (iter==0) then
    call byeqax_vmsph(sol_vmsph(:,1:n_particle),r)
    r=rhs_vmsph(:,1:n_particle)-r
    err=sqrt(bprod_vmsph(r,r))
    if (.not.ieee_is_finite(err) .or. err>threshold) iter=-7
  endif

end subroutine bicg_solv_vmsph

! Left-preconditioned BiCGSTAB: K*A*x = K*b.
! r,r0,pvec,v,t,s are in the preconditioned residual space.
! pd,sd hold the UNPRECONDITIONED A*pvec and A*s, respectively.
! raw_r tracks b-A*x; convergence is confirmed by a fresh matvec.
subroutine bicg_left_vmsph(eps,mloop,iter,r,r0,pvec,v,t,pd,s,sd)
  implicit none
  real(8), intent(in) :: eps
  integer, intent(in) :: mloop
  integer, intent(out) :: iter
  real(8), intent(out) :: r(ndof,n_particle),r0(ndof,n_particle),pvec(ndof,n_particle)
  real(8), intent(out) :: v(ndof,n_particle),t(ndof,n_particle),pd(ndof,n_particle)
  real(8), intent(out) :: s(ndof,n_particle),sd(ndof,n_particle)
  real(8), allocatable :: raw_r(:,:)
  real(8) :: alph,beta,omeg,rhoo,rhon,denom,ts,tt,bnorm,err,threshold
  real(8) :: err_left
  integer :: loop

  allocate(raw_r(ndof,n_particle))
  rhoo=1.d0; alph=1.d0; omeg=1.d0
  pvec=0.d0; v=0.d0
  call byeqax_vmsph(sol_vmsph(:,1:n_particle),raw_r)
  raw_r=rhs_vmsph(:,1:n_particle)-raw_r
  bnorm=sqrt(bprod_vmsph(rhs_vmsph(:,1:n_particle),rhs_vmsph(:,1:n_particle)))
  threshold=eps
  if (bnorm>0.d0) threshold=eps*bnorm
  iter=-6
  if (.not.ieee_is_finite(bnorm)) return
  err=sqrt(bprod_vmsph(raw_r,raw_r))
  if (.not.ieee_is_finite(err)) return
  if (err<=threshold) then
    iter=0
    return
  endif
  call bic_decomp_vmsph(raw_r,r)
  r0=r

  do loop=1,mloop
    num_iter=loop
    rhon=bprod_vmsph(r0,r)
    iter=-1
    if (.not.valid_denom(rhon)) return
    if (loop==1) then
      pvec=r
    else
      beta=(rhon/rhoo)*(alph/omeg)
      pvec=r+beta*(pvec-omeg*v)
    endif

    ! v = K*A*pvec (not A*K*pvec).
    call byeqax_vmsph(pvec,pd)
    call bic_decomp_vmsph(pd,v)
    denom=bprod_vmsph(r0,v)
    iter=-2
    if (.not.valid_denom(denom)) return
    alph=rhon/denom
    s=r-alph*v

    ! Intermediate physical residual: b-A*(x+alpha*pvec).
    raw_r=raw_r-alph*pd
    err=sqrt(bprod_vmsph(raw_r,raw_r))
    iter=-6
    if (.not.ieee_is_finite(err)) return
    if (err<=threshold) then
      sol_vmsph(:,1:n_particle)=sol_vmsph(:,1:n_particle)+alph*pvec
      iter=0
      exit
    endif

    ! t = K*A*s; update x directly in the original unknown space.
    call byeqax_vmsph(s,sd)
    call bic_decomp_vmsph(sd,t)
    ts=bprod_vmsph(t,s)
    tt=bprod_vmsph(t,t)
    iter=-3
    if (.not.valid_denom(tt)) return
    omeg=ts/tt
    iter=-4
    if (.not.valid_denom(omeg)) return
    sol_vmsph(:,1:n_particle)=sol_vmsph(:,1:n_particle)+alph*pvec+omeg*s
    r=s-omeg*t
    raw_r=raw_r-omeg*sd
    rhoo=rhon
    err=sqrt(bprod_vmsph(raw_r,raw_r))
    err_left=sqrt(bprod_vmsph(r,r))
    iter=-6
    if(mod(loop,10).eq.0)write(*,*) 'left loop',loop, &
         'raw error',err,'preconditioned error',err_left
    if (.not.ieee_is_finite(err).or..not.ieee_is_finite(err_left)) return
    if (err<=threshold) then
      iter=0
      exit
    endif
    iter=loop
  enddo

  ! Same true-residual acceptance criterion as the right-preconditioned solver.
  if (iter==0) then
    call byeqax_vmsph(sol_vmsph(:,1:n_particle),raw_r)
    raw_r=rhs_vmsph(:,1:n_particle)-raw_r
    err=sqrt(bprod_vmsph(raw_r,raw_r))
    if (.not.ieee_is_finite(err).or.err>threshold) iter=-7
  endif
end subroutine bicg_left_vmsph

subroutine bic_decomp_vmsph(z,zd)
  implicit none
  real(8), intent(in) :: z(ndof,n_particle)
  real(8), intent(out) :: zd(ndof,n_particle)
  integer :: i
!$OMP parallel do default(none) shared(n_particle,hii_vmsph,z,zd) private(i)
  do i=1,n_particle
    zd(:,i)=matmul(hii_vmsph(:,:,i),z(:,i))
  enddo
!$OMP end parallel do
end subroutine bic_decomp_vmsph

subroutine byeqax_vmsph(x,y)
  implicit none
  real(8), intent(in) :: x(ndof,n_particle)
  real(8), intent(out) :: y(ndof,n_particle)
  integer :: i,j,k
!$OMP parallel do default(none) &
!$OMP shared(n_particle,numt_vmsph,kpart_vmsph,mat_diag_vmsph,mat_coef_vmsph,x,y) private(i,j,k)
  do i=1,n_particle
    y(:,i)=matmul(mat_diag_vmsph(:,:,i),x(:,i))
    do j=1,numt_vmsph(i)
      k=kpart_vmsph(j,i)
      y(:,i)=y(:,i)+matmul(mat_coef_vmsph(:,:,j,i),x(:,k))
    enddo
  enddo
!$OMP end parallel do
end subroutine byeqax_vmsph

real(8) function bprod_vmsph(x,y) result(sumloc)
  implicit none
  real(8), intent(in) :: x(ndof,n_particle),y(ndof,n_particle)
  integer :: i
  sumloc=0.d0
!$OMP parallel do default(none) shared(n_particle,x,y) private(i) reduction(+:sumloc)
  do i=1,n_particle
    sumloc=sumloc+dot_product(x(:,i),y(:,i))
  enddo
!$OMP end parallel do
end function bprod_vmsph

logical function valid_denom(a)
  implicit none
  real(8), intent(in) :: a
  valid_denom=ieee_is_finite(a).and.abs(a)>1.d-250
end function valid_denom
end module mod_sph_solve_vmsph
