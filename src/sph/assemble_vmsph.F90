! VM-SPH: Based on Eq. (42)-(50), Okano et al. (2027).
! ALE formulation with linearized implicit advection.
! Advection of the velocity subscale is neglected.
! Dirichlet columns are eliminated and their contributions moved to RHS.
! Matsunaga et al., Eq. (30)-(31), adapted to wall particles only.
! The reference derivative is implicit in the assembled VMS system.

module mod_sph_assemble_vmsph

  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

  implicit none
  private
  public :: assemble_vmsph, vmsph_bordered_gauge
  logical, save, protected :: vmsph_bordered_gauge = .false.
  logical, save :: top_pressure_bc = .false., pressure_options_read = .false.
  real(8), parameter :: lambda_vms_wall = 1.d-1

contains

! ============================================================
! Assembly of the VM-SPH system
! ============================================================
subroutine assemble_vmsph(nst)

  use mpn_code
  use glb_ary
  use glb_scr

  implicit none

  integer, intent(in) :: nst
  integer :: i,n

  if (.not.ieee_is_finite(dt).or.dt.le.0.d0) then
    error stop 'VM-SPH: invalid time increment'
  endif

  call prepare_vmsph_stencil()

!$OMP parallel default(none) &
!$OMP shared(work_vmsph,rhs_vmsph,source_vmsph) &
!$OMP shared(mat_diag_vmsph,mat_coef_vmsph) &
!$OMP shared(mpn,n_particle,p,nst,rho,vel,ndim,ndof) &
!$OMP shared(fnu,tau_1,tau_2,gid) &
!$OMP private(i,n)
!$OMP do
  do i = 1,n_particle

    work_vmsph(:,i)         = 0.d0
    rhs_vmsph(:,i)          = 0.d0
    source_vmsph(:,i)       = 0.d0
    mat_diag_vmsph(:,:,i)   = 0.d0
    mat_coef_vmsph(:,:,:,i) = 0.d0

    gid(i) = i-1

    ! MPPDE-only particles: dummy identity rows
    if (mpn(i).lt.MPN_BOX) then

      do n = 1,ndof
        mat_diag_vmsph(n,n,i) = 1.d0
      enddo

      cycle

    endif

    ! Check material properties
    if (.not.ieee_is_finite(rho(i)).or. &
        .not.ieee_is_finite(fnu(i)).or. &
        rho(i).le.0.d0.or.fnu(i).lt.0.d0) then

      write(*,*) 'VM-SPH: invalid material properties'
      write(*,*) 'i,mpn   = ',i,mpn(i)
      write(*,*) 'rho,fnu = ',rho(i),fnu(i)
      error stop

    endif

    ! Check stabilization parameters
    if (.not.ieee_is_finite(tau_1(i)).or. &
        .not.ieee_is_finite(tau_2(i)).or. &
        tau_1(i).le.0.d0.or.tau_2(i).le.0.d0) then

      write(*,*) 'VM-SPH: invalid stabilization parameters'
      write(*,*) 'i,mpn      = ',i,mpn(i)
      write(*,*) 'tau_1,tau_2 = ',tau_1(i),tau_2(i)
      error stop

    endif

    call assemble_vmsph_particle(i)

    rhs_vmsph(:,i)    = work_vmsph(:,i)
    source_vmsph(:,i) = work_vmsph(:,i)

    ! Initial guess
    work_vmsph(1:ndim,i) = vel(1:ndim,i)

    if (nst.gt.1) then
      work_vmsph(ndof,i) = p(i)
    else
      work_vmsph(ndof,i) = 0.d0
    endif

  enddo
!$OMP end do
!$OMP end parallel

  ! Transfer prescribed DOFs to the RHS and retain identity rows.
  call eliminate_vmsph_dirichlet()

end subroutine assemble_vmsph


! ============================================================
! VMS-only stencil: original neighbors plus the donor stencil.
! The donor is the closest fluid particle with nonzero LS weight.
! All fluid rows use an unregularized LS operator.
! ============================================================
subroutine prepare_vmsph_stencil()
  use mpn_code
  use glb_ary
  use glb_scr
  use lssph_kernels, only: weight_ls
  implicit none
  integer :: i,j,k,iref,cap,nmax
  real(8) :: dist2,best,wij

  cap = 2*max_neighbor+1
  if (allocated(numt_vmsph)) then
    if (size(numt_vmsph).ne.n_particle.or.size(kpart_vmsph,1).ne.cap) then
      deallocate(numt_vmsph,kpart_vmsph,donor_vmsph)
    endif
  endif
  if (.not.allocated(numt_vmsph)) then
    allocate(numt_vmsph(n_particle),kpart_vmsph(cap,n_particle))
    allocate(donor_vmsph(n_particle))
  endif
  numt_vmsph = 0
  kpart_vmsph = 0
  donor_vmsph = 0

!$OMP parallel do default(none) &
!$OMP shared(n_particle,mpn,numt,kpart,numt_vmsph,kpart_vmsph,donor_vmsph) &
!$OMP shared(ndim,xyz_comp,xyz_phys) private(i,j,k,iref,dist2,best,wij)
  do i=1,n_particle
    if (mpn(i).lt.MPN_BOX) cycle
    best = huge(1.d0)
    iref = 0
    do j=1,numt(i)
      k = kpart(j,i)
      if (k.eq.i.or.mpn(k).lt.MPN_BOX) cycle
      call append_vmsph_neighbor(i,k)
      if (mpn(i).ne.MPN_BOX.or.mpn(k).ne.MPN_FLUID) cycle
      call weight_ls(xyz_comp(1:ndim,k)-xyz_comp(1:ndim,i),wij)
      if (wij.le.0.d0) cycle
      dist2 = sum((xyz_phys(1:ndim,k)-xyz_phys(1:ndim,i))**2)
      if (dist2.lt.best) then
        best = dist2
        iref = k
      endif
    enddo
    if (mpn(i).eq.MPN_BOX.and.lambda_vms_wall.gt.0.d0) then
      if (iref.eq.0) then
        write(*,*) 'VM-SPH: no fluid donor for wall particle',i
        error stop
      endif
      donor_vmsph(i) = iref
      call append_vmsph_neighbor(i,iref)
      do j=1,numt(iref)
        k = kpart(j,iref)
        if (k.eq.iref.or.mpn(k).lt.MPN_BOX) cycle
        call append_vmsph_neighbor(i,k)
      enddo
    endif
  enddo
!$OMP end parallel do

  nmax = max(1,maxval(numt_vmsph))
  ! Keep the original allocation if it already accommodates the stencil.
  if (size(mat_coef_vmsph,3).lt.nmax) then
    deallocate(mat_coef_vmsph)
    allocate(mat_coef_vmsph(ndof,ndof,nmax,n_particle))
  endif
end subroutine prepare_vmsph_stencil

subroutine append_vmsph_neighbor(i,k)
  use glb_ary, only: numt_vmsph,kpart_vmsph
  implicit none
  integer, intent(in) :: i,k
  integer :: j

  if (k.eq.i) return
  do j=1,numt_vmsph(i)
    if (kpart_vmsph(j,i).eq.k) return
  enddo
  if (numt_vmsph(i).ge.size(kpart_vmsph,1)) then
    error stop 'VM-SPH: extended stencil overflow'
  endif
  numt_vmsph(i)=numt_vmsph(i)+1
  kpart_vmsph(numt_vmsph(i),i)=k
end subroutine append_vmsph_neighbor

! ============================================================
! Corrected differential stencil in difference form:
! d_i = sum_j deriv_stencil(:,j)*(phi_j-phi_i).
! For a wall, add lambda*C_i*H^{-1}*d_ref (same unknown field).
! ============================================================
subroutine calc_vms_stencil(i,ls_op,deriv_stencil)
  use mpn_code
  use glb_ary
  use glb_scr
  use lssph_kernels, only: set_H_rs
  implicit none
  integer, intent(in) :: i
  real(8), intent(in) :: ls_op(n_basis,n_basis)
  real(8), intent(out) :: deriv_stencil(n_basis,numt_vmsph(i))
  real(8) :: ls_ref(n_basis,n_basis), H_rs(n_basis,n_basis)
  real(8) :: correction(n_basis,n_basis), deriv(n_basis)
  integer :: j,k,n,iref

  deriv_stencil=0.d0
  do j=1,numt(i)
    k=kpart(j,i)
    if (k.eq.i.or.mpn(k).lt.MPN_BOX) cycle
    call calc_vms_deriv(i,k,ls_op,deriv)
    call add_vms_stencil(i,k,deriv,deriv_stencil)
  enddo

  iref=donor_vmsph(i)
  if (iref.eq.0) return

  call calc_vms_ls_matrices(iref,ls_ref)
  call set_H_rs(H_rs)
  correction=0.d0
  ! do n=1,n_basis
  ! ! do n=ndim+1,n_basis
  !   correction(:,n)=lambda_vms_wall*ls_op(:,n)/H_rs(n,n)
  ! enddo

  do j=1,numt(iref)
    k=kpart(j,iref)
    if (k.eq.iref.or.mpn(k).lt.MPN_BOX) cycle
    call calc_vms_deriv(iref,k,ls_ref,deriv)
    deriv=matmul(correction,deriv)
    ! d_ref contains (phi_k-phi_ref), not (phi_k-phi_i).
    call add_vms_stencil(i,k,deriv,deriv_stencil)
    call add_vms_stencil(i,iref,-deriv,deriv_stencil)
  enddo
end subroutine calc_vms_stencil

subroutine add_vms_stencil(i,k,deriv,deriv_stencil)
  use glb_ary, only: numt_vmsph,kpart_vmsph
  use glb_scr, only: n_basis
  implicit none
  integer, intent(in) :: i,k
  real(8), intent(in) :: deriv(n_basis)
  real(8), intent(inout) :: deriv_stencil(n_basis,numt_vmsph(i))
  integer :: j

  ! Self contribution is reconstructed by the difference form.
  if (k.eq.i) return
  do j=1,numt_vmsph(i)
    if (kpart_vmsph(j,i).ne.k) cycle
    deriv_stencil(:,j)=deriv_stencil(:,j)+deriv
    return
  enddo
  error stop 'VM-SPH: missing extended stencil entry'
end subroutine add_vms_stencil


! ============================================================
! Assembly for each particle
! ============================================================
subroutine assemble_vmsph_particle(i)

  use glb_ary
  use glb_scr
  use mpn_code

  implicit none

  integer, intent(in) :: i

  real(8) :: ls_op(n_basis,n_basis)
  real(8) :: deriv_stencil(n_basis,numt_vmsph(i))

  call calc_vms_ls_matrices(i,ls_op)

  if (.not.all(ieee_is_finite(ls_op))) then

    write(*,*) 'VM-SPH: invalid LS operator'
    write(*,*) 'i,mpn = ',i,mpn(i)
    error stop

  endif

  call calc_vms_stencil(i,ls_op,deriv_stencil)

  if (.not.all(ieee_is_finite(deriv_stencil))) then
    error stop 'VM-SPH: invalid corrected derivative stencil'
  endif

  call assemble_vmsph_row(i,deriv_stencil)

  call assemble_vmsph_velocity_source(i,deriv_stencil)

  ! Check diagonal block
  if (.not.all(ieee_is_finite(mat_diag_vmsph(:,:,i)))) then

    write(*,*) 'VM-SPH: invalid diagonal block'
    write(*,*) 'i,mpn = ',i,mpn(i)
    error stop

  endif

  ! Check off-diagonal blocks
  if (.not.all(ieee_is_finite(mat_coef_vmsph(:,:,:,i)))) then

    write(*,*) 'VM-SPH: invalid off-diagonal block'
    write(*,*) 'i,mpn = ',i,mpn(i)
    error stop

  endif

  ! Check RHS
  if (.not.all(ieee_is_finite(work_vmsph(:,i)))) then

    write(*,*) 'VM-SPH: invalid RHS'
    write(*,*) 'i,mpn = ',i,mpn(i)
    error stop

  endif

end subroutine assemble_vmsph_particle


! ============================================================
! Assembly of the coefficient matrix
! ============================================================
subroutine assemble_vmsph_row(i,deriv_stencil)

  use mpn_code
  use glb_ary
  use glb_scr

  implicit none

  integer, intent(in) :: i
  real(8), intent(in) :: deriv_stencil(n_basis,numt_vmsph(i))

  integer :: j,k,n

  real(8) :: deriv(n_basis)
  real(8) :: grad(ndim),hess(ndim,ndim),lap

  real(8) :: alpha,beta,gamma,tau_rho
  real(8) :: block(ndof,ndof)

  real(8) :: vel_rel(ndim)
  real(8) :: grad_c(ndim,ndim)
  real(8) :: grad_c_term(ndim)
  real(8) :: adv,hess_c(ndim)

  ! Stabilization coefficients
  tau_rho = tau_1(i)*rho(i)

  alpha = 1.d0-tau_rho/dt
  beta  = alpha*dt*fnu(i)
  gamma = tau_2(i)*dt/rho(i)

  ! Relative advection velocity at time level n
  vel_rel = vel(1:ndim,i)-vel_ale(1:ndim,i)

  ! Spatial gradient of the relative advection velocity
  call calc_vms_grad_c(i,deriv_stencil,grad_c)

  if (.not.all(ieee_is_finite(vel_rel)).or. &
      .not.all(ieee_is_finite(grad_c))) then

    write(*,*) 'VM-SPH: invalid relative velocity'
    write(*,*) 'i,mpn = ',i,mpn(i)
    error stop

  endif

  ! Identity contribution
  do n = 1,ndim

    mat_diag_vmsph(n,n,i) = 1.d0

  enddo

  do j = 1,numt_vmsph(i)

    k = kpart_vmsph(j,i)

    if (k.eq.i.or.mpn(k).lt.MPN_BOX) cycle

    deriv = deriv_stencil(:,j)

    ! First-order derivatives
    grad = deriv(1:ndim)

    ! Laplacian
    lap = sum(deriv(ndim+1:2*ndim))

    ! Hessian
    hess = 0.d0

    do n = 1,ndim

      hess(n,n) = deriv(ndim+n)

    enddo

    hess(1,2) = deriv(2*ndim+1)
    hess(2,1) = hess(1,2)

    if (ndim.eq.3) then

      hess(2,3) = deriv(8)
      hess(3,2) = hess(2,3)

      hess(3,1) = deriv(9)
      hess(1,3) = hess(3,1)

    endif

    ! Linearized advection
    adv = dot_product(vel_rel,grad)

    ! Contribution of c dot grad(div(v))
    hess_c = matmul(hess,vel_rel)

    ! Contribution of grad(c):grad(v)^T
    grad_c_term = matmul(transpose(grad_c),grad)

    block = 0.d0

    ! --------------------------------------------------------
    ! Velocity - Velocity block
    ! --------------------------------------------------------
    block(1:ndim,1:ndim) = gamma*hess

    do n = 1,ndim

      block(n,n) = block(n,n) &
                 + beta*lap &
                 - dt*adv

    enddo

    ! --------------------------------------------------------
    ! Velocity - Pressure block
    ! --------------------------------------------------------
    block(1:ndim,ndof) = -dt/rho(i)*grad

    ! --------------------------------------------------------
    ! Pressure - Velocity block
    ! --------------------------------------------------------
    block(ndof,1:ndim) = -alpha*grad &
                       + tau_rho*(hess_c+grad_c_term)
    ! block(ndof,1:ndim) = -grad &
    !                     + tau_rho*(hess_c+grad_c_term)

    ! --------------------------------------------------------
    ! Pressure - Pressure block
    ! --------------------------------------------------------
    block(ndof,ndof) = tau_1(i)*lap

    ! Store actual signed matrix entries
    mat_diag_vmsph(:,:,i) = &
        mat_diag_vmsph(:,:,i)+block

    mat_coef_vmsph(:,:,j,i) = -block

  enddo

end subroutine assemble_vmsph_row


! ============================================================
! Assembly of the RHS
! ============================================================
subroutine assemble_vmsph_velocity_source(i,deriv_stencil)

  use mpn_code
  use glb_ary
  use glb_scr

  implicit none

  integer, intent(in) :: i
  real(8), intent(in) :: deriv_stencil(n_basis,numt_vmsph(i))

  integer :: j,k

  real(8) :: qi(ndim),qk(ndim),dq(ndim)
  real(8) :: deriv(n_basis)

  real(8) :: lap,lap_q(ndim),div_q
  real(8) :: tau_rho

  tau_rho = tau_1(i)*rho(i)

  ! q = v^n + dt*f^n
  qi = vel(1:ndim,i)

  ! if (mpn(i).eq.MPN_FLUID) then

    qi = qi+dt*acc_body(1:ndim,i)

  ! endif

  lap_q = 0.d0
  div_q = 0.d0

  do j = 1,numt_vmsph(i)

    k = kpart_vmsph(j,i)

    if (k.eq.i.or.mpn(k).lt.MPN_BOX) cycle

    deriv = deriv_stencil(:,j)

    qk = vel(1:ndim,k)

    ! if (mpn(k).eq.MPN_FLUID) then

    qk = qk+dt*acc_body(1:ndim,k)

    ! endif

    dq = qk-qi

    lap = sum(deriv(ndim+1:2*ndim))

    lap_q = lap_q+lap*dq

    div_q = div_q+dot_product(deriv(1:ndim),dq)

  enddo

  ! Momentum equation
  work_vmsph(1:ndim,i) = qi &
                       + tau_rho*fnu(i)*lap_q

  ! Stabilized continuity equation
  work_vmsph(ndof,i) = -tau_rho/dt*div_q

end subroutine assemble_vmsph_velocity_source


! ============================================================
! Gradient of relative advection velocity
!
! grad_c(a,b) = dc_a/dx_b
! ============================================================
subroutine calc_vms_grad_c(i,deriv_stencil,grad_c)

  use mpn_code
  use glb_ary
  use glb_scr

  implicit none

  integer, intent(in) :: i
  real(8), intent(in) :: deriv_stencil(n_basis,numt_vmsph(i))
  real(8), intent(out) :: grad_c(ndim,ndim)

  integer :: j,k,n

  real(8) :: ci(ndim),ck(ndim),dc(ndim)
  real(8) :: deriv(n_basis)

  ci = vel(1:ndim,i)-vel_ale(1:ndim,i)

  grad_c = 0.d0

  do j = 1,numt_vmsph(i)

    k = kpart_vmsph(j,i)

    if (k.eq.i.or.mpn(k).lt.MPN_BOX) cycle

    ck = vel(1:ndim,k)-vel_ale(1:ndim,k)

    dc = ck-ci

    deriv = deriv_stencil(:,j)

    do n = 1,ndim

      grad_c(n,:) = grad_c(n,:)+dc(n)*deriv(1:ndim)

    enddo

  enddo

end subroutine calc_vms_grad_c


! ============================================================
! Construction of LS operator
! ============================================================
subroutine calc_vms_ls_matrices(i,ls_op)

  use mpn_code
  use glb_ary
  use glb_scr
  use lssph_kernels
  use matmul_module
  use inverse_module, only: matrix_solve_right

  implicit none

  integer, intent(in) :: i
  real(8), intent(out) :: ls_op(n_basis,n_basis)

  integer :: j,k,info

  real(8) :: vecp(n_basis)
  real(8) :: basis_outer(n_basis,n_basis)
  real(8) :: coef

  real(8) :: matM(n_basis,n_basis)
  real(8) :: H_rs(n_basis,n_basis)

  matM  = 0.d0
  ls_op = 0.d0

  call set_H_rs(H_rs)

  do j = 1,numt(i)

    k = kpart(j,i)

    if (k.eq.i.or.mpn(k).lt.MPN_BOX) cycle

    call calc_vms_basis(i,k,vecp,coef)

    call tensor_product(vecp,vecp,basis_outer)

    matM = matM+coef*basis_outer

  enddo

  ! Regularization is restricted to wall particles, with the same
  ! lambda used in calc_vms_stencil for the donor derivative correction.
  if (mpn(i).eq.MPN_BOX) then
    do j=1,n_basis
    ! do j=ndim+1,n_basis
      matM(j,j)=matM(j,j)+lambda_vms_wall
    enddo
  endif

  if (.not.all(ieee_is_finite(matM))) error stop 'VM-SPH: invalid LS moment matrix'
  call matrix_solve_right(n_basis,matM,H_rs,ls_op,info)
  if (info.ne.0.or..not.all(ieee_is_finite(ls_op))) then
    write(*,*) 'VM-SPH: LS solve failed, i,mpn,info=',i,mpn(i),info
    error stop
  endif

end subroutine calc_vms_ls_matrices


! ============================================================
! LS differential coefficients
! ============================================================
subroutine calc_vms_deriv(i,k,ls_op,deriv)

  use glb_scr
  use matmul_module

  implicit none

  integer, intent(in) :: i,k

  real(8), intent(in) :: ls_op(n_basis,n_basis)
  real(8), intent(out) :: deriv(n_basis)

  real(8) :: vecp(n_basis),coef

  call calc_vms_basis(i,k,vecp,coef)

  call matvec_mul(ls_op,vecp,deriv)

  deriv = coef*deriv

end subroutine calc_vms_deriv


! ============================================================
! LS basis and weight
! ============================================================
subroutine calc_vms_basis(i,k,vecp,coef)

  use mpn_code
  use glb_ary
  use glb_scr
  use lssph_kernels

  implicit none

  integer, intent(in) :: i,k

  real(8), intent(out) :: vecp(n_basis),coef

  real(8) :: dxyz_phys(ndim)
  real(8) :: dxyz_comp(ndim)
  real(8) :: wij

  if (.not.ieee_is_finite(rho(k)).or. &
      rho(k).le.0.d0) then

    error stop 'VM-SPH: invalid neighbor density'

  endif

  dxyz_phys = xyz_phys(1:ndim,k)-xyz_phys(1:ndim,i)

  dxyz_comp = xyz_comp(1:ndim,k)-xyz_comp(1:ndim,i)

  call weight_ls(dxyz_comp,wij)

  ! No wall-weight correction
  coef = fmass(k)/rho(k)*wij

  call set_vecp_LS(dxyz_phys,vecp)

end subroutine calc_vms_basis


! ============================================================
! Eliminate prescribed columns and impose identity rows.
! A_ff*x_f = b_f - A_fb*x_b.
! Keep the full particle/block storage used by the solver.
! ============================================================
subroutine eliminate_vmsph_dirichlet()

  use glb_ary
  use glb_scr
  use mpn_code
  use mod_petsc_solver, only: read_boolean_option

  implicit none

  logical, allocatable :: is_dirichlet(:,:)
  real(8), allocatable :: bc_value(:,:)
  integer :: i,j,k,n,n_pressure_bc

  if (.not.pressure_options_read) then
    call read_boolean_option('-vmsph_top_pressure_bc',.false.,top_pressure_bc)
    pressure_options_read=.true.
  endif

  allocate(is_dirichlet(ndof,n_particle))
  allocate(bc_value(ndof,n_particle))

  is_dirichlet = .false.
  bc_value = 0.d0
  n_pressure_bc = 0

  ! Define physical Dirichlet conditions before applying the pressure gauge.
  do i = 1,n_particle
    if (mpn(i).lt.MPN_BOX) then
      is_dirichlet(:,i) = .true.
      cycle
    endif

    if (mpn(i).ne.MPN_FLUID) then
      is_dirichlet(1:ndim,i) = .true.
      bc_value(1:ndim,i) = vel(1:ndim,i)
    endif

    ! Optional hydrostatic test only: prescribed pressure at the top.
    if (top_pressure_bc.and.xyz_comp(2,i).gt.100.d0-1.d-2*dx) then
      is_dirichlet(ndof,i) = .true.
      bc_value(ndof,i) = 0.d0
      n_pressure_bc = n_pressure_bc+1
    endif
  enddo

  ! Each thread modifies only the block row belonging to particle i.
!$OMP parallel do default(none) &
!$OMP shared(n_particle,ndof,numt_vmsph,kpart_vmsph) &
!$OMP shared(mat_diag_vmsph,mat_coef_vmsph) &
!$OMP shared(rhs_vmsph,source_vmsph,work_vmsph) &
!$OMP shared(is_dirichlet,bc_value) &
!$OMP private(i,j,k,n)
  do i = 1,n_particle

    ! Eliminate prescribed columns in the diagonal block.
    do n = 1,ndof
      if (.not.is_dirichlet(n,i)) cycle
      rhs_vmsph(:,i) = rhs_vmsph(:,i) &
                     - mat_diag_vmsph(:,n,i)*bc_value(n,i)
      mat_diag_vmsph(:,n,i) = 0.d0
    enddo

    ! Eliminate prescribed columns in the extended neighbor stencil.
    do j = 1,numt_vmsph(i)
      k = kpart_vmsph(j,i)
      do n = 1,ndof
        if (.not.is_dirichlet(n,k)) cycle
        rhs_vmsph(:,i) = rhs_vmsph(:,i) &
                       - mat_coef_vmsph(:,n,j,i)*bc_value(n,k)
        mat_coef_vmsph(:,n,j,i) = 0.d0
      enddo
    enddo

    ! Restore identity rows and set the initial guess at prescribed DOFs.
    do n = 1,ndof
      if (.not.is_dirichlet(n,i)) cycle
      mat_diag_vmsph(n,:,i) = 0.d0
      mat_coef_vmsph(n,:,:,i) = 0.d0
      mat_diag_vmsph(n,n,i) = 1.d0
      rhs_vmsph(n,i) = bc_value(n,i)
      work_vmsph(n,i) = bc_value(n,i)
    enddo

    source_vmsph(:,i) = rhs_vmsph(:,i)

  enddo
!$OMP end parallel do

  deallocate(is_dirichlet,bc_value)

  vmsph_bordered_gauge=(n_pressure_bc==0)
end subroutine eliminate_vmsph_dirichlet

end module mod_sph_assemble_vmsph
