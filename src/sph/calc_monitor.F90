! モニター関数の評価と平滑化
module mod_sph_monitor
  implicit none
  private
  public :: calc_monitor
contains

subroutine calc_monitor(nst)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer,intent(in) :: nst

  integer :: i, iter, n, j
  integer :: ist, ien

  integer :: n_sm=0

  real(8) :: period
  real(8) :: max_val
  real(8) :: L_ref

  integer :: ios
  namelist/monitor_type/moving_monitor,period

  n_sm = nint(monitor_max)
  n_sm = 3

! ==========================================================
! モニター関数の設定
! ==========================================================

moving_monitor = .false.

rewind(rf1); read(rf1,nml=monitor_type,iostat=ios)
if(ios /= 0)then ; write(*,*) 'Error reading namelist /monitor_type/'; stop; endif

! ==========================================================
! モニター関数
! ==========================================================

!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn) &
!$OMP shared(monitor,matJ,nst) &
!$OMP shared(moving_monitor,period) &
!$OMP shared(spacing_eq_ratio,hessian_norm,ndim) &
!$OMP private(i,n)
!$OMP do
  do i = 1,n_particle

    monitor(i) = 1.d0
    matJ(:,:,i) = 0.d0
    do n = 1,ndim
      matJ(n,n,i) = 1.d0
    enddo
    if(mpn(i).ne.MPN_FLUID) cycle
    call calc_vel_ref(i)
    if(.not.moving_monitor)then
      call calc_monitor_particle(i,nst)
    else
      call set_moving_monitor(i,period,nst)
    endif
  enddo
!$OMP end do
!$OMP end parallel
if(.not.moving_monitor)then
  if(CAVITY) L_ref = 100.d0
  if(B_STEP) L_ref = 100.d0
  if(KARMAN) L_ref = 10.d0
!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn,L_ref,alpha_mppde) &
!$OMP shared(monitor,matJ,nst) &
!$OMP shared(hessian_norm,spacing_eq_ratio,dx) &
!$OMP private(i,n)
!$OMP do
  do i = 1,n_particle
    if(mpn(i).ne.MPN_FLUID) cycle
    monitor(i) = dsqrt(1.d0+(100.d0*(spacing_eq_ratio(i)*dx/L_ref)**0.5*hessian_norm(i))**2)
    alpha_mppde(i) = 100.d0*(spacing_eq_ratio(i)*dx/L_ref)**0.5
  enddo
!$OMP end do
!$OMP end parallel
endif

  if(.not.moving_monitor)then
! ==========================================================
! 壁面粒子のモニター値を設定
! ==========================================================
!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn,nst) &
!$OMP shared(flux,monitor) &
!$OMP shared(monitor_tmp) &
!$OMP private(i)
!$OMP do
  do i = 1,n_particle
    if(mpn(i).ne.MPN_FLUID)then
      call smooth_monitor(i,0)
      monitor(i) = monitor_tmp(i)
    endif
  enddo
!$OMP end do
!$OMP end parallel

! ==========================================================
! モニター値の平滑化
! ==========================================================
if(n_sm.gt.0)then
do n = 1,n_sm

!$OMP parallel default(none) &
!$OMP shared(n_particle) &
!$OMP private(i)
!$OMP do
  do i = 1,n_particle

    call smooth_monitor(i,1)

  enddo
!$OMP end do
!$OMP end parallel

!$OMP parallel default(none) &
!$OMP shared(n_particle,monitor,monitor_tmp,monitor_max) &
!$OMP private(i)
!$OMP do
    do i = 1,n_particle
      monitor(i) = monitor_tmp(i)
    enddo
!$OMP end do
!$OMP end parallel

enddo
endif
endif

!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn,nst) &
!$OMP shared(monitor,monitor_max) &
!$OMP private(i)
!$OMP do
do i = 1,n_particle
    monitor(i) = min(monitor_max, max(1.d0, monitor(i)))
enddo
!$OMP end do
!$OMP end parallel

end subroutine calc_monitor

subroutine calc_vel_ref(i)
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none
  integer, intent(in) :: i
  integer :: j, k
  real(8),parameter :: eps_gio_v = 1.d-6
  real(8) :: vref_tmp
  real(8) :: vref_max

  vref_max = norm2(vel(1:ndim,i))
  do j = 1,numt(i)
    k = kpart(j,i)
    vref_tmp = norm2(vel(1:ndim,k))
    if(vref_tmp.gt.vref_max)then
      vref_max = vref_tmp
    endif
  enddo

  vel_ref(i) = max(vref_max,eps_gio_v)

  return
end subroutine calc_vel_ref

subroutine calc_monitor_particle(i,nst)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: i, nst

  integer :: j, k
  integer :: n, m
  integer :: ns, ne
  integer :: n_basis_vec
  integer :: bc_v_k

  real(8) :: wij, vol_k, coef, dist_phys, dot
  real(8) :: dxyz_phys   (ndim)
  real(8) :: dxyz_comp(ndim)
  real(8) :: xyz_i_comp(ndim), xyz_i_phys(ndim)
  real(8) :: vel_i(ndim), vel_k(ndim), dvel(ndim)
  real(8) :: normal(ndim)

  real(8) :: vecp(n_basis)
  real(8) :: vecq(n_basis)

  real(8) :: H_rs  (n_basis,n_basis)
  real(8) :: H_rs_vec(n_basis*ndim,n_basis*ndim)

  real(8) :: matM   (n_basis*ndim,n_basis*ndim)

  real(8) :: ppT(n_basis,n_basis)
  real(8) :: qqT(n_basis,n_basis)
  real(8) :: proj_n(ndim,ndim)
  real(8) :: proj_t(ndim,ndim)
  real(8) :: matI(ndim,ndim)

  real(8) :: rhs_v  (n_basis*ndim)
  real(8) :: deriv_flat(n_basis*ndim)
  real(8) :: deriv  (ndim,n_basis)

  real(8) :: grad_norm
  real(8) :: hess_norm
  real(8) :: vref_tmp
  real(8) :: href
  real(8) :: vmag

  real(8), parameter :: alpha_g = 0.d0
  real(8), parameter :: monitor_min = 1.d0

  matM      = 0.d0
  H_rs    = 0.d0
  H_rs_vec  = 0.d0
  rhs_v   = 0.d0
  deriv_flat = 0.d0
  deriv   = 0.d0

  matI = 0.d0
  do n = 1, ndim
    matI(n,n) = 1.d0
  enddo

  call set_H_rs(H_rs)

  do n = 1, ndim
    ns = n_basis*(n-1) + 1
    ne = n_basis*n
    H_rs_vec(ns:ne,ns:ne) = H_rs(:,:)
  enddo

  xyz_i_phys   (:) = xyz_phys(1:ndim,i)
  xyz_i_comp(:) = xyz_comp    (1:ndim,i)
  vel_i   (:) = vel(1:ndim,i)

  do j = 1, numt(i)

    k = kpart(j,i)

    ppT = 0.d0
    qqT = 0.d0
    proj_n = 0.d0
    proj_t = 0.d0

    vol_k = fmass(k)/rho(k)

    dxyz_phys   (:) = xyz_phys(1:ndim,k) - xyz_i_phys   (:)
    dxyz_comp(:) = xyz_comp    (1:ndim,k) - xyz_i_comp(:)

    vel_k(:) = vel(1:ndim,k)
    dvel(:) = vel_k(:) - vel_i(:)

    call weight_ls(dxyz_comp,wij)

    coef = vol_k*wij

    if(mpn(i).eq.MPN_FLUID)then
      if(mpn(k).ne.MPN_FLUID)then

        dot = dot_product(dxyz_phys,pnorm(1:ndim,k))
        dist_phys  = norm2(dxyz_phys)

        if(dist_phys.gt.0.d0)then
          coef = vol_k*wij*max(0.d0,dot/dist_phys)
        else
          coef = 0.d0
        endif

      endif
    endif

    call set_vecp_LS(dxyz_phys,vecp)
    call tensor_product(vecp,vecp,ppT)

    if(mpn(k).eq.MPN_FLUID)then
      do n = 1, ndim
        ns = n_basis*(n-1) + 1
        ne = n_basis*n
        matM(ns:ne,ns:ne) = matM(ns:ne,ns:ne) + coef*ppT(:,:)
        rhs_v(ns:ne)    = rhs_v(ns:ne)    + coef*dvel(n)*vecp(:)
      enddo
    elseif(mpn(k).eq.MPN_BOX)then

      bc_v_k = bc_v(k)
      normal(:) = pnorm(1:ndim,k)

      if(bc_v_k.eq.BOX_NO_SLIP .or. bc_v_k.eq.BOX_INFLOW)then
        do n = 1, ndim
          ns = n_basis*(n-1) + 1
          ne = n_basis*n

          matM(ns:ne,ns:ne) = matM(ns:ne,ns:ne) + coef*ppT(:,:)
          rhs_v(ns:ne)    = rhs_v(ns:ne)    + coef*dvel(n)*vecp(:)
        enddo
      elseif(bc_v_k.eq.BOX_FREE_SLIP)then
        call set_vecq_LS(normal,dxyz_phys,vecq)
        call tensor_product(vecq,vecq,qqT)
        call tensor_product(normal,normal,proj_n)
        proj_t(:,:) = matI(:,:) - proj_n(:,:)
        call add_kron_pair(proj_n, ppT, proj_t, qqT, coef, matM)
        do n = 1, ndim
          ns = n_basis*(n-1) + 1
          ne = n_basis*n
          rhs_v(ns:ne) = rhs_v(ns:ne) + coef*normal(n)*vecp(:)*dot_product(dvel,normal)
        enddo
      elseif(bc_v_k.eq.BOX_OUTFLOW)then
        call set_vecq_LS(normal,dxyz_phys,vecq)
        call tensor_product(vecq,vecq,qqT)
        call add_diagonal_blocks(qqT, coef, ndim, matM)
      else
        do n = 1, ndim
          ns = n_basis*(n-1) + 1; ne = n_basis*n
          matM(ns:ne,ns:ne) = matM(ns:ne,ns:ne) + coef*ppT(:,:)
          rhs_v(ns:ne)    = rhs_v(ns:ne)    + coef*dvel(n)*vecp(:)
        enddo
      endif
    else
    endif

  enddo

  n_basis_vec = n_basis*ndim

  call solve_ls(n_basis_vec, matM, H_rs_vec, rhs_v, deriv_flat, "Monitor LS")
  do n = 1, ndim
    deriv(n,:) = deriv_flat(n_basis*(n-1)+1:n_basis*n)
  enddo
  ! ----------------------------------------------------------------
  ! 勾配ノルム
  ! ----------------------------------------------------------------
  grad_norm = 0.d0

  do m = 1, ndim
    do n = 1, ndim
      grad_norm = grad_norm + deriv(m,n)**2
    enddo
  enddo

  grad_norm = dsqrt(grad_norm)
  hess_norm = 0.d0

  do m = 1,ndim
    hess_norm = hess_norm &
      + sum(deriv(m,ndim+1:2*ndim)**2) &
      + 2.d0*sum(deriv(m,2*ndim+1:n_basis)**2)
  enddo

  hess_norm = dsqrt(hess_norm)

  href = r_s
  href = spacing_eq_ratio(i)*dx
  vmag = norm2(vel_i)

  vref_tmp = max(dabs(vel_ref(i)), 1.d-12)

  hessian_norm(i) = href**2*hess_norm/vref_tmp

  return

end subroutine calc_monitor_particle

subroutine set_moving_monitor(i,period,nst)
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: i, nst
  real(8), intent(in) :: period
  real(8) :: x, y
  real(8) :: rx, ry, r
  real(8) :: dr
  real(8) :: shape
  real(8) :: xc, yc

  real(8), parameter :: xc0   = 50.d0
  real(8), parameter :: yc0   = 135.d0
  real(8), parameter :: vy    = 100.d0
  real(8), parameter :: rad   = 15.d0  ! リング中心半径
  real(8), parameter :: width = 10.d0  ! リング半幅

  real(8), parameter :: xmin = 40.d0
  real(8), parameter :: xmax = 60.d0
  real(8), parameter :: ymin = 40.d0
  real(8), parameter :: ymax = 60.d0

  real(8), parameter :: nx = 10.d0
  real(8), parameter :: ny = 25.d0

  real(8) :: tcur, theta
  real(8) :: t_real, coef

  t_real = dble(nst)*dt
  x = xyz_phys(1,i)
  y = xyz_phys(2,i)

  tcur  = dble(nst)*dt
  theta = 2.d0*pi*dmod(tcur, period)/period

  xc = 0.5d0*(xmin + xmax) + 0.5d0*(xmax - xmin)*dsin(nx*theta)
  yc = 0.5d0*(ymin + ymax) + 0.5d0*(ymax - ymin)*dsin(ny*theta)

  rx = x - xc
  ry = y - yc
  r  = dsqrt(rx*rx + ry*ry)

  dr = dabs(r - rad)

  if (dr .lt. width) then
    shape = 0.5d0*(1.d0 + dcos(pi*dr/width))
  else
    shape = 0.d0
  endif

    coef = 1.d0
  monitor(i) = 1.d0 + coef*(monitor_max - 1.d0)*shape

  return
end subroutine set_moving_monitor

subroutine smooth_monitor(i,flg_sm)
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none
  integer, intent(in) :: i,flg_sm
  integer :: j, k, n
  real(8) :: wij, vol_k, sumw
  real(8) :: dxyz_comp   (ndim)
  real(8) :: xyz_i_comp  (ndim)
  real(8) :: monitor_i

    if(flg_sm.eq.0)then
      sumw = 0.d0
      monitor_i=0.d0
    else
      dxyz_comp = 0.d0
      call weight_ls(dxyz_comp,wij)
      sumw = wij
      monitor_i=wij*monitor(i)
    endif

    xyz_i_comp(:) = xyz_comp(1:ndim,i)
    do j=1,numt(i)
      k=kpart(j,i)
      if(flg_sm.eq.0.and.mpn(k).ne.MPN_FLUID)cycle
      dxyz_comp(:) = xyz_comp(1:ndim,k) - xyz_i_comp(:)
      call weight_ls(dxyz_comp,wij)
      monitor_i = monitor_i + wij*monitor(k)
      sumw=sumw+wij
    enddo
  
    if (sumw .gt. 0.d0) then
      monitor_tmp(i) = monitor_i/sumw
    else
      monitor_tmp(i) = 1.d0
    end if
  
end subroutine smooth_monitor

end module mod_sph_monitor
