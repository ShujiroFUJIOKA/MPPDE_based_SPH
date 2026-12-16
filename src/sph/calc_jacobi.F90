! 座標変換Jacobianと局所粒子間隔の評価
module mod_sph_calc_jacobi
  implicit none
  private
  public :: calc_jacobian
contains
subroutine calc_jacobian(nst)
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none
  integer,intent(in) :: nst
  integer :: i

!$OMP parallel default(none) & 
!$OMP shared(n_particle)&
!$OMP private(i) 
!$OMP do
  do i = 1,n_particle
    call calc_jacobian_particle(i)
  enddo
!$OMP enddo
!$OMP end parallel

! ==========================================================
! 最小粒子間距離
! ==========================================================

!$OMP parallel default(none) &
!$OMP shared(n_particle,nst) &
!$OMP private(i)
!$OMP do

  do i = 1,n_particle
    call calc_local_resolution(i,nst)
  enddo

!$OMP end do
!$OMP end parallel

end subroutine calc_jacobian

subroutine calc_jacobian_particle(i)
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use inverse_module
  use matmul_module
  use lssph_kernels

  implicit none
  integer,intent(in) :: i
  integer :: j, k, n, m
  real(8) :: wij,vol_k,coef
  real(8) :: detJ_tmp
  real(8) :: jacobian_tmp(ndim,ndim)

  real(8) :: xyz_i_comp(ndim), xyz_i_phys(ndim)
  real(8) :: dxyz_comp(ndim), dxyz_phys(ndim)

  real(8) :: vecp(n_basis)
  real(8) :: deriv(ndim,n_basis)
  real(8) :: rhs(n_basis,ndim)

  real(8) :: H_rs  (n_basis,n_basis)

  real(8) :: matM    (n_basis,n_basis)
  real(8) :: ppT(n_basis,n_basis)
  real(8) :: deriv_cols(n_basis,ndim)
  
  matM      = 0.d0
  H_rs    = 0.d0
  deriv   = 0.d0
  rhs     = 0.d0
  call set_H_rs(H_rs)

  xyz_i_phys   (:) = xyz_phys(1:ndim,i)
  xyz_i_comp(:) = xyz_comp    (1:ndim,i)

  do j = 1,numt(i)
    k = kpart(j,i)

    vol_k = fmass(k)/rho(k)
    dxyz_phys   (:) = xyz_phys(1:ndim,k) - xyz_i_phys   (:)
    dxyz_comp(:) = xyz_comp    (1:ndim,k) - xyz_i_comp(:)

    ! 計算空間で重みを評価し，物理空間で基底を構成する．
    call weight_ls(dxyz_comp,wij)
    call set_vecp_LS(dxyz_phys,vecp)
    call tensor_product(vecp,vecp,ppT)

    coef = vol_k*wij
    matM  = matM + coef*ppT
    do n = 1,ndim
      rhs(:,n) = rhs(:,n) + coef*vecp(:)*dxyz_comp(n)
    enddo
  enddo
  
  ! J = d(xi)/d(x) の各成分を複数右辺として直接求解する．
  call solve_ls(n_basis, ndim, matM, H_rs, rhs, deriv_cols, "Jacobi LS")
  deriv = transpose(deriv_cols)

  do m = 1,ndim
    do n = 1,ndim
      jacobian_tmp(m,n) = deriv(m,n)
    enddo
  enddo  

  call mat_det(ndim,jacobian_tmp,detJ_tmp)
  detJ(i) = detJ_tmp
  jacobian(:,:,i) = 0.d0
  jacobian(1:ndim,1:ndim,i) = jacobian_tmp

end subroutine calc_jacobian_particle

subroutine calc_local_resolution(i,nst)
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none
  integer, intent(in) :: i
  integer, intent(in) :: nst
  integer :: j, k
  real(8) :: xyz_i_phys(ndim)
  real(8) :: xyz_i_comp(ndim)
  real(8) :: xyz_i_ref(ndim)
  real(8) :: dist_phys, hl_ave, dxyz_phys(ndim)
  real(8) :: dist_comp, dxyz_comp(ndim)
  real(8) :: dist_ref, dxyz_ref(ndim)
  real(8) :: dist_min_phys,dist_max_phys
  real(8) :: wij,sum_wij

  dist_min_phys = 10.d0*dx
  dist_max_phys = 0.d0
  hl_ave = 0.d0
  sum_wij = 0.d0
  xyz_i_phys   = xyz_phys(1:ndim,i)
  xyz_i_comp = xyz_comp(1:ndim,i)
  xyz_i_ref = xyz_ref(1:ndim,i)
  do j = 1,numt(i)
    k = kpart(j,i)
    dxyz_phys    (:) = xyz_phys(1:ndim,k) - xyz_i_phys
    dxyz_comp  (:) = xyz_comp    (1:ndim,k) - xyz_i_comp
    dxyz_ref(:) = xyz_ref(1:ndim,k) - xyz_i_ref
    call weight_ls(dxyz_comp,wij)
    dist_phys     = norm2(dxyz_phys)
    dist_comp   = norm2(dxyz_comp)
    dist_ref = norm2(dxyz_ref)
    hl_ave = hl_ave + dist_ref*wij
    sum_wij = sum_wij + wij
    if(dist_phys.lt.dist_min_phys)then
      dist_min_phys = dist_phys
    endif
    if(dist_comp.lt.1.01d0*dx)then
      if(dist_phys.gt.dist_max_phys)then
      dist_max_phys = dist_phys
      endif
    endif
  enddo

  hl_ave = hl_ave/sum_wij

  ! 粒子間隔を基準粒子間隔dxで無次元化する．等価間隔比はdetJから評価する．
  spacing_min_ratio(i) = dist_min_phys/dx
  spacing_max_ratio(i) = dist_max_phys/dx
  if (nst == 1) then
    spacing_eq_ratio_0(i) = 1.d0 / detJ(i)**(1.d0/dble(ndim))
  endif
  spacing_eq_ratio(i) = 1.d0 / detJ(i)**(1.d0/dble(ndim))

  return
end subroutine calc_local_resolution

end module mod_sph_calc_jacobi
