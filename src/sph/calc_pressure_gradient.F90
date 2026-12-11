! 圧力勾配の評価
module mod_sph_pressure_gradient
  implicit none
  private
  public :: calc_pressure_gradient
contains
subroutine calc_pressure_gradient

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use inverse_module
  use matmul_module
  use lssph_kernels

  use mod_sph_output
  implicit none

  real(8)  :: deriv_p  (n_basis)
  integer  :: i

!$OMP parallel default(none)  &
!$OMP shared(mpn,n_particle) &
!$OMP shared(acc_pres,rho) &
!$OMP shared(ndim) &
!$OMP private(deriv_p  ) &
!$OMP private(i)
!$OMP do
  do i = 1, n_particle
    acc_pres(:,i)=0.d0
    if(mpn(i).le.MPN_BOX) cycle

    deriv_p   = 0.d0

    call calc_deriv_pressure_gradient(i,deriv_p)  ! 局所圧力微分の求解

    acc_pres(1:ndim,i) =  - deriv_p(1:ndim)/rho(i)
    
  enddo

!$OMP end do
!$OMP end parallel
end subroutine calc_pressure_gradient

subroutine calc_deriv_pressure_gradient(i, deriv_p)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_fio
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: i

  real(8), intent(out) :: deriv_p(n_basis)

  integer :: j, k, bc_p_k, k_bound
  real(8) :: delP, vol_k, coef, dot, wij, dist_phys, wall_factor
  real(8) :: dxyz_phys(ndim), normal(ndim), xyz_i_phys(ndim), vecp(n_basis)
  real(8) :: dhl_sdf(ndim),dhl_tmp(ndim)
  real(8) :: dxyz_comp(ndim), xyz_i_comp(ndim)

  real(8) :: matM_p(n_basis,n_basis), H_rs(n_basis,n_basis)
  real(8) :: basis_outer(n_basis,n_basis), rhs_p(n_basis)

  deriv_p = 0.d0; rhs_p   = 0.d0
  matM_p    = 0.d0; H_rs    = 0.d0

  call set_H_rs(H_rs)
  xyz_i_phys = xyz_phys(1:ndim,i)
  xyz_i_comp = xyz_comp(1:ndim,i)
  do j = 1, numt(i)

    k = kpart(j,i)

    basis_outer = 0.d0; vecp = 0.d0
    vol_k = fmass(k)/rho(k)
    dxyz_phys(:) = xyz_phys(1:ndim,k) - xyz_i_phys(:)
    dxyz_comp(:)  = xyz_comp(1:ndim,k) - xyz_i_comp(:)
    call weight_ls(dxyz_comp,wij)
    wall_factor = 1.d0
    if(mpn(k).ne.MPN_FLUID)then
      call weight_fac_wall(dxyz_phys,pnorm(1:ndim,k),wall_factor)
    endif
    
    coef = vol_k*wall_factor*wij

    if(mpn(k).eq.MPN_FLUID)then
      call set_vecp_LS(dxyz_phys,vecp)
      delP = p(k) - p(i)
    else
      bc_p_k = bc_p(k)
      if(bc_p_k.eq.BOX_NEUMANN)then
        normal(:) = pnorm(1:ndim,k)
        call set_vecq_LS(normal,dxyz_phys,vecp)
        delP = r_s*rho(k)*dot_product(acc_visc(1:ndim,k) + acc_body(1:ndim,k), normal(:))
      elseif(bc_p_k.eq.BOX_DIRICHLET)then
        call set_vecp_LS(dxyz_phys,vecp)
        delP = p(k) - p(i)
      endif
    endif
    call tensor_product(vecp,vecp,basis_outer)
    matM_p(:,:)  = matM_p(:,:)  + coef*basis_outer(:,:)
    rhs_p(:)   = rhs_p(:)   + coef*vecp(:)*delP
  enddo

  call solve_ls(n_basis, matM_p, H_rs, rhs_p, deriv_p, "Corrector LS_p")

end subroutine calc_deriv_pressure_gradient
end module mod_sph_pressure_gradient
