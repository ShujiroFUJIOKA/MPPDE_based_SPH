! 粘性加速度と速度微分の評価
module mod_sph_velocity_terms
  implicit none
  private
  public :: calc_velocity_terms
contains
subroutine calc_velocity_terms
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_ary_fj
  use inverse_module
  use matmul_module
  use lssph_kernels

  implicit none

  integer :: i, m, n
  real(8) :: deriv_v(ndim,n_basis), lap_v(ndim), acc_visc_mapped(ndim)

!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn,fnu,acc_visc,div_v,gradv_contract,ndim) &
!$OMP private(i,m,n,deriv_v,lap_v)
!$OMP do
  do i = 1,n_particle
    acc_visc(:,i) = 0.d0
    div_v(i) = 0.d0
    gradv_contract(i) = 0.d0
    if(mpn(i).le.MPN_BOX) cycle
    call calc_deriv_velocity(i,deriv_v)
    do n = 1,ndim
      lap_v(n) = sum(deriv_v(n,ndim+1:2*ndim))
    enddo
    acc_visc(1:ndim,i) = fnu(i)*lap_v(:)
    do n = 1,ndim
      div_v(i) = div_v(i) + deriv_v(n,n)
    enddo
    do m = 1,ndim
      do n = 1,ndim
        gradv_contract(i) = gradv_contract(i) + deriv_v(m,n)*deriv_v(n,m)
      enddo
    enddo
  enddo
!$OMP end do
!$OMP end parallel

!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn,acc_visc,ndim) &
!$OMP private(i,acc_visc_mapped)
!$OMP do
  do i = 1, n_particle
    if( mpn(i) .le. MPN_BOX)then
      call map_viscous_acc(i,acc_visc_mapped)
      acc_visc(1:ndim,i) = acc_visc_mapped
    endif
  enddo
!$OMP end do
!$OMP end parallel

end subroutine calc_velocity_terms

subroutine calc_deriv_velocity(i, deriv_v)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: i

  real(8), intent(out) :: deriv_v(ndim,n_basis)

  integer :: j, k
  integer :: n
  integer :: ns, ne
  integer :: n_basis_vec
  integer :: bc_v_k

  real(8) :: xyz_i_phys(ndim), vel_i(ndim)
  real(8) :: dxyz_phys(ndim), dvel(ndim), normal(ndim)

  real(8) :: dxyz_comp(ndim), xyz_i_comp(ndim)
  real(8) :: vol_k
  real(8) :: coef_c

  real(8) :: wij_c, wall_factor

  real(8) :: vecp(n_basis)
  real(8) :: vecq(n_basis)

  real(8) :: ppT(n_basis,n_basis)

  real(8) :: proj_n(ndim,ndim)
  real(8) :: proj_t(ndim,ndim)

  real(8) :: qqT(n_basis,n_basis)

  real(8) :: matI(ndim,ndim)

  real(8) :: H_rs(n_basis,n_basis)
  real(8) :: H_rs_vec(n_basis*ndim,n_basis*ndim)

  real(8) :: matM_v   (n_basis*ndim,n_basis*ndim)

  real(8) :: matM_v_diag  (n_basis,n_basis)
  
  real(8) :: rhs_v (ndim*n_basis)
  
  real(8) :: rhs_v_j (ndim*n_basis)
  
  real(8) :: deriv_v_flat (ndim*n_basis)

  deriv_v = 0.d0
  deriv_v_flat = 0.d0
  
  rhs_v = 0.d0
  
  matM_v = 0.d0
  matM_v_diag = 0.d0

  H_rs   = 0.d0; H_rs_vec = 0.d0

  matI = 0.d0
  do n = 1, ndim
    matI(n,n) = 1.d0
  enddo
  call set_H_rs(H_rs)
  do n = 1, ndim
    ns = n_basis*(n-1) + 1; ne = n_basis*n
    H_rs_vec(ns:ne,ns:ne) = H_rs
  enddo
  xyz_i_phys = xyz_phys(1:ndim,i)
  xyz_i_comp = xyz_comp(1:ndim,i)
  vel_i     = vel(1:ndim,i)
  do j = 1, numt(i)

    k = kpart(j,i)

    ppT    = 0.d0; proj_n   = 0.d0; proj_t   = 0.d0
    qqT   = 0.d0; rhs_v_j = 0.d0

    dvel(:) = vel(1:ndim,k)     - vel_i(:)
    vol_k = fmass(k)/rho(k)

    dxyz_phys(:)  = xyz_phys(1:ndim,k) - xyz_i_phys(:)
    dxyz_comp(:)  = xyz_comp(1:ndim,k) - xyz_i_comp(:)
    call weight_ls(dxyz_comp,wij_c)

    wall_factor = 1.d0    
    if(mpn(k).ne.MPN_FLUID)then
      call weight_fac_wall(dxyz_phys,pnorm(1:ndim,k),wall_factor)
    endif
    coef_c = vol_k*wij_c*wall_factor

    call set_vecp_LS(dxyz_phys,vecp)
    call tensor_product(vecp,vecp,ppT)

    if(mpn(k).eq.MPN_FLUID)then

      matM_v_diag  = matM_v_diag  + coef_c*ppT
      do n = 1, ndim
        ns = n_basis*(n-1) + 1; ne = n_basis*n
        rhs_v_j(ns:ne) = dvel(n)*vecp(1:n_basis)
      enddo
    else
      normal(:) = pnorm(1:ndim,k)

      bc_v_k = bc_v(k)
      if(bc_v_k.eq.BOX_FREE_SLIP)then
      ! 自由すべり粘性境界条件
        call tensor_product(normal,normal,proj_n)

        call set_vecq_LS(normal,dxyz_phys,vecq)
        call tensor_product(vecq,vecq,qqT)

        proj_t = matI - proj_n

        call add_kron_pair(proj_n, ppT, proj_t, qqT, coef_c, matM_v)

        do n = 1, ndim
          ns = n_basis*(n-1) + 1; ne = n_basis*n
          rhs_v_j(ns:ne) = normal(n)*vecp(1:n_basis)*dot_product(dvel,normal)
        enddo
      elseif(bc_v_k.eq.BOX_NO_SLIP.or.bc_v_k.eq.BOX_INFLOW)then
        ! 非すべり粘性境界条件
        matM_v_diag = matM_v_diag + coef_c*ppT
        do n = 1, ndim
          ns = n_basis*(n-1) + 1; ne = n_basis*n
          rhs_v_j(ns:ne) = dvel(n)*vecp(1:n_basis)
        enddo
      elseif(bc_v_k.eq.BOX_OUTFLOW)then
        call set_vecq_LS(normal,dxyz_phys,vecq)
        call tensor_product(vecq,vecq,qqT)

        call add_diagonal_blocks(qqT, coef_c, ndim, matM_v)

        ! 同次Neumann条件： d v / d n = 0
        rhs_v_j = 0.d0
      endif

    endif

    rhs_v (:) = rhs_v (:) + coef_c*rhs_v_j(:)

  enddo

  call add_diagonal_blocks(matM_v_diag, 1.d0, ndim, matM_v)

  n_basis_vec = n_basis*ndim

  call solve_ls(n_basis_vec, matM_v, H_rs_vec, rhs_v, deriv_v_flat, "Predictor LS_v")

  do n = 1, ndim
    deriv_v   (n,:) = deriv_v_flat ((n-1)*n_basis+1:n*n_basis)
  enddo

  return

end subroutine calc_deriv_velocity
subroutine map_viscous_acc(i,acc_visc_mapped)
  use matmul_module
  use lssph_kernels
  use mpn_code
  use glb_ary
  use glb_scr
  implicit none
  integer, intent(in) :: i
  real(8), intent(inout) :: acc_visc_mapped(ndim)
  integer :: j,k
  real(8) :: dxyz_phys(ndim)
  real(8) :: xyz_i_phys(ndim)
  real(8) :: wij,sum_wij

  acc_visc_mapped(:) = 0.d0
  sum_wij = 0.d0
  xyz_i_phys(:) = xyz_comp(1:ndim,i)
  do j = 1, numt(i)
    k=kpart(j,i)
    if(mpn(k).ne.MPN_FLUID)cycle
    dxyz_phys(:) = xyz_comp(1:ndim,k) - xyz_i_phys
    call weight_ls(dxyz_phys,wij)
    acc_visc_mapped(:) = acc_visc_mapped(:) + acc_visc(1:ndim,k)*wij
    sum_wij = sum_wij + wij
  enddo
  if(sum_wij.gt.1.d-10)then
    acc_visc_mapped(:) = acc_visc_mapped(:)/sum_wij
  else
    acc_visc_mapped(:) = 0.d0
  endif

end subroutine map_viscous_acc
end module mod_sph_velocity_terms
