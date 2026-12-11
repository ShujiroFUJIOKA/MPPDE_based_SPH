! 相対移流速度と移流加速度の評価
module mod_sph_advection_terms
  implicit none
  private
  public :: calc_advection_terms
contains
subroutine calc_advection_terms
  use mpn_code
  use glb_ary
  use glb_scr
  use glb_ary_fj
  use inverse_module
  use matmul_module
  use lssph_kernels

  implicit none

  integer :: i,n
  real(8) :: deriv_a(ndim,n_basis), deriv_a_c(ndim,n_basis)
  real(8) :: grad_div_v_tmp(ndim), vel_rel(ndim), theta, c_theta, Pe_ref

  w_ct = 0.d0
!$OMP parallel default(none) &
!$OMP shared(n_particle,mpn,vel,vel_ale,ndim,acc_advec,c_grad_div_v,Pe,theta_uw) &
!$OMP private(i,n,deriv_a,deriv_a_c,grad_div_v_tmp,vel_rel,theta,c_theta,Pe_ref)
!$OMP do
  do i = 1,n_particle
    acc_advec(:,i) = 0.d0
    c_grad_div_v(i) = 0.d0
    if(mpn(i).le.MPN_BOX) cycle
    call calc_deriv_advection(i,deriv_a,deriv_a_c)
    vel_rel = vel(1:ndim,i)-vel_ale(1:ndim,i)
    c_theta = 1.d0
    Pe_ref  = c_theta*Pe(i)

    if(Pe_ref.gt.1.d-4)then
      theta = max(0.d0, 1.d0-2.d0/Pe_ref)
    else
      theta = 0.d0
    endif

    theta_uw(i) = theta
    ! 中央・風上微分値を混合する．
    deriv_a(:,:) = (1.d0-theta)*deriv_a_c(:,:) + theta*deriv_a(:,:)

    do n = 1,ndim
      acc_advec(n,i) = -dot_product(vel_rel(1:ndim),deriv_a(n,1:ndim))
    enddo
    grad_div_v_tmp = 0.d0

    if (ndim == 2) then
      grad_div_v_tmp(1) = deriv_a(1,3) + deriv_a(2,5)
      grad_div_v_tmp(2) = deriv_a(1,5) + deriv_a(2,4)

    elseif (ndim == 3) then
      grad_div_v_tmp(1) = deriv_a(1,4) + deriv_a(2,7) &
                        + deriv_a(3,9)

      grad_div_v_tmp(2) = deriv_a(1,7) + deriv_a(2,5) &
                        + deriv_a(3,8)

      grad_div_v_tmp(3) = deriv_a(1,9) + deriv_a(2,8) &
                        + deriv_a(3,6)
    endif

    c_grad_div_v(i) = dot_product(vel_rel,grad_div_v_tmp)

  enddo
!$OMP end do
!$OMP end parallel
end subroutine calc_advection_terms

subroutine calc_deriv_advection(i, deriv_a_uw, deriv_a_c)

  use mpn_code
  use glb_ary
  use glb_scr
  use glb_ary_fj
  use matmul_module
  use lssph_kernels

  implicit none

  integer, intent(in) :: i

  real(8), intent(out) :: deriv_a_uw(ndim,n_basis)
  real(8), intent(out) :: deriv_a_c(ndim,n_basis)

  integer :: j, k
  integer :: n
  integer :: ns, ne
  integer :: n_basis_vec
  integer :: bc_v_k

  real(8) :: xyz_i_phys(ndim), vel_i(ndim), vel_rel(ndim)
  real(8) :: dxyz_phys(ndim), dvel(ndim), normal(ndim)

  real(8) :: dxyz_comp(ndim), xyz_i_comp(ndim)
  real(8) :: vol_k
  real(8) :: coef_c, coef_uw
  real(8) :: Pe_i

  real(8) :: wij_c, wij_uw, wall_factor

  real(8) :: vecp(n_basis)
  real(8) :: vecq(n_basis)

  real(8) :: ppT(n_basis,n_basis)

  real(8) :: proj_n(ndim,ndim)

  real(8) :: qqT(n_basis,n_basis)

  real(8) :: H_rs(n_basis,n_basis)
  real(8) :: H_rs_vec(n_basis*ndim,n_basis*ndim)

  real(8) :: matM_a_uw   (n_basis*ndim,n_basis*ndim)
  real(8) :: matM_a_c  (n_basis*ndim,n_basis*ndim)

  real(8) :: matM_a_uw_diag  (n_basis,n_basis)
  real(8) :: matM_a_c_diag (n_basis,n_basis)
  
  real(8) :: rhs_a_uw (ndim*n_basis)
  real(8) :: rhs_a_c(ndim*n_basis)
  
  real(8) :: rhs_a_j (ndim*n_basis)
  
  real(8) :: deriv_a_uw_flat (ndim*n_basis)
  real(8) :: deriv_a_c_flat(ndim*n_basis)

  deriv_a_uw = 0.d0; deriv_a_c = 0.d0
  deriv_a_uw_flat = 0.d0; deriv_a_c_flat = 0.d0
  
  rhs_a_uw = 0.d0; rhs_a_c = 0.d0
  
  matM_a_uw     = 0.d0; matM_a_c     = 0.d0
  matM_a_uw_diag = 0.d0; matM_a_c_diag = 0.d0

  H_rs   = 0.d0; H_rs_vec = 0.d0

  call set_H_rs(H_rs)
  do n = 1, ndim
    ns = n_basis*(n-1) + 1; ne = n_basis*n
    H_rs_vec(ns:ne,ns:ne) = H_rs
  enddo
  xyz_i_phys = xyz_phys(1:ndim,i)
  xyz_i_comp = xyz_comp(1:ndim,i)
  vel_i     = vel(1:ndim,i)
  vel_rel = vel_i - vel_ale(1:ndim,i)
  Pe_i = norm2(vel_rel)*spacing_eq_ratio(i)*dx/fnu(i)
  Pe(i) = Pe_i

  do j = 1, numt(i)

    k = kpart(j,i)

    ppT    = 0.d0; proj_n   = 0.d0
    qqT   = 0.d0
    rhs_a_j = 0.d0

    dvel(:) = vel(1:ndim,k)     - vel_i(:)
    vol_k = fmass(k)/rho(k)

    dxyz_phys(:)  = xyz_phys(1:ndim,k) - xyz_i_phys(:)
    dxyz_comp(:)  = xyz_comp(1:ndim,k) - xyz_i_comp(:)
    call weight_ls(dxyz_comp,wij_c)
    call weight_ls_uw(dxyz_comp,dxyz_phys,wij_uw,vel_rel,Pe_i)

    wall_factor = 1.d0    
    if(mpn(k).ne.MPN_FLUID)then
      call weight_fac_wall(dxyz_phys,pnorm(1:ndim,k),wall_factor)
    endif
    coef_c = vol_k*wij_c*wall_factor
    coef_uw = vol_k*wij_uw*wall_factor

    call set_vecp_LS(dxyz_phys,vecp)
    call tensor_product(vecp,vecp,ppT)

    if(mpn(k).eq.MPN_FLUID)then

      matM_a_uw_diag  = matM_a_uw_diag  + coef_uw*ppT
      matM_a_c_diag = matM_a_c_diag + coef_c*ppT
      do n = 1, ndim
        ns = n_basis*(n-1) + 1; ne = n_basis*n
        rhs_a_j(ns:ne) = dvel(n)*vecp(1:n_basis)
      enddo
    else
      normal(:) = pnorm(1:ndim,k)

      bc_v_k = bc_v(k)
      if(bc_v_k.eq.BOX_INFLOW)then
        matM_a_uw_diag  = matM_a_uw_diag  + coef_uw*ppT
        matM_a_c_diag = matM_a_c_diag + coef_c*ppT
        do n = 1, ndim
          ns = n_basis*(n-1) + 1; ne = n_basis*n
          rhs_a_j(ns:ne) = dvel(n)*vecp(1:n_basis)
        enddo
      elseif(bc_v_k.eq.BOX_OUTFLOW)then
        call set_vecq_LS(normal,dxyz_phys,vecq)
        call tensor_product(vecq,vecq,qqT)

        call add_diagonal_blocks(qqT, coef_uw, ndim, matM_a_uw)
        call add_diagonal_blocks(qqT, coef_c, ndim, matM_a_c)

        ! 同次Neumann条件： d v / d n = 0
        ! 右辺への寄与はゼロ
        rhs_a_j = 0.d0
      else
        call tensor_product(normal,normal,proj_n)

        call add_kron_product(proj_n, ppT, coef_uw, matM_a_uw)
        call add_kron_product(proj_n, ppT, coef_c, matM_a_c)

        do n = 1, ndim
          ns = n_basis*(n-1) + 1; ne = n_basis*n
          rhs_a_j(ns:ne) = normal(n)*vecp(1:n_basis)*dot_product(dvel,normal)
        enddo
      endif

    endif

    rhs_a_uw (:) = rhs_a_uw (:) + coef_uw*rhs_a_j(:)
    rhs_a_c(:) = rhs_a_c(:) + coef_c*rhs_a_j(:)

  enddo

  call add_diagonal_blocks(matM_a_uw_diag, 1.d0, ndim, matM_a_uw)
  call add_diagonal_blocks(matM_a_c_diag, 1.d0, ndim, matM_a_c)

  n_basis_vec = n_basis*ndim

  call solve_ls(n_basis_vec, matM_a_uw, H_rs_vec, rhs_a_uw, deriv_a_uw_flat, "Predictor LS_a")
  call solve_ls(n_basis_vec, matM_a_c, H_rs_vec, rhs_a_c, deriv_a_c_flat, "Predictor LS_ac")

  do n = 1, ndim
    deriv_a_uw(n,:) = deriv_a_uw_flat ((n-1)*n_basis+1:n*n_basis)
    deriv_a_c (n,:) = deriv_a_c_flat((n-1)*n_basis+1:n*n_basis)
  enddo

  return

end subroutine calc_deriv_advection
end module mod_sph_advection_terms
